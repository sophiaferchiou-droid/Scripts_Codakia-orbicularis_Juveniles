#!/usr/bin/env python3
"""
Collapse the sourmash gather CSVs into a decision-ready summary.
Track B, step 5. Login node, seconds.

The number that matters is f_unique_weighted: the fraction of the read set's
k-mers uniquely assigned to that genome. Host will dominate; what you are
looking for is which symbiont sits below it, and whether that identity is
stable across treatments.

Usage:
    source $ROOT/scripts/env.sh screen
    python $ROOT/scripts/refsel/05_summarize_screen.py
"""
import argparse
import os

import pandas as pd

ROOT = "/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--gather", default=f"{ROOT}/03_screen/gather")
    p.add_argument("--samples", default=f"{ROOT}/metadata/samples.tsv")
    p.add_argument("--map", default=f"{ROOT}/metadata/symbiont_genome_map.tsv")
    p.add_argument("--outdir", default=f"{ROOT}/03_screen")
    a = p.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    samples = pd.read_csv(a.samples, sep="\t")
    gmap = pd.read_csv(a.map, sep="\t").set_index("safe_id")

    rows, missing = [], []
    for _, s in samples.iterrows():
        sid = s["sample_id"]
        f = os.path.join(a.gather, f"{sid}_gather.csv")
        if not os.path.exists(f) or os.path.getsize(f) == 0:
            missing.append(sid)
            continue
        g = pd.read_csv(f)
        if g.empty:
            missing.append(sid)
            continue
        for _, r in g.iterrows():
            rows.append({
                "sample_id": sid,
                "condition": s["condition"],
                "timepoint": s["timepoint"],
                "genome": str(r["name"]).split()[0],
                "f_unique_weighted": r.get("f_unique_weighted", float("nan")),
                "average_abund": r.get("average_abund", float("nan")),
            })

    if not rows:
        print("No gather results found yet.")
        if missing:
            print(f"Missing for {len(missing)} samples - is the array still running?")
        return

    long = pd.DataFrame(rows)

    def species_of(g):
        if g.startswith("HOST"):
            return "HOST_Codakia"
        if g.startswith("REF_"):
            return g
        return gmap["species"].get(g, "unknown")

    long["species"] = long["genome"].map(species_of)
    long.to_csv(os.path.join(a.outdir, "screen_long.tsv"), sep="\t", index=False)

    mat = long.pivot_table(index="sample_id", columns="genome",
                           values="f_unique_weighted", aggfunc="sum").fillna(0)
    mat.to_csv(os.path.join(a.outdir, "screen_matrix.tsv"), sep="\t")

    sp = long.pivot_table(index="sample_id", columns="species",
                          values="f_unique_weighted", aggfunc="sum").fillna(0)
    sp = sp.join(samples.set_index("sample_id")[["condition", "timepoint"]])
    sp.to_csv(os.path.join(a.outdir, "screen_by_species.tsv"), sep="\t")

    L = []
    A = L.append
    A("=" * 72)
    A("SYMBIONT SCREEN SUMMARY")
    A("=" * 72)
    A(f"samples with results: {long['sample_id'].nunique()} / {len(samples)}")
    if missing:
        A(f"MISSING: {', '.join(missing)}")
    A("")

    A("-- host / symbiont / unexplained per sample --")
    A("   unexplained = organisms not in the reference set")
    host = long[long["genome"].str.startswith("HOST")].groupby("sample_id")["f_unique_weighted"].sum()
    tot = long.groupby("sample_id")["f_unique_weighted"].sum()
    for sid in samples["sample_id"]:
        if sid in tot.index:
            h = host.get(sid, 0.0)
            A(f"   {sid:<10} host {h:6.1%}   symbiont {tot[sid]-h:6.1%}   "
              f"unexplained {1-tot[sid]:6.1%}")
    A("")

    A("-- top non-host genome per sample --")
    nh = long[~long["genome"].str.startswith("HOST")]
    for sid, grp in nh.groupby("sample_id"):
        top = grp.sort_values("f_unique_weighted", ascending=False).iloc[0]
        A(f"   {sid:<10} {top['genome']:<12} {top['species']:<30} "
          f"{top['f_unique_weighted']:6.2%}")
    A("")

    A("-- species by experimental condition --")
    for cond, grp in long.groupby("condition"):
        A(f"   [{cond}]")
        agg = (grp.groupby("species")["f_unique_weighted"]
                  .agg(["mean", "max", "count"]).sort_values("mean", ascending=False))
        for s, r in agg.iterrows():
            A(f"      {s:<32} mean {r['mean']:6.2%}  max {r['max']:6.2%}  "
              f"n={int(r['count'])}")
        A("")

    A("-- distinct symbiont genomes needed per sample --")
    A("   1-2 = clean single-symbiont system; map against that genome.")
    A("   many = true co-occurrence, or unresolved strain-level noise.")
    n = nh.groupby("sample_id")["genome"].nunique()
    for sid in sorted(n.index):
        A(f"   {sid:<10} {n[sid]}")

    txt = "\n".join(L)
    with open(os.path.join(a.outdir, "screen_report.txt"), "w") as fh:
        fh.write(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
