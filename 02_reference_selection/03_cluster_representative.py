#!/usr/bin/env python3
"""
Cluster the symbiont genomes by ANI and pick one representative per cluster.
Track B, step 3. Runs on the login node in seconds.

Two thresholds, answering different questions:
  95% ANI -> species level. This is the set you screen reads against; it
             answers "is endolucinida here, is lotti here".
  99% ANI -> strain level. Only relevant once the species is known and you
             want the single best genome to map against.

Representatives are chosen by assembly contiguity (fewest contigs, then
largest N50, then largest assembly) - a proxy for quality, since we have no
CheckM completeness/contamination values.

Usage:
    source $ROOT/scripts/env.sh derep
    python $ROOT/scripts/refsel/03_cluster_representatives.py
"""
import argparse
import os
from collections import defaultdict

import pandas as pd

ROOT = "/lisc/data/scratch/dome/petersen/ferchiou/Codakia_Transcriptomics"


def basename_id(path):
    return os.path.basename(str(path)).replace(".fna", "")


class UnionFind:
    """Single-linkage clustering: genomes join if ANI >= threshold."""

    def __init__(self, items):
        self.parent = {i: i for i in items}

    def find(self, x):
        while self.parent[x] != x:
            self.parent[x] = self.parent[self.parent[x]]
            x = self.parent[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.parent[rb] = ra

    def clusters(self):
        out = defaultdict(list)
        for i in self.parent:
            out[self.find(i)].append(i)
        return list(out.values())


def load_ani(path):
    df = pd.read_csv(path, sep="\t")
    cols = {c.lower(): c for c in df.columns}
    ref = cols.get("ref_file", df.columns[0])
    qry = cols.get("query_file", df.columns[1])
    ani = cols.get("ani", df.columns[2])
    df = df[[ref, qry, ani]].copy()
    df.columns = ["ref", "query", "ani"]
    df["ref"] = df["ref"].map(basename_id)
    df["query"] = df["query"].map(basename_id)
    return df[df["ref"] != df["query"]]


def load_stats(path):
    df = pd.read_csv(path, sep="\t")
    df["genome"] = df["file"].map(basename_id)
    for want in ("num_seqs", "sum_len", "N50"):
        if want not in df.columns:
            alt = [c for c in df.columns if c.lower() == want.lower()]
            if alt:
                df = df.rename(columns={alt[0]: want})
    df = df[["genome", "num_seqs", "sum_len", "N50"]].rename(
        columns={"num_seqs": "contigs", "sum_len": "total_bp", "N50": "n50"})
    return df.set_index("genome")


def pick_rep(members, stats):
    def key(g):
        if g not in stats.index:
            return (10**9, 0, 0)
        r = stats.loc[g]
        return (int(r["contigs"]), -int(r["n50"]), -int(r["total_bp"]))
    return sorted(members, key=key)[0]


def cluster_at(ani_df, genomes, threshold, stats):
    uf = UnionFind(genomes)
    hits = ani_df[ani_df["ani"] >= threshold]
    for r, q in zip(hits["ref"], hits["query"]):
        if r in uf.parent and q in uf.parent:
            uf.union(r, q)
    rows = []
    for n, members in enumerate(sorted(uf.clusters(), key=len, reverse=True), 1):
        rep = pick_rep(members, stats)
        for m in members:
            rows.append({"genome": m, "cluster": f"c{n:03d}",
                         "cluster_size": len(members),
                         "representative": rep,
                         "is_representative": m == rep})
    return pd.DataFrame(rows)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--ani", default=f"{ROOT}/02_derep/ani_pairs.tsv")
    p.add_argument("--stats", default=f"{ROOT}/02_derep/genome_stats.tsv")
    p.add_argument("--map", default=f"{ROOT}/metadata/symbiont_genome_map.tsv")
    p.add_argument("--outdir", default=f"{ROOT}/02_derep")
    p.add_argument("--thresholds", default="95,99")
    a = p.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    ani = load_ani(a.ani)
    stats = load_stats(a.stats)
    meta = pd.read_csv(a.map, sep="\t").set_index("safe_id")
    if "lineage" not in meta.columns:
        meta["lineage"] = meta["species"]
    genomes = sorted(stats.index.tolist())

    print(f"genomes         : {len(genomes)}")
    print(f"ANI pairs >=90% : {len(ani)}\n")

    for thr in [float(t) for t in a.thresholds.split(",")]:
        cl = cluster_at(ani, genomes, thr, stats).join(meta, on="genome")
        tag = str(thr).replace(".", "p")
        out = os.path.join(a.outdir, f"clusters_ANI{tag}.tsv")
        cl.to_csv(out, sep="\t", index=False)
        reps = cl[cl["is_representative"]]

        print(f"=== {thr}% ANI ===")
        print(f"  {cl['cluster'].nunique()} clusters from {len(genomes)} genomes")
        comp = (cl.groupby("cluster")["lineage"]
                  .agg(lambda s: ", ".join(f"{k}({v})" for k, v in
                                           s.value_counts().items())))
        sizes = cl.groupby("cluster")["cluster_size"].first()
        for c in sizes.sort_values(ascending=False).index[:15]:
            print(f"    {c}  n={sizes[c]:>3}  {comp[c][:90]}")

        replist = os.path.join(a.outdir, f"representatives_ANI{tag}.txt")
        with open(replist, "w") as fh:
            for g in sorted(reps["genome"]):
                fh.write(g + "\n")
        print(f"  -> {out}")
        print(f"  -> {replist}  ({len(reps)} representatives)\n")


if __name__ == "__main__":
    main()
