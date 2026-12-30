#!/usr/bin/env python3
"""
Inject the UMI from a separate index FASTQ into R1/R2 read names.

The Loripes libraries carried the UMI differently; here it arrives as its own
file (<run>_UMI_S*_I1_001.fastq.gz), so this reads three FASTQs in lockstep
and rewrites the read name as  <name>_<UMI>  which is the format umi_tools
expects at the dedup step.

Streams gzip in and out - never loads a file into memory.

Usage:
    python inject_umi.py --r1 X_R1.fastq.gz --r2 X_R2.fastq.gz \
                         --umi X_UMI.fastq.gz --out DIR --sample X
"""
import argparse
import gzip
import os
import sys


def reader(path):
    with gzip.open(path, "rt") as fh:
        while True:
            name = fh.readline().rstrip("\n")
            if not name:
                return
            seq = fh.readline().rstrip("\n")
            plus = fh.readline().rstrip("\n")
            qual = fh.readline().rstrip("\n")
            yield name, seq, plus, qual


def base_id(name):
    """'@A00... 1:N:0:AT' -> '@A00...' ; also tolerates trailing /1 /2."""
    n = name.split()[0]
    if n.endswith("/1") or n.endswith("/2"):
        n = n[:-2]
    return n


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--r1", required=True)
    p.add_argument("--r2", required=True)
    p.add_argument("--umi", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--expect-len", type=int, default=0,
                   help="warn if UMI length differs")
    a = p.parse_args()

    os.makedirs(a.out, exist_ok=True)
    o1 = os.path.join(a.out, f"{a.sample}_R1.umi.fastq.gz")
    o2 = os.path.join(a.out, f"{a.sample}_R2.umi.fastq.gz")

    n = 0
    bad_sync = 0
    umi_lens = set()

    with gzip.open(o1, "wt", compresslevel=4) as w1, \
         gzip.open(o2, "wt", compresslevel=4) as w2:
        for (h1, s1, p1, q1), (h2, s2, p2, q2), (hu, su, pu, qu) in zip(
                reader(a.r1), reader(a.r2), reader(a.umi)):

            # Fail loudly on desynchronised files rather than silently
            # attaching the wrong UMI to every read.
            if base_id(h1) != base_id(hu) or base_id(h1) != base_id(h2):
                bad_sync += 1
                if bad_sync <= 3:
                    print(f"SYNC ERROR at record {n}:\n  R1 {h1}\n  R2 {h2}\n  UMI {hu}",
                          file=sys.stderr)
                if bad_sync > 100:
                    sys.exit("ABORT: >100 desynchronised records - files are not in the same order")

            umi = su.strip()
            umi_lens.add(len(umi))
            new1 = f"{base_id(h1)}_{umi}"
            new2 = f"{base_id(h2)}_{umi}"
            w1.write(f"{new1}\n{s1}\n{p1}\n{q1}\n")
            w2.write(f"{new2}\n{s2}\n{p2}\n{q2}\n")
            n += 1
            if n % 5_000_000 == 0:
                print(f"  {n:,} pairs", file=sys.stderr, flush=True)

    print(f"{a.sample}: {n:,} pairs written")
    print(f"{a.sample}: UMI lengths observed = {sorted(umi_lens)}")
    if a.expect_len and umi_lens != {a.expect_len}:
        print(f"WARNING: expected UMI length {a.expect_len}", file=sys.stderr)
    if bad_sync:
        print(f"WARNING: {bad_sync} desynchronised records", file=sys.stderr)


if __name__ == "__main__":
    main()
