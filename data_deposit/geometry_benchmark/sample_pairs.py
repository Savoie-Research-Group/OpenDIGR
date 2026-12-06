#!/usr/bin/env python3
"""
Geometry benchmark (Revision-2 internal checklist item 3), step 1 — sample
matched pairs. Frame: recommended-tier (T2) records from quality_tiers.csv,
whose keys name per-reaction archives <key>.tar.zst containing both input.xyz
(as-published) and ts_final_geometry.xyz (xTB-refined TS).
Uniform random sample, fixed seed; writes sampled_keys.txt.
"""
import csv, os, random, sys

SEED = 20260721
N = int(sys.argv[1]) if len(sys.argv) > 1 else 8000
HERE = os.path.dirname(os.path.abspath(__file__))
TIERS = os.path.join(HERE, "..", "quality_tiers", "quality_tiers.csv")

keys = []
with open(TIERS) as f:
    for r in csv.DictReader(f):
        if r["tier2_recommended"] == "1":
            keys.append(r["key"])
print(f"T2 frame: {len(keys)} keys")
random.seed(SEED)
sample = sorted(random.sample(keys, min(N, len(keys))))
with open(os.path.join(HERE, "sampled_keys.txt"), "w") as f:
    f.write("\n".join(sample) + "\n")
print(f"sampled {len(sample)} (seed {SEED}) -> sampled_keys.txt")
