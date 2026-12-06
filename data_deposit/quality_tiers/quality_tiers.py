#!/usr/bin/env python3
"""
Quality-tier / pathway-viability analysis for the GoldDIGR Revision-2 response
(internal checklist item 2).

Input : SI-data/052026-all-DFT-IRC-energies-cleaned.csv  (154,135 DFT-complete archives)
Output: quality_tiers.csv   - per-record tier/flag fields (released with the dataset)
        quality_tiers_summary.txt - all counts/percentages quoted in the letter and SI

Definitions (operational, stated wherever quoted):
  Record  = one DFT-complete charge/spin-variant calculation archive (row of the CSV).
  Stem    = record key with the trailing _<charge>_<mult> tokens removed
            (collapses charge/spin variants of the same transition-state candidate).
  DOI     = first two '/'-separated components of the key.

Flags per record:
  sane      : all four barriers (xTB fwd/rev, DFT fwd/rev) finite and |x| < 500 kcal/mol
  xtb_pos   : xTB forward AND reverse IRC barriers > 0 (negative => failed IRC propagation)
  dft_pos   : DFT forward AND reverse barriers > 0 (negative can be an artifact of the
              non-reoptimized DFT TS; NOT required for the recommended tier, reported anyway)

Tiers:
  T1 full DFT-complete   : all records in the CSV
  T2 recommended         : sane AND xtb_pos  (same validity filter as the SI S7 benchmark)
  T2s strict             : T2 AND dft_pos
"""
import csv, math, sys, os, json
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "052026-all-DFT-IRC-energies-cleaned.csv")
OUT_CSV = os.path.join(HERE, "quality_tiers.csv")
OUT_TXT = os.path.join(HERE, "quality_tiers_summary.txt")

THRESHOLDS = [10, 15, 20, 25, 30, 35, 40, 50]

def stem_of(key):
    head, _, tail = key.rpartition("/")
    toks = tail.split("_")
    if len(toks) >= 3:
        try:
            int(toks[-2]); int(toks[-1])
            return head + "/" + "_".join(toks[:-2])
        except ValueError:
            pass
    return key

def doi_of(key):
    parts = key.split("/")
    return "/".join(parts[:2]) if len(parts) >= 2 else key

records = []
with open(SRC) as f:
    for r in csv.DictReader(f):
        key = r["key"]
        try:
            dft_f = float(r["DFT_barrier_from_first_opt_kcalmol"])
            dft_r = float(r["DFT_barrier_from_last_opt_kcalmol"])
            ts = float(r["IRC_TS_kcalmol"]); L = float(r["IRC_Left_kcalmol"]); R = float(r["IRC_Right_kcalmol"])
            xtb_f, xtb_r = ts - L, ts - R
            parse_ok = all(map(math.isfinite, (dft_f, dft_r, xtb_f, xtb_r)))
        except (ValueError, KeyError):
            dft_f = dft_r = xtb_f = xtb_r = float("nan"); parse_ok = False
        sane = parse_ok and all(abs(x) < 500 for x in (dft_f, dft_r, xtb_f, xtb_r))
        xtb_pos = parse_ok and xtb_f > 0 and xtb_r > 0
        dft_pos = parse_ok and dft_f > 0 and dft_r > 0
        t2 = sane and xtb_pos
        records.append(dict(key=key, stem=stem_of(key), doi=doi_of(key),
                            dft_f=dft_f, dft_r=dft_r, xtb_f=xtb_f, xtb_r=xtb_r,
                            sane=sane, xtb_pos=xtb_pos, dft_pos=dft_pos,
                            tier2=t2, tier2_strict=t2 and dft_pos))

N = len(records)
n_sane = sum(r["sane"] for r in records)
n_xtbneg = sum(1 for r in records if not r["xtb_pos"])
n_runaway = sum(1 for r in records if r["sane"] is False)
n_t2 = sum(r["tier2"] for r in records)
n_t2s = sum(r["tier2_strict"] for r in records)

t2 = [r for r in records if r["tier2"]]
for r in records:
    r["dft_min"] = min(r["dft_f"], r["dft_r"]) if r["sane"] else float("nan")
    r["xtb_min"] = min(r["xtb_f"], r["xtb_r"]) if r["sane"] else float("nan")

def ladder(vals, thresholds):
    out = {}
    n = len(vals)
    for t in thresholds:
        c = sum(1 for v in vals if v <= t)
        out[t] = (c, 100.0 * c / n if n else 0.0)
    return out

lad_dft_min = ladder([r["dft_min"] for r in t2], THRESHOLDS)   # min(fwd,rev) DFT
lad_dft_f   = ladder([r["dft_f"] for r in t2], THRESHOLDS)     # forward DFT
lad_xtb_min = ladder([r["xtb_min"] for r in t2], THRESHOLDS)

def quantiles(vals, qs=(0.05, 0.25, 0.5, 0.75, 0.95)):
    s = sorted(vals); n = len(s)
    return {q: s[min(n - 1, int(q * n))] for q in qs} if n else {}

q_dftmin = quantiles([r["dft_min"] for r in t2])

# ---- competitive / higher-barrier / negative-example categorization ----
COMP_T = 30.0  # headline threshold: min(DFT fwd, rev) <= 30 kcal/mol
n_comp = sum(1 for r in t2 if r["dft_min"] <= COMP_T)
n_high = n_t2 - n_comp
n_neg_examples = N - n_t2  # invalid xTB IRC or runaway values: retained as QC-negative examples
for r in records:
    r["category"] = ("competitive" if r["tier2"] and r["dft_min"] <= COMP_T else
                     "higher_barrier" if r["tier2"] else "negative_example")

# ---- stem-level dedup (collapse charge/spin variants, keep lowest valid dft_min) ----
best_by_stem = {}
for r in t2:
    b = best_by_stem.get(r["stem"])
    if b is None or r["dft_min"] < b["dft_min"]:
        best_by_stem[r["stem"]] = r
n_stems_t2 = len(best_by_stem)
n_stems_all = len({r["stem"] for r in records})

# ---- within-publication ranking (stem level, valid records only) ----
by_doi = defaultdict(list)
for r in best_by_stem.values():
    by_doi[r["doi"]].append(r["dft_min"])
n_dois = len(by_doi)
multi = {d: sorted(v) for d, v in by_doi.items() if len(v) >= 2}
n_dois_multi = len(multi)
n_stems_in_multi = sum(len(v) for v in multi.values())
spreads = [v[-1] - v[0] for v in multi.values()]
gaps = [v[1] - v[0] for v in multi.values()]  # gap between best and runner-up
n_doi_best_comp = sum(1 for v in multi.values() if v[0] <= COMP_T)
n_doi_all_comp = sum(1 for v in multi.values() if v[-1] <= COMP_T)
q_spread = quantiles(spreads)
q_gap = quantiles(gaps)

# ---- write per-record tier file ----
with open(OUT_CSV, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["key", "stem", "doi", "xtb_fwd_kcalmol", "xtb_rev_kcalmol",
                "dft_fwd_kcalmol", "dft_rev_kcalmol",
                "flag_sane_lt500", "flag_xtb_positive", "flag_dft_positive",
                "tier2_recommended", "tier2_strict", "category"])
    for r in records:
        w.writerow([r["key"], r["stem"], r["doi"],
                    f"{r['xtb_f']:.4f}", f"{r['xtb_r']:.4f}",
                    f"{r['dft_f']:.4f}", f"{r['dft_r']:.4f}",
                    int(r["sane"]), int(r["xtb_pos"]), int(r["dft_pos"]),
                    int(r["tier2"]), int(r["tier2_strict"]), r["category"]])

# ---- summary ----
L = []
A = L.append
A("QUALITY-TIER / PATHWAY-VIABILITY ANALYSIS  (2026-07-21)")
A(f"source: {SRC}")
A(f"denominator (T1, DFT-complete archives): {N}")
A("")
A(f"validity flags: sane(|x|<500 all four barriers): {n_sane} ({100*n_sane/N:.1f}%)")
A(f"  records with negative xTB fwd or rev barrier (failed IRC): {n_xtbneg} ({100*n_xtbneg/N:.1f}%)")
A(f"T2 recommended (sane AND xTB fwd/rev > 0): {n_t2} ({100*n_t2/N:.1f}%)")
A(f"T2 strict (T2 AND DFT fwd/rev > 0):        {n_t2s} ({100*n_t2s/N:.1f}%)")
A(f"stems (charge/spin-collapsed) total: {n_stems_all}; with a valid T2 variant: {n_stems_t2}")
A("")
A("barrier ladder on T2, min(DFT fwd, DFT rev) [kcal/mol]:")
for t in THRESHOLDS:
    c, p = lad_dft_min[t]; A(f"  <= {t:>3}: {c:>7} ({p:.1f}%)")
A("barrier ladder on T2, forward DFT barrier:")
for t in THRESHOLDS:
    c, p = lad_dft_f[t]; A(f"  <= {t:>3}: {c:>7} ({p:.1f}%)")
A("barrier ladder on T2, min(xTB fwd, rev):")
for t in THRESHOLDS:
    c, p = lad_xtb_min[t]; A(f"  <= {t:>3}: {c:>7} ({p:.1f}%)")
A(f"quantiles of min-DFT barrier on T2: {json.dumps({str(k): round(v,1) for k,v in q_dftmin.items()})}")
A("")
A(f"categories over all {N} DFT-complete archives (headline threshold {COMP_T:.0f} kcal/mol on min DFT barrier):")
A(f"  competitive     (T2, min DFT <= {COMP_T:.0f}): {n_comp} ({100*n_comp/N:.1f}%)")
A(f"  higher-barrier  (T2, min DFT  > {COMP_T:.0f}): {n_high} ({100*n_high/N:.1f}%)")
A(f"  negative-example (invalid xTB IRC / runaway): {n_neg_examples} ({100*n_neg_examples/N:.1f}%)")
A("")
A("within-publication ranking (stem level, T2 only):")
A(f"  publications (DOIs) with >=1 valid pathway: {n_dois}")
A(f"  publications with >=2 valid pathways: {n_dois_multi} ({100*n_dois_multi/n_dois:.1f}%), holding {n_stems_in_multi} pathways")
A(f"  within-DOI barrier spread (max-min) quantiles: {json.dumps({str(k): round(v,1) for k,v in q_spread.items()})}")
A(f"  best-vs-runner-up gap quantiles: {json.dumps({str(k): round(v,1) for k,v in q_gap.items()})}")
A(f"  multi-pathway DOIs whose BEST pathway is competitive (<= {COMP_T:.0f}): {n_doi_best_comp} ({100*n_doi_best_comp/n_dois_multi:.1f}%)")
A(f"  multi-pathway DOIs where ALL pathways are competitive: {n_doi_all_comp} ({100*n_doi_all_comp/n_dois_multi:.1f}%)")
A("   => in the complement, the corpus retains documented non-competitive alternatives alongside the viable pathway")

open(OUT_TXT, "w").write("\n".join(L) + "\n")
print("\n".join(L))
print(f"\nwrote {OUT_CSV} and {OUT_TXT}")
