#!/usr/bin/env python3
"""
Step 3 — the geometry benchmark proper.

For each extracted pair (as-published input.xyz vs xTB ts_final_geometry.xyz):
  - verify identical element sequence (atom mapping is positional; mismatches
    are excluded and counted)
  - Kabsch-align on heavy atoms; report heavy-atom RMSD
  - metal-ligand first-shell distances (covalent-radii criterion on the xTB
    structure): per-bond |d_pub - d_xtb|
  - forming/breaking bond distances from All-reactions.txt bond changes
    (atom labels El<idx> are validated against the element at that index)
  - metal-centered L-M-L angles: |delta angle|
  - reaction-relevant dihedrals: k-i-j-l around each forming/breaking bond i-j
Stratified by metal block (3d/4d/5d), open/closed shell, and system size.

Outputs: geometry_benchmark_records.csv, geometry_benchmark_summary.txt
"""
import csv, glob, math, os, re, sys
from collections import defaultdict
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ALLRXN = os.path.join(HERE, "..", "All-reactions.txt")

TM3D = set("Sc Ti V Cr Mn Fe Co Ni Cu Zn".split())
TM4D = set("Y Zr Nb Mo Tc Ru Rh Pd Ag Cd".split())
TM5D = set("Hf Ta W Re Os Ir Pt Au Hg".split())
LN   = set("La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu".split())
METALS = TM3D | TM4D | TM5D | LN
RCOV = {"H":0.31,"B":0.84,"C":0.76,"N":0.71,"O":0.66,"F":0.57,"Si":1.11,"P":1.07,
        "S":1.05,"Cl":1.02,"Br":1.20,"I":1.39,"Se":1.20,"As":1.19,
        "Sc":1.70,"Ti":1.60,"V":1.53,"Cr":1.39,"Mn":1.39,"Fe":1.32,"Co":1.26,
        "Ni":1.24,"Cu":1.32,"Zn":1.22,"Y":1.90,"Zr":1.75,"Nb":1.64,"Mo":1.54,
        "Tc":1.47,"Ru":1.46,"Rh":1.42,"Pd":1.39,"Ag":1.45,"Cd":1.44,"Hf":1.75,
        "Ta":1.70,"W":1.62,"Re":1.51,"Os":1.44,"Ir":1.41,"Pt":1.36,"Au":1.36,
        "Hg":1.32,"La":2.07,"Na":1.66,"K":2.03,"Mg":1.41,"Ca":1.76,"Li":1.28,
        "Al":1.21,"Ga":1.22,"In":1.42,"Sn":1.39,"Pb":1.46,"Ce":2.04}
DEF_R = 1.5
BOND_SCALE = 1.3

def read_xyz(path):
    lines = open(path, errors="replace").readlines()
    n = int(lines[0].split()[0])
    syms, xyz = [], []
    for l in lines[2:2 + n]:
        t = l.split()
        syms.append(t[0].capitalize())
        xyz.append([float(t[1]), float(t[2]), float(t[3])])
    return syms, np.array(xyz)

def kabsch_rmsd(P, Q):
    p, q = P - P.mean(0), Q - Q.mean(0)
    C = p.T @ q
    V, S, W = np.linalg.svd(C)
    d = np.sign(np.linalg.det(V @ W))
    D = np.diag([1.0, 1.0, d])
    R = V @ D @ W
    diff = p @ R - q
    return float(np.sqrt((diff ** 2).sum() / len(P))), R

def angle(a, b, c):
    u, v = a - b, c - b
    cosv = np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v) + 1e-12)
    return math.degrees(math.acos(max(-1.0, min(1.0, cosv))))

def dihedral(a, b, c, d):
    b0, b1, b2 = a - b, c - b, d - c
    b1 /= (np.linalg.norm(b1) + 1e-12)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = np.dot(v, w); y = np.dot(np.cross(b1, v), w)
    return math.degrees(math.atan2(y, x))

def ddihedral(x, y):
    d = abs(x - y) % 360.0
    return min(d, 360.0 - d)

# bond changes per key
LBL = re.compile(r"([A-Z][a-z]?)(\d+)")
bond_changes = {}
for line in open(ALLRXN):
    if line.startswith("#") or "\t" not in line:
        continue
    key, changes = line.rstrip("\n").split("\t", 1)
    prs = []
    for ch in changes.split(";"):
        m = ch.split(":")[0]
        ats = m.split("-")
        if len(ats) == 2:
            m1, m2 = LBL.match(ats[0]), LBL.match(ats[1])
            if m1 and m2:
                prs.append(((m1.group(1), int(m1.group(2))), (m2.group(1), int(m2.group(2)))))
    bond_changes[key] = prs

rows, excl = [], defaultdict(int)
pair_dirs = sorted(root for root, dirs, files in os.walk(os.path.join(HERE, "pairs"))
                   if "ts_final_geometry.xyz" in files or "input.xyz" in files)
for pd_ in pair_dirs:
    key = os.path.relpath(pd_, os.path.join(HERE, "pairs"))
    fa, fb = os.path.join(pd_, "input.xyz"), os.path.join(pd_, "ts_final_geometry.xyz")
    if not (os.path.isfile(fa) and os.path.isfile(fb)):
        excl["missing_file"] += 1; continue
    try:
        sa, xa = read_xyz(fa); sb, xb = read_xyz(fb)
    except Exception:
        excl["parse_error"] += 1; continue
    if sa != sb:
        excl["element_sequence_mismatch"] += 1; continue
    heavy = [i for i, s in enumerate(sa) if s != "H"]
    if len(heavy) < 3:
        excl["too_small"] += 1; continue
    rmsd_h, _ = kabsch_rmsd(xa[heavy], xb[heavy])

    mets = [i for i, s in enumerate(sa) if s in METALS]
    ml_devs, ang_devs = [], []
    for mi in mets:
        rm = RCOV.get(sa[mi], DEF_R)
        shell = [j for j in range(len(sa)) if j != mi and
                 np.linalg.norm(xb[j] - xb[mi]) < BOND_SCALE * (rm + RCOV.get(sa[j], DEF_R))]
        for j in shell:
            ml_devs.append(abs(np.linalg.norm(xa[j] - xa[mi]) - np.linalg.norm(xb[j] - xb[mi])))
        for a_ in range(len(shell)):
            for b_ in range(a_ + 1, len(shell)):
                ang_devs.append(abs(angle(xa[shell[a_]], xa[mi], xa[shell[b_]]) -
                                    angle(xb[shell[a_]], xb[mi], xb[shell[b_]])))

    rb_devs, dih_devs, label_ok = [], [], True
    for (e1, i1), (e2, i2) in bond_changes.get(key, []):
        if i1 >= len(sa) or i2 >= len(sa) or sa[i1] != e1 or sa[i2] != e2:
            label_ok = False; continue
        rb_devs.append(abs(np.linalg.norm(xa[i1] - xa[i2]) - np.linalg.norm(xb[i1] - xb[i2])))
        n1 = [k for k in range(len(sa)) if k not in (i1, i2) and
              np.linalg.norm(xb[k] - xb[i1]) < BOND_SCALE * (RCOV.get(sa[k], DEF_R) + RCOV.get(sa[i1], DEF_R))]
        n2 = [k for k in range(len(sa)) if k not in (i1, i2) and
              np.linalg.norm(xb[k] - xb[i2]) < BOND_SCALE * (RCOV.get(sa[k], DEF_R) + RCOV.get(sa[i2], DEF_R))]
        if n1 and n2:
            k1, k2 = n1[0], n2[0]
            dih_devs.append(ddihedral(dihedral(xa[k1], xa[i1], xa[i2], xa[k2]),
                                      dihedral(xb[k1], xb[i1], xb[i2], xb[k2])))
    if not label_ok:
        excl["bond_label_mismatch_partial"] += 1

    mult = int(key.rsplit("_", 1)[-1])
    msyms = sorted({sa[i] for i in mets})
    block = ("5d" if any(s in TM5D for s in msyms) else
             "4d" if any(s in TM4D for s in msyms) else
             "3d" if any(s in TM3D for s in msyms) else
             "Ln" if any(s in LN for s in msyms) else "none")
    med = lambda v: round(float(np.median(v)), 4) if v else ""
    rows.append({"key": key, "natoms": len(sa), "metals": ";".join(msyms),
                 "block": block, "mult": mult,
                 "rmsd_heavy_A": round(rmsd_h, 4),
                 "n_ml_bonds": len(ml_devs), "med_ml_dev_A": med(ml_devs),
                 "n_rxn_bonds": len(rb_devs), "med_rxn_bond_dev_A": med(rb_devs),
                 "n_angles": len(ang_devs), "med_angle_dev_deg": med(ang_devs),
                 "n_dihedrals": len(dih_devs), "med_dihedral_dev_deg": med(dih_devs)})

with open(os.path.join(HERE, "geometry_benchmark_records.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    for r in rows:
        w.writerow(r)

def qstats(vals):
    if not vals:
        return "n=0"
    v = np.array(vals)
    return (f"n={len(v)} median={np.median(v):.3f} mean={v.mean():.3f} "
            f"q75={np.percentile(v,75):.3f} q90={np.percentile(v,90):.3f} q95={np.percentile(v,95):.3f}")

L = []
A = L.append
A("GEOMETRY BENCHMARK: as-published vs xTB-refined transition states")
A(f"pairs analyzed: {len(rows)}; exclusions: {dict(excl)}")
A("")
A("heavy-atom RMSD (A) after Kabsch alignment:")
A("  all: " + qstats([r["rmsd_heavy_A"] for r in rows]))
for b in ("3d", "4d", "5d", "Ln", "none"):
    A(f"  {b:>4}: " + qstats([r["rmsd_heavy_A"] for r in rows if r["block"] == b]))
A("  open-shell (mult>1): " + qstats([r["rmsd_heavy_A"] for r in rows if r["mult"] > 1]))
A("  closed-shell:        " + qstats([r["rmsd_heavy_A"] for r in rows if r["mult"] == 1]))
for size, lo, hi in (("<=50 atoms", 0, 50), ("51-100", 51, 100), (">100", 101, 10**9)):
    A(f"  {size:>11}: " + qstats([r["rmsd_heavy_A"] for r in rows if lo <= r["natoms"] <= hi]))
A("")
A("per-pair MEDIAN metal-ligand distance deviation (A):")
A("  all: " + qstats([r["med_ml_dev_A"] for r in rows if r["med_ml_dev_A"] != ""]))
for b in ("3d", "4d", "5d", "Ln"):
    A(f"  {b:>4}: " + qstats([r["med_ml_dev_A"] for r in rows if r["block"] == b and r["med_ml_dev_A"] != ""]))
A("")
A("per-pair MEDIAN forming/breaking bond distance deviation (A):")
A("  all: " + qstats([r["med_rxn_bond_dev_A"] for r in rows if r["med_rxn_bond_dev_A"] != ""]))
A("")
A("per-pair MEDIAN metal-centered L-M-L angle deviation (deg):")
A("  all: " + qstats([r["med_angle_dev_deg"] for r in rows if r["med_angle_dev_deg"] != ""]))
A("")
A("per-pair MEDIAN reaction-bond dihedral deviation (deg):")
A("  all: " + qstats([r["med_dihedral_dev_deg"] for r in rows if r["med_dihedral_dev_deg"] != ""]))

open(os.path.join(HERE, "geometry_benchmark_summary.txt"), "w").write("\n".join(L) + "\n")
print("\n".join(L))
