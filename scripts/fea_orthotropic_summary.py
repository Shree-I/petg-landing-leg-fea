"""Stresses by material direction for the orthotropic v2.1 landing runs (LC2, nonlinear).

Two PrePoMax runs used elastic engineering constants aligned with the global axes:
  flat print    : layers stack in Z.  E_X 1700, E_Y 1800 (along the strut), E_Z 1500 MPa;
                  G_XY 650, G_XZ 550, G_YZ 550 MPa; all Poisson's ratios 0.38
  upright print : layers stack along the strut (Y).  E_X 1800, E_Y 1500, E_Z 1700 MPa;
                  G_XY 550, G_XZ 650, G_YZ 550 MPa; all Poisson's ratios 0.38
The stress and displacement fields were exported from PrePoMax to data/fea/ortho_*.csv.
This script finds the worst stress along the printed lines, across the layers and in
interlayer shear (pad top and foot excluded) and the foot's sideways deflection, and
checks each against its own allowable.

Run:  python scripts/fea_orthotropic_summary.py
Writes results/tables/fea_orthotropic_summary.csv
"""
import csv
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
DATA = REPO / "data" / "fea"
OUT = REPO / "results" / "tables"
STRENGTH_ALONG, STRENGTH_ACROSS = 30.0, 15.0   # MPa, printed lines / between layers
COLS = "MISES TRESCA S11 S22 S33 S12 S23 S13 SGN_MAX_ABS_PRI PRINCIPAL_MAX PRINCIPAL_MID PRINCIPAL_MIN".split()
# which stress component runs along the lines, across the layers, and which shears act between layers
CASES = {
    "flat print (layers in Z)":       dict(stress="ortho_flat_stress.csv", disp="ortho_flat_disp.csv",
                                           along="S22", across="S33", interlayer=("S23", "S13")),
    "upright print (layers along Y)": dict(stress="ortho_upright_stress.csv", disp="ortho_upright_disp.csv",
                                           along="S11", across="S22", interlayer=("S12", "S23")),
}

rows = []
for case, c in CASES.items():
    s = np.loadtxt(DATA / c["stress"], delimiter=",", skiprows=1)
    X, Y = s[:, 0], s[:, 1]
    S = {n: s[:, 3 + i] for i, n in enumerate(COLS)}
    body = (Y < 4) & (Y > -112)          # leaves out the clamped pad top and the loaded foot
    u = np.loadtxt(DATA / c["disp"], delimiter=",", skiprows=1)
    foot_u1 = u[u[:, 1] < -119.5, 4].mean()
    along = S[c["along"]][body].max()
    across = S[c["across"]][body].max()
    shear = max(np.abs(S[k][body]).max() for k in c["interlayer"])
    bending = S["S22"][body].max()       # tension along the strut axis: the bending stress
    governing = STRENGTH_ACROSS if c["across"] == "S22" else STRENGTH_ALONG
    r = {"case": case,
         "foot_deflection_U1_mm": round(foot_u1, 2),
         "peak_max_principal_MPa": round(S["PRINCIPAL_MAX"][body].max(), 2),
         "peak_tension_along_lines_MPa": round(along, 2),
         "peak_tension_across_layers_MPa": round(across, 2),
         "peak_interlayer_shear_MPa": round(shear, 2),
         "bending_stress_strength_MPa": governing,
         "safety_factor_bending": round(governing / bending, 2),
         "safety_factor_across_layers": round(STRENGTH_ACROSS / across, 2)}
    rows.append(r)
    print(f"== {case}")
    for k, v in r.items():
        if k != "case":
            print(f"  {k:<34} {v}")

OUT.mkdir(parents=True, exist_ok=True)
with open(OUT / "fea_orthotropic_summary.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print(f"written: {OUT / 'fea_orthotropic_summary.csv'}")
