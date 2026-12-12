"""Leg temperatures at the CFD probe points, read from PrePoMax thermal results.

The PrePoMax runs TH1-CFD (hover) and TH2-CFD (ground idle) use the zoned film coefficients
from the CFD. Their nodal temperature fields were exported from PrePoMax
(File > Export > Results > Field output) to data/fea/th1_cfd_temperature.csv and
th2_cfd_temperature.csv (columns X, Y, Z in mm, T in degC). This script reads the
temperature at the same five points as the CFD probes, by inverse-distance weighting of the
8 nearest nodes, so the two models can be compared point by point.

Run:  python scripts/fea_probe_temperatures.py
Writes results/tables/fea_probe_temperatures.csv
"""
import csv
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
DATA = REPO / "data" / "fea"
OUT = REPO / "results" / "tables"
POINTS = {"root fillet (x -7.2, y -1 mm)": (-7.2, -1.0, 0.0), "pad edge (x -14, y 0.3 mm)": (-14.0, 0.3, 0.0),
          "strut -5 mm": (-6.0, -5.0, 0.0), "strut -10 mm": (-6.0, -10.0, 0.0), "strut -20 mm": (-6.0, -20.0, 0.0)}
CASES = {"TH1-CFD (hover)": "th1_cfd_temperature.csv", "TH2-CFD (ground idle)": "th2_cfd_temperature.csv"}


def at_point(P, T, p, k=8):
    d = np.linalg.norm(P - np.array(p), axis=1)
    i = np.argsort(d)[:k]
    w = 1 / (d[i] + 1e-9)
    return (T[i] * w).sum() / w.sum()


OUT.mkdir(parents=True, exist_ok=True)
with open(OUT / "fea_probe_temperatures.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["case", "point", "T_C"])
    for case, fn in CASES.items():
        d = np.loadtxt(DATA / fn, delimiter=",", skiprows=1)
        P, T = d[:, :3], d[:, 3]
        print(f"== {case}  ({len(T)} nodes, {T.min():.1f} to {T.max():.1f} C)")
        for name, p in POINTS.items():
            v = at_point(P, T, p)
            w.writerow([case, name, round(v, 2)])
            print(f"  {name:<30} {v:6.2f} C")
print(f"written: {OUT / 'fea_probe_temperatures.csv'}")
