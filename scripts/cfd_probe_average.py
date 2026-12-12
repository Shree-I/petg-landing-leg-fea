"""Time-averaged leg temperatures from the OpenFOAM probes (case A, hover).

Reads cfd/LL_v2_1_CHT_A/postProcessing/petg/legProbes/0/T, averages from t = 0.3 s
(the unsteady wake has settled into a repeating pattern by then) and reports mean, min and max.

Run:  python scripts/cfd_probe_average.py
Writes results/tables/cfd_probe_temperatures.csv
"""
import csv
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
PROBES = REPO / "cfd" / "LL_v2_1_CHT_A" / "postProcessing" / "petg" / "legProbes" / "0" / "T"
OUT = REPO / "results" / "tables"
T_START = 0.3
NAMES = ["root fillet (x -7.2, y -1 mm)", "pad edge (x -14, y 0.3 mm)",
         "strut -5 mm", "strut -10 mm", "strut -20 mm"]

locs = [line.split("(")[1].split(")")[0] for line in open(PROBES) if line.startswith("# Probe")]
data = np.loadtxt(PROBES, comments="#")
t, T = data[:, 0], data[:, 1:] - 273.15
sel = t >= T_START
print(f"{sel.sum()} samples from t = {t[sel][0]:.3f} to {t[sel][-1]:.3f} s")

OUT.mkdir(parents=True, exist_ok=True)
with open(OUT / "cfd_probe_temperatures.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["probe", "location_m", "mean_C", "min_C", "max_C"])
    for i, name in enumerate(NAMES):
        v = T[sel, i]
        w.writerow([name, locs[i], round(v.mean(), 2), round(v.min(), 2), round(v.max(), 2)])
        print(f"  {name:<30} mean {v.mean():6.2f} C   range {v.min():6.2f} to {v.max():6.2f} C")
print(f"written: {OUT / 'cfd_probe_temperatures.csv'}")
