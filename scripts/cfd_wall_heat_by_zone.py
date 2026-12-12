"""Heat flux, wall temperature and film coefficient h for each zone of the leg surface (CFD case A).

Reads the wall surface files written by Allpost2 (wallQT2: T and wallHeatFlux on the air-side
leg wall at t = 0.3 ... 0.8 s), splits the surface into pad / fillet / strut / foot by height,
and computes, per zone and time, the area-weighted heat flux q, wall temperature Tw and
h = q / (Tw - T_inf), with T_inf = 35 degC (the inflow air and the film sink used in PrePoMax).

Run:  python scripts/cfd_wall_heat_by_zone.py
Writes results/tables/cfd_h_by_zone.csv
"""
import csv
import glob
from pathlib import Path

import numpy as np

from vtk_io import read_polydata, polygon_areas_centroids

REPO = Path(__file__).resolve().parents[1]
SURF = REPO / "cfd" / "LL_v2_1_CHT_A" / "postProcessing" / "fluid" / "wallQT2"
OUT = REPO / "results" / "tables"
T_INF = 308.15
# zone boundaries along the leg axis y (mm): pad underside y = 0, R4 fillet to y = -4, foot from y = -114.6
ZONES = ["pad", "fillet", "strut", "foot", "whole leg"]


def zone_of(y_mm):
    return np.where(y_mm > -0.05, 0, np.where(y_mm > -4.05, 1, np.where(y_mm > -114.6, 2, 3)))


per_time = {z: [] for z in ZONES}
times = []
for f in sorted(glob.glob(str(SURF / "*" / "patch.vtk"))):
    pts, polys, data = read_polydata(f, fields=("T", "wallHeatFlux"))
    A, C = polygon_areas_centroids(pts, polys)
    q, T = data["wallHeatFlux"][:, 0], data["T"][:, 0]
    zid = zone_of(C[:, 1] * 1000)
    times.append(Path(f).parent.name)
    for zi, z in enumerate(ZONES):
        m = np.ones(len(A), bool) if z == "whole leg" else zid == zi
        a = A[m].sum()
        Q = (q[m] * A[m]).sum()
        Tw = (T[m] * A[m]).sum() / a
        per_time[z].append((a * 1e6, Q, Q / a, Tw - 273.15, (Q / a) / (Tw - T_INF)))

print(f"times averaged: {', '.join(times)} s")
OUT.mkdir(parents=True, exist_ok=True)
with open(OUT / "cfd_h_by_zone.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["zone", "area_mm2", "heat_out_W", "mean_q_W_m2", "mean_wall_T_C", "h_W_m2K",
                "h_min_W_m2K", "h_max_W_m2K", "h_PrePoMax_mW_mm2C"])
    print(f"{'zone':<10}{'area mm2':>10}{'Q W':>9}{'q W/m2':>9}{'Tw C':>8}{'h W/m2K':>10}   (range)")
    for z in ZONES:
        a = np.array(per_time[z]); mu = a.mean(0)
        w.writerow([z, round(mu[0], 1), round(mu[1], 4), round(mu[2], 1), round(mu[3], 2), round(mu[4], 2),
                    round(a[:, 4].min(), 2), round(a[:, 4].max(), 2), round(mu[4] / 1000, 5)])
        print(f"{z:<10}{mu[0]:10.1f}{mu[1]:9.4f}{mu[2]:9.1f}{mu[3]:8.2f}{mu[4]:10.2f}   ({a[:, 4].min():.1f} to {a[:, 4].max():.1f})")
print(f"written: {OUT / 'cfd_h_by_zone.csv'}")
