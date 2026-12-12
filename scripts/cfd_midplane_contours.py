"""Mid-plane (z = 0) temperature and air-speed contours from the OpenFOAM CHT case.

Reads the cutPlane.vtk slices written by Allslice (postProcessing/fluid/midFluid/<t>/ and
postProcessing/petg/midSolid/<t>/), averages the snapshots 0.3 to 0.8 s and saves two figures.
OpenFOAM writes only the numbers; this script draws them (the same job as ParaView, scripted).

Run:  python scripts/cfd_midplane_contours.py
Writes results/figures/cfd_midplane_temperature.png and cfd_midplane_velocity.png
"""
import glob
from collections import Counter
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from matplotlib.collections import LineCollection
from scipy.interpolate import griddata
from scipy.spatial import cKDTree

from vtk_io import read_polydata, fan_triangles

REPO = Path(__file__).resolve().parents[1]
PP = REPO / "cfd" / "LL_v2_1_CHT_A" / "postProcessing"
OUT = REPO / "results" / "figures"


def load(region, name, fields):
    files = sorted(glob.glob(str(PP / region / name / "*" / "cutPlane.vtk")))
    pts, polys, d0 = read_polydata(files[0], fields)
    acc = {k: [v] for k, v in d0.items()}
    for f in files[1:]:
        p, _, d = read_polydata(f, fields)
        assert np.allclose(p, pts), "slices must share one mesh"
        for k, v in d.items():
            acc[k].append(v)
    return pts * 1000.0, polys, {k: np.mean(v, 0) for k, v in acc.items()}


Pf, polf, Ff = load("fluid", "midFluid", ("T", "U"))
Ps, pols, Fs = load("petg", "midSolid", ("T",))
Tf, Ts = Ff["T"][:, 0] - 273.15, Fs["T"][:, 0] - 273.15
Uf = Ff["U"]; Um = np.linalg.norm(Uf[:, :2], axis=1)
ts = fan_triangles(pols)
triF = mtri.Triangulation(Pf[:, 0], Pf[:, 1], fan_triangles(polf))
triS = mtri.Triangulation(Ps[:, 0], Ps[:, 1], ts)
edges = Counter(tuple(sorted(e)) for t in ts for e in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])))
bedges = np.array([e for e, c in edges.items() if c == 1])   # leg outline

plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.titlelocation": "left",
                     "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 400, "savefig.bbox": "tight"})
VIEWS = [(-30, 30, -125, 6), (-20, 20, -16, 6)]   # whole leg, root close-up (mm)


def outline(ax, color):
    ax.add_collection(LineCollection(Ps[bedges][:, :, :2], colors=color, linewidths=0.6, zorder=5))


def setup(ax, v):
    ax.set_xlim(v[0], v[1]); ax.set_ylim(v[2], v[3]); ax.set_aspect("equal")
    ax.set_xlabel("x (mm)"); ax.set_ylabel("y (mm)")


def labels(ax):
    ax.text(0, 2.5, "PETG leg", ha="center", va="center", fontsize=7, zorder=6)
    ax.text(0, -9.5, "sealed\ncavity", ha="center", va="center", fontsize=7, zorder=6)


def letter(ax, s, dx=-0.18):
    ax.text(dx, 1.02, s, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")


def new_fig():
    return plt.subplots(1, 2, figsize=(7.2, 4.6), gridspec_kw=dict(width_ratios=[0.85, 1.6], wspace=0.35))


OUT.mkdir(parents=True, exist_ok=True)

# temperature of air and leg on one 35-55 degC scale
norm = matplotlib.colors.Normalize(35, 55)
fig, axs = new_fig()
for ax, v in zip(axs, VIEWS):
    m = ax.tripcolor(triF, Tf, shading="gouraud", cmap="inferno", norm=norm, rasterized=True)
    ax.tripcolor(triS, Ts, shading="gouraud", cmap="inferno", norm=norm, rasterized=True)
    outline(ax, "white"); setup(ax, v)
labels(axs[1])
axs[0].set_title("Heat stays in the pad")
axs[1].set_title("Root at 47 °C beside a ~40 °C pocket of air")
cb = fig.colorbar(m, ax=axs[1], orientation="horizontal", fraction=0.07, pad=0.22)
cb.set_label("Temperature (°C)"); cb.set_ticks([35, 40, 45, 50, 55])
letter(axs[0], "a"); letter(axs[1], "b", -0.1)
fig.savefig(OUT / "cfd_midplane_temperature.png")

# in-plane air speed with streamlines (grid points inside the leg are masked)
treeF, treeS = cKDTree(Pf[:, :2]), cKDTree(Ps[:, :2])
unorm = matplotlib.colors.Normalize(0, 3.2)
fig, axs = new_fig()
for ax, v, dens in zip(axs, VIEWS, (1.0, 1.4)):
    m = ax.tripcolor(triF, Um, shading="gouraud", cmap="viridis", norm=unorm, rasterized=True)
    ax.tripcolor(triS, np.zeros_like(Ts), cmap=matplotlib.colors.ListedColormap(["#BDBDBD"]), rasterized=True)
    outline(ax, "black")
    nx = 220; ny = int(nx * (v[3] - v[2]) / (v[1] - v[0]))
    gx, gy = np.meshgrid(np.linspace(v[0], v[1], nx), np.linspace(v[2], v[3], ny))
    pts = np.c_[gx.ravel(), gy.ravel()]
    U_ = griddata(Pf[:, :2], Uf[:, 0], pts); V_ = griddata(Pf[:, :2], Uf[:, 1], pts)
    inside = treeS.query(pts)[0] < treeF.query(pts)[0]
    U_[inside] = np.nan; V_[inside] = np.nan
    ax.streamplot(gx, gy, U_.reshape(gx.shape), V_.reshape(gx.shape), density=dens,
                  color="white", linewidth=0.5, arrowsize=0.6, zorder=4)
    setup(ax, v)
labels(axs[1])
axs[0].set_title("The pad slows the air along the strut")
axs[1].set_title("Air at the fillet is almost still")
cb = fig.colorbar(m, ax=axs[1], orientation="horizontal", fraction=0.07, pad=0.22)
cb.set_label("In-plane air speed (m/s)"); cb.set_ticks([0, 1, 2, 3])
letter(axs[0], "a"); letter(axs[1], "b", -0.1)
fig.savefig(OUT / "cfd_midplane_velocity.png")
print("written:", OUT / "cfd_midplane_temperature.png", "and", OUT / "cfd_midplane_velocity.png")
