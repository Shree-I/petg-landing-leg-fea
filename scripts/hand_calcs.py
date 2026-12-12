"""Hand calculations for the PETG drone landing leg (v1, v2, v2.1).

Every FEA and CFD result in this project was checked against these numbers first.
Units: N, mm, MPa, tonne (PrePoMax's mm-t-s system) unless a line says otherwise.

Run:  python scripts/hand_calcs.py
Writes results/tables/hand_calcs.csv and prints a readable summary.
"""
import csv
import math
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "results" / "tables"

# ---------------------------------------------------------------- inputs
MASS_KG = 1.6          # all-up mass of the 450-class drone
G = 9.81
LOAD_FACTOR = 4.0      # hard landing, 4 g (assumed)
LEGS_SHARING = 2       # tilted touchdown: two legs take the load
MU = 0.5               # friction, plastic foot on rough ground (assumed)
L = 120.0              # pad underside to foot contact (mm)
RHO = 1.27e-9          # PETG density (t/mm^3) = 1270 kg/m^3
E_NOM, E_LOW, E_HIGH = 1800.0, 1400.0, 2120.0   # MPa, data-sheet range
STRENGTH_FLAT, STRENGTH_UPRIGHT, SAFETY = 30.0, 15.0, 1.5
CAP_THICKNESS = 3.0    # solid end caps of the hollow strut (mm)

DESIGNS = {             # OD, ID, root fillet radius, tip mass (t), print direction
    "v1":   dict(OD=10.0, ID=6.0, r=1.0, tip=0.0,    print="upright"),
    "v2":   dict(OD=12.0, ID=7.0, r=4.0, tip=0.0,    print="flat"),
    "v2.1": dict(OD=12.5, ID=7.0, r=4.0, tip=0.8e-6, print="flat"),   # 0.8 g TPU foot cap
}
# Kt read from Shigley Table A-15, Fig. A-15-9 (round shaft, shoulder fillet, bending),
# D/d = 3 curve, at r/d of each design; FEA peaks are the converged linear LC2 values.
KT_CHART = {"v1": 1.80, "v2.1": 1.31}
FEA_PEAK_LINEAR = {"v1": 35.31, "v2.1": 13.15}

# Convection estimate (Hilpert correlation, cylinder in cross-flow)
U_AIR = 3.0            # m/s, conservative share of the propeller downwash
NU_AIR = 1.65e-5       # m^2/s, air at the ~40 degC film temperature
K_AIR = 0.0269         # W/(m K)
PR_AIR = 0.706
K_PETG = 0.20          # W/(m K)

# Motor excitation (2212 920 KV, 4S, 10 x 4.5 in two-blade props)
PROP_D_M = 0.254
RHO_AIR = 1.2
CT_RANGE = (0.08, 0.10)
HOVER_RPM_USED = (5500.0, 6500.0)   # band used for the checks (thrust tables)
BAND_MARGIN = 0.10


def tube(OD, ID):
    A = math.pi / 4 * (OD**2 - ID**2)
    I = math.pi / 64 * (OD**4 - ID**4)
    return A, I


def hilpert(Re):
    for lo, hi, C, m in ((0.4, 4, 0.989, 0.330), (4, 40, 0.911, 0.385), (40, 4000, 0.683, 0.466),
                         (4000, 40000, 0.193, 0.618), (40000, 400000, 0.027, 0.805)):
        if lo <= Re < hi:
            return C * Re**m * PR_AIR**(1 / 3)
    raise ValueError("Re outside the Hilpert table")


rows = []


def add(design, quantity, value, unit, note=""):
    rows.append(dict(design=design, quantity=quantity, value=round(value, 4), unit=unit, note=note))


# ---------------------------------------------------------------- loads
F_axial = MASS_KG * G * LOAD_FACTOR / LEGS_SHARING
F_side = MU * F_axial
add("all", "axial landing force (LC1)", F_axial, "N", "1.6 kg x 9.81 x 4 g / 2 legs")
add("all", "sideways friction force (LC2)", F_side, "N", "0.5 x axial")

for name, d in DESIGNS.items():
    A, I = tube(d["OD"], d["ID"])
    c = d["OD"] / 2
    M = F_side * L
    add(name, "tube area A", A, "mm^2")
    add(name, "second moment of area I (hollow)", I, "mm^4")
    add(name, "root bending moment, LC2", M, "N mm", "F_side x L")
    add(name, "nominal bending stress (hollow section)", M * c / I, "MPa", "M c / I")
    add(name, "axial stress", F_axial / A, "MPa")
    strength = STRENGTH_FLAT if d["print"] == "flat" else STRENGTH_UPRIGHT
    add(name, "allowable stress", strength / SAFETY, "MPa", f"printed {d['print']}, safety factor 1.5")
    add(name, "foot deflection, LC2 (linear)", F_side * L**3 / (3 * E_NOM * I), "mm", "F L^3 / 3 E I")
    for K, label in ((2.0, "fixed-free"), (0.7, "fixed-pinned")):
        for E, el in ((E_NOM, "nominal"), (E_LOW, "low")):
            add(name, f"Euler Pcr, {label}, E {el}", math.pi**2 * E * I / (K * L)**2, "N")
    Pcr_low = math.pi**2 * E_LOW * I / (2 * L)**2
    add(name, "buckling factor, fixed-free, low E", Pcr_low / F_axial, "-", "target >= 3")
    Pcr = math.pi**2 * E_NOM * I / (2 * L)**2
    add(name, "P-delta amplification 1/(1-P/Pcr)", 1 / (1 - F_axial / Pcr), "-")
    r_gyr = math.sqrt(I / A)
    add(name, "slenderness KL/r, fixed-free", 2 * L / r_gyr, "-", "Euler valid above ~34")
    # first bending frequency: tube (with 3 mm solid end caps) as a cantilever, 0.236 of its mass at the tip
    m_strut = RHO * (A * L + 2 * math.pi / 4 * d["ID"]**2 * CAP_THICKNESS)
    for E, el in ((E_NOM, "nominal"), (E_LOW, "low"), (E_HIGH, "high")):
        k = 3 * E * I / L**3
        f = math.sqrt(k / (0.236 * m_strut + d["tip"])) / (2 * math.pi)
        add(name, f"first bending frequency f1, E {el}", f, "Hz", "tip mass included" if d["tip"] else "")
    # convection and fin depth
    Re = U_AIR * d["OD"] / 1000 / NU_AIR
    Nu = hilpert(Re)
    h = Nu * K_AIR / (d["OD"] / 1000)
    add(name, "Reynolds number (strut, 3 m/s)", Re, "-")
    add(name, "Nusselt number (Hilpert)", Nu, "-")
    add(name, "film coefficient h (Hilpert)", h, "W/(m^2 K)")
    P_m, A_m2 = math.pi * d["OD"] / 1000, A * 1e-6
    add(name, "heat penetration depth 1/m", 1000 / math.sqrt(h * P_m / (K_PETG * A_m2)), "mm", "fin parameter")

# ---------------------------------------------------------------- stress concentration
for name, kt in KT_CHART.items():
    d = DESIGNS[name]
    I_solid = math.pi / 64 * d["OD"]**4           # the root is solid: cavity starts 3 mm below the pad
    sigma0 = F_side * L * (d["OD"] / 2) / I_solid
    add(name, "Kt from chart (Shigley Fig. A-15-9, D/d = 3)", kt, "-", f"r/d = {d['r'] / d['OD']:.2f}")
    add(name, "nominal stress, solid root section", sigma0, "MPa", "chart definition: I = pi d^4 / 64")
    add(name, "Kt from FEA (peak / nominal)", FEA_PEAK_LINEAR[name] / sigma0, "-", f"FEA peak {FEA_PEAK_LINEAR[name]} MPa")

# ---------------------------------------------------------------- motor excitation bands
T_motor = MASS_KG * G / 4
add("all", "hover thrust per motor", T_motor, "N")
for ct in CT_RANGE:
    n = math.sqrt(T_motor / (ct * RHO_AIR * PROP_D_M**4))
    add("all", f"hover speed from T = CT rho n^2 D^4, CT = {ct}", n * 60, "RPM")
lo, hi = (r / 60 for r in HOVER_RPM_USED)
add("all", "1P band to avoid (with 10% margin), low", lo * (1 - BAND_MARGIN), "Hz")
add("all", "1P band to avoid (with 10% margin), high", hi * (1 + BAND_MARGIN), "Hz")
add("all", "2P band to avoid (with 10% margin), low", 2 * lo * (1 - BAND_MARGIN), "Hz")
add("all", "2P band to avoid (with 10% margin), high", 2 * hi * (1 + BAND_MARGIN), "Hz")

# ---------------------------------------------------------------- output
OUT.mkdir(parents=True, exist_ok=True)
with open(OUT / "hand_calcs.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["design", "quantity", "value", "unit", "note"])
    w.writeheader(); w.writerows(rows)

width = max(len(r["quantity"]) for r in rows)
current = None
for r in rows:
    if r["design"] != current:
        current = r["design"]; print(f"\n== {current}")
    print(f"  {r['quantity']:<{width}}  {r['value']:>12.4g} {r['unit']:<10} {r['note']}")
print(f"\nwritten: {OUT / 'hand_calcs.csv'}")
