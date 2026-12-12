# PETG Drone Landing Leg: FEA and Conjugate Heat Transfer

Structural, buckling, modal and thermal assessment, and redesign, of a 3D-printed PETG landing leg
bolted under a drone motor. The baseline leg (v1) fails strength, stiffness and vibration; the
redesign (v2.1) passes every structural check and the hover thermal check at 18.8 g plus a 0.8 g
TPU foot cap. Every FEA result is checked against a hand calculation, the static model has a mesh
convergence study, and the convection assumption is checked with a conjugate heat transfer CFD
model whose results are fed back into the FEA.

**Tools:** SolidWorks (CAD) · PrePoMax 3.0.1 / CalculiX (FEA) · OpenFOAM 13 on WSL Ubuntu (CFD) · Python (hand calculations and post-processing)

**Full report:** [docs/PETG_Landing_Leg_Report.pdf](docs/PETG_Landing_Leg_Report.pdf)

## Results

| Check | Target | v1 (tube 10/6 mm, R1 fillet, printed upright) | v2.1 (tube 12.5/7 mm, R4 fillet, printed flat, 0.8 g cap) |
| --- | --- | --- | --- |
| Mass | as low as possible | 13.4 g | 18.8 g + 0.8 g cap |
| Peak max principal stress, LC2, nonlinear | ≤ allowable (10 MPa upright, 20 MPa flat) | 45.9 MPa (fail) | 14.5 MPa (pass) |
| Safety factor on design strength | ≥ 1.5 | 0.33 (fail) | 2.07 (pass) |
| Foot deflection, LC2, nonlinear | ≤ 6 mm | 16.0 mm (fail) | 5.2 mm (pass) |
| Buckling factor, foot free, lower-bound E | ≥ 3 | 3.14 (pass, thin) | 8.1 (pass) |
| First natural frequency across E = 1.4 to 2.12 GPa | 119 to 165 Hz, or above 238 Hz | 111.8 to 126.7 Hz (fail) | 128.0 to 157.6 Hz (pass) |
| Root temperature, hover (TH1) | ≤ 50 °C | 42.1 °C (pass) | 46.7 °C with CFD h (pass) |
| Root temperature, ground idle (TH2) | ≤ 50 °C | 49.0 °C (marginal) | 51.9 °C with scaled CFD h (1.9 °C over) |

The central trade-off: the thicker tube that fixed strength pushed the first natural frequency
into the propeller blade-pass band; tip mass from a soft foot cap pulled it back without giving up
stiffness.

### Highlights

- **Validation chain.** Hand calculation → linear FEA → mesh convergence → nonlinear check → CFD.
  Kt from Peterson's chart (Shigley Fig. A-15-9) is 1.80; the FEA gives 1.84. The nonlinear
  (P-delta) rise of 31% in v1 matches 1 / (1 − P/Pcr) = 1.31.
- **CFD changed the thermal answer.** The textbook correlation (Hilpert, h = 54 W/m²K) is right for
  the pad (CFD 52.5) but far too high for the fillet (15.7) and strut (3.2), which sit in slow,
  pre-warmed air under the pad. Fed back into PrePoMax as three zoned films, the FEA root
  temperature (46.7 °C) matches the CFD (46.8 °C).
- **Print direction is a design variable.** An orthotropic rerun shows the flat-printed v2.1 is
  safe against delamination (2.6 MPa across layers); printed upright, the same leg has a safety
  factor of 1.03 across layers and deflects 6.3 mm.

| Mid-plane temperature (CFD) | Mid-plane air speed (CFD) |
| --- | --- |
| ![temperature](results/figures/cfd_midplane_temperature.png) | ![velocity](results/figures/cfd_midplane_velocity.png) |

## Load cases and assumptions

| ID | Case | Loads and boundary conditions |
| --- | --- | --- |
| LC1 | Vertical hard landing | 1.6 kg drone, 4 g, two legs share: 31.4 N up the leg on the Ø6 mm foot flat; pad top fixed |
| LC2 | Landing with drift | LC1 plus friction 0.5 × 31.4 = 15.7 N sideways (surface traction on the foot flat) |
| B1 / B2 | Linear buckling | 1 N reference load; B1 foot free, B2 foot held sideways |
| Modal | Natural frequencies | Pad fixed, no load; 1P/2P bands from a 5,500 to 6,500 RPM hover |
| TH1 / TH2 | Steady heat | Pad top 55 °C, air 35 °C; film h = 54 (hover) or 10 W/m²K (ground idle) |

Assumed: 4 g load factor, friction 0.5, 55 °C pad, 3 m/s downwash, PETG E = 1.8 GPa nominal
(1.4 to 2.12 GPa checked), ν = 0.38, design strength 30 MPa printed flat / 15 MPa upright,
safety factor 1.5.

## Repository layout

```
cad/                      STEP files for v1, v2, v2.1; STL used for the CFD
fea/                      PrePoMax 3.0.1 models (.pmx), results included
  static/                 v1 LC2 (linear, nonlinear), v2.1 LC2 nonlinear, orthotropic flat and upright
  buckling/  modal/       v2.1 buckling (B1) and modal (with the 0.8 g cap as a point mass)
  thermal/                v2.1 TH1, TH2, and the TH1-CFD / TH2-CFD reruns with zoned film coefficients
cfd/LL_v2_1_CHT_A/        OpenFOAM 13 case (multi-region: air + PETG), scripts, logs, post-processed data
data/fea/                 Field exports from PrePoMax used by the scripts (CSV, mm and degC / MPa)
scripts/                  Python: hand calculations and all post-processing (see below)
results/tables/           CSV tables written by the scripts
results/figures/          Figures written by the scripts
docs/                     Project report (PDF)
```

## Scripts

All scripts find their inputs relative to the repository, so run them from anywhere:

| Script | What it does | Writes |
| --- | --- | --- |
| `scripts/hand_calcs.py` | Section properties, bending stress, deflection, Euler buckling, first frequency, Kt (chart vs FEA), Hilpert h, fin depth, motor speed and 1P/2P bands | `results/tables/hand_calcs.csv` |
| `scripts/cfd_probe_average.py` | Time-averages the five leg temperature probes (0.3 to 0.8 s) | `results/tables/cfd_probe_temperatures.csv` |
| `scripts/cfd_wall_heat_by_zone.py` | Wall heat flux and temperature on the leg surface → h for pad, fillet, strut, foot | `results/tables/cfd_h_by_zone.csv` |
| `scripts/cfd_midplane_contours.py` | Draws the mid-plane temperature and air-speed contours from the OpenFOAM slices | `results/figures/*.png` |
| `scripts/fea_probe_temperatures.py` | Reads the PrePoMax TH1-CFD / TH2-CFD fields at the CFD probe points | `results/tables/fea_probe_temperatures.csv` |
| `scripts/fea_orthotropic_summary.py` | Stresses by print direction and foot deflection for the orthotropic runs | `results/tables/fea_orthotropic_summary.csv` |
| `scripts/vtk_io.py` | Reader for OpenFOAM's ASCII legacy VTK surfaces (used by the CFD scripts) | — |

```
pip install -r requirements.txt
python scripts/hand_calcs.py
python scripts/cfd_wall_heat_by_zone.py
```

## Reproducing the CFD

The case runs in OpenFOAM 13 (openfoam.org). From an Ubuntu shell with OpenFOAM sourced:

```
cd cfd/LL_v2_1_CHT_A
./Allmesh       # blockMesh, snappyHexMesh, splitMeshRegions (fluid, petg), checkMesh
./Allsolve      # decomposePar, foamMultiRun on 8 processes, reconstructPar
./Allpost2      # wall heat flux and wall temperature on the leg surface (0.3 to 0.8 s)
./Allslice      # mid-plane slices of air T, U and leg T
```

Setup: air box ±50.3 mm (x, z) by −250 to +5 mm (y) with symmetry sides; 3 m/s downwash at 35 °C
from the top, pressure outlet at the bottom; pad top held at 55 °C; laminar air, no gravity; PETG
k = 0.20 W/mK with its heat capacity reduced 10,000× to reach steady state quickly (the steady
answer does not depend on it). `constant/geometry/legOuter.stl` is the v2.1 leg in metres with the
bolt holes capped. Time directories and processor folders are not stored; `./Allsolve` regenerates
them.

## Limitations

- The pad is fully fixed; a real arm flexes, so real deflection is slightly higher and real frequencies slightly lower.
- PETG is linear elastic; creep near 50 °C and softening with temperature are not modelled.
- The landing is quasi-static at 4 g; a dynamic drop analysis would replace the load factor.
- Linear buckling assumes a perfect leg; the factor of 3 covers imperfections without calculating them.
- One CFD case (hover, uniform 3 m/s, laminar); no rotating propeller or sideways wind.
- TH2-CFD scales the hover h values to ground idle, an upper-side estimate.
- Several orthotropic constants (E across lines and layers, shear moduli) are estimates, not measured.

## References

- R. E. Peterson, *Stress Concentration Factors*; charts as reproduced in Budynas & Nisbett, *Shigley's Mechanical Engineering Design*, Table A-15.
- Incropera, DeWitt, Bergman, Lavine, *Fundamentals of Heat and Mass Transfer*, Wiley: §7.4, Hilpert correlation.
- PETG data sheets: Polymaker PolyLite PETG (V5.2, V5.4), Jabil PETg, Prusament PETG, 3D-Fuel, Push Plastic, Spectrum, Oadby Plastics.
- PrePoMax (prepomax.fs.um.si), CalculiX, OpenFOAM (openfoam.org).

## License

MIT, see [LICENSE](LICENSE).
