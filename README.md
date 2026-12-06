# Connector Contact Spring — Automated FEA Design Study

![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB)
![FEA](https://img.shields.io/badge/FEA-scikit--fem%20P2-2c7fb8)
![MATLAB](https://img.shields.io/badge/MATLAB-PDE%20Toolbox-0076A8)
![License](https://img.shields.io/badge/license-MIT-green)

Sizing the cantilever contact spring of a connector terminal with finite-element analysis,
validated against beam theory and automated end-to-end: **one command runs about 450 FEA models,
writes the result tables, draws the design map and generates a PDF report in about 15 s.**

```bash
cd python && python run_all.py
```

![Design map](figures/fig3_design_map.png)

## 1. Problem

Inside a terminal, a thin bronze spring is pushed down by the mating pin and presses back on it.
Two requirements pull in opposite directions:

- the **contact normal force** must stay high enough for a reliable electrical contact,
- the **bending stress** at the root must stay below yield, or the spring relaxes after a few matings.

The pin deflects the spring by δ = 0.30 ± 0.05 mm (tolerance stack). The worst case for contact is the
smallest deflection; the worst case for yielding is the largest. The study searches the length *L* and
thickness *h* that satisfy both.

| Item | Value |
|---|---|
| Material | Phosphor bronze C51900 (CuSn6), H04: E = 110 GPa, ν = 0.34, R<sub>p0.2</sub> = 586 MPa |
| Width | b = 1.0 mm (fixed by the terminal pitch) |
| Deflection | δ = 0.30 ± 0.05 mm |
| Force requirement | F ≥ 0.5 N at δ<sub>min</sub> = 0.25 mm |
| Stress requirement | σ ≤ R<sub>p0.2</sub> / 1.25 = 469 MPa at δ<sub>max</sub> = 0.35 mm |
| Design space | L = 3.0–7.0 mm (step 0.25), h = 0.15–0.40 mm (step 0.01) → 442 designs |

*The force target, safety factor and tolerance are assumptions chosen for this study, not values
from a specific product. Material data: see [Sources](#sources).*

## 2. Model

- **FEA:** 2-D plane stress, quadratic triangles (P2), [scikit-fem](https://github.com/kinnala/scikit-fem).
  Clamp at the root; the tip edge receives a prescribed vertical displacement −δ.
  The contact force is the reaction on the tip edge.
- **Hand calculation:** Euler–Bernoulli cantilever,
  F = 3EIδ / L³ with I = bh³/12, and σ<sub>root</sub> = 6FL / (bh²).
- **Root stress in the FEA:** the clamp corner is a stress singularity (the raw value never converges,
  see below). The root stress is therefore extrapolated linearly from the top-fibre stress at
  x ∈ [h, 3h], where the field is regular.
- **Linearity:** the model is linear, so each geometry is solved once at δ = 1 mm and scaled to δ<sub>min</sub>
  and δ<sub>max</sub>.

## 3. Verification

**Mesh convergence** (L = 5 mm, h = 0.25 mm, δ = 0.30 mm):

![Mesh convergence](figures/fig1_mesh_convergence.png)

The contact force and the extrapolated root stress converge to within 0.1 % of beam theory.
The raw stress next to the clamp corner rises from 501 to 580 MPa as the mesh is refined, a singular
point, which is why it is not used as the design value.

**Validation over all 442 designs:** FEA and beam theory agree within **−1.0 % to +0.1 %** for both force
and stress. The largest differences occur for the stubbiest springs (L/h ≈ 8), where shear
deformation, ignored by Euler–Bernoulli theory, makes the spring slightly softer.

![Validation](figures/fig2_validation.png)

## 4. Results

| | Value |
|---|---|
| FEA runs in the sweep | 442 (≈ 12 s) |
| Feasible designs | 40 / 442 |
| **Selected design** (largest worst-case margin) | **L = 7.00 mm, h = 0.32 mm** |
| Contact force at δ<sub>min</sub> | 0.66 N (margin 1.31) |
| Root stress at δ<sub>max</sub> | 377 MPa (margin 1.24) |
| Contact force at δ<sub>nom</sub> | 0.79 N |

![Stress field of the selected design](figures/fig4_stress_field.png)

**Design insight.** With a fixed deflection, the stress grows as σ ∝ E·h·δ / L² while the force grows as
F ∝ E·b·h³·δ / L³. A longer spring lowers the stress faster than it lowers the force, which lets it be
made thicker. **Length is therefore the main lever**: below L = 5.25 mm no thickness on the grid satisfies both
requirements, and the best design sits at the longest length the housing allows. The intuitive
starting point L = 5 mm, h = 0.25 mm already reaches 495 MPa at the *nominal* deflection and fails.

The full numbers are in [`results/summary.txt`](results/summary.txt) and
[`results/design_sweep.csv`](results/design_sweep.csv); the generated report is
[`report/contact_spring_report.pdf`](report/contact_spring_report.pdf).

## 5. Repository structure

```
.
├── python/
│   ├── run_all.py              # the whole study: convergence, validation, sweep, figures, PDF
│   └── spring/model.py         # material, beam theory, plane-stress P2 FEA
├── matlab/                     # same workflow with the MATLAB PDE Toolbox
│   ├── material_cusn6.m
│   ├── beam_theory.m
│   ├── fea_pde.m               # one FEA model (createpde, static-planestress)
│   ├── check_one_design.m      # FEA vs beam theory for the baseline design
│   └── run_sweep.m             # automated sweep, CSV and design map
├── results/                    # CSV tables and summary (generated)
├── figures/                    # PNG figures (generated)
└── report/                     # PDF report (generated)
```

## 6. How to run

**Python** (3.10+):
```bash
pip install numpy matplotlib scikit-fem
cd python
python run_all.py
```

**MATLAB** (R2018a+ with Partial Differential Equation Toolbox):
```matlab
cd matlab
check_one_design      % expected: F ≈ 1.030 N, sigma_root ≈ 495 MPa
run_sweep             % full sweep with the PDE Toolbox
```
The results and figures in this README were produced by the Python pipeline; the MATLAB scripts
implement the same workflow with the PDE Toolbox.

## 7. Limitations and next steps

- 2-D plane stress, linear elastic, small deflection; the spring is a straight rectangular beam.
  For b ≫ h a plate model (E / (1 − ν²), about 13 % stiffer) is more accurate.
- The pin is modelled as a prescribed tip displacement; no contact friction or plating.
- Next steps: tapered spring profile for uniform stress, 3-D model of the real terminal geometry
  (Siemens NX), stress relaxation at temperature, Joule heating under current.

## Sources

- Elastic modulus of phosphor bronze: [MakeItFrom — UNS C51100](https://www.makeitfrom.com/material-properties/UNS-C51100-CW450K-Phosphor-Bronze)
- Poisson's ratio: [MakeItFrom — UNS C51000](https://www.makeitfrom.com/material-properties/UNS-C51000-CW451K-Phosphor-Bronze)
- Yield strength of C51900, H04 temper: [AZoM — Copper UNS C51900](https://www.azom.com/article.aspx?ArticleID=8920)

## Author

**Dinh Quoc Dat** — Mechatronics Engineering, HCMUTE
datquocdinh.mechatronics@gmail.com · [LinkedIn](https://www.linkedin.com/in/dinh-quoc-dat-056329415/) ·
[GitHub](https://github.com/dinhquocdat-mechatronics)

Released under the MIT License.
