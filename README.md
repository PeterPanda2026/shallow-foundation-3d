# Shallow foundation analysis in 3D and 2D — LEM and FEM (Python)

A self-contained Python package (NumPy + SciPy only) for the ultimate bearing capacity and
load–settlement response of 3D shallow foundations by

1. **LEM — limit-equilibrium bearing-capacity theory** (`shallow_foundation/lem.py`):
   methods `classic`, `general_a`, `general_b`, `general_c`, `ec7` (EN 1997-1 Annex D) and
   the empirical `undrained_chart`, for strip / square / rectangular / circular footings,
   with shape, depth and load-inclination factors, the effective-area method for eccentric loads, and
   water-table corrections.
2. **FEM — 3D elasto-plastic finite elements** (`shallow_foundation/fem.py`):
   8-node B-bar hexahedra, Mohr–Coulomb / Tresca soil with an exact closed-form return
   mapping in principal-stress space and its consistent tangent, full Newton–Raphson with
   line search, a displacement-controlled rigid footing (smooth or rough), quarter-symmetric
   3D meshes or plane-strain slices, optional self-weight (K0 initial stresses) and surcharge.
3. **FEM — 2D plane-strain and axisymmetric finite elements** (`shallow_foundation/fem2d.py`):
   strip footings (plane strain) and circular footings (axisymmetric) with 4-node B-bar or
   8-node quadrilaterals, sharing the material model and the Newton solver of the 3D code.
   About 10–50× cheaper than a 3D slice for the same resolution, so much finer meshes are
   affordable.

Every part is checked against published or exact benchmark solutions (see
[Verification](#verification)).

## Layout

```
shallow_foundation_3d/
├── shallow_foundation/
│   ├── lem.py          LEM bearing capacity (all methods, factors, effective area, water)
│   ├── fem.py          3D FEM: Hex8 B-bar / Hex20 elements, rigid/flexible footing analyses
│   ├── fem2d.py        2D FEM: plane-strain / axisymmetric Quad4 B-bar / Quad8 elements and meshes
│   ├── material.py     Mohr-Coulomb/Tresca return mapping + consistent tangent
│   ├── mesh.py         graded structured hexahedral meshes (quarter 3D, plane-strain slice)
│   └── analytical.py   reference solutions (elastic half-space, finite layer, exact strip, published Nc)
├── verification/
│   ├── lem_cases.py    LEM benchmark checks
│   └── fem_cases.py    FEM benchmark checks (3D: F1–F5, 2D: F6–F8)
├── tests/              pytest suite (unit tests + fast benchmarks, ~20 s)
├── examples/          example_square_footing.py (3D), example_2d.py (strip and circle)
├── run_verification.py writes results/verification_report.md and results/load_settlement.png
└── results/
```

## Quick start

```powershell
pip install -r requirements.txt
```

```python
from shallow_foundation import lem
from shallow_foundation.mesh import footing_mesh_3d
from shallow_foundation.material import MohrCoulomb
from shallow_foundation.fem import FootingFEM

# LEM
soil = lem.Soil(c=10, phi=28, gamma=18, gamma_sat=19.5)
ftg = lem.Footing(B=2.0, L=3.0, Df=1.2, shape="rectangle")
r = lem.bearing_capacity(soil, ftg, "general_c", lem.Loads(V=2500, HB=200, MB=150), water_depth=2.0)
print(r.qu, r.Qu, r.Nc, r.sc, r.dc, r.ic)

# FEM: rough rigid square footing, B = 2 m, on undrained clay c_u = 40 kPa
mesh = footing_mesh_3d(B=2.0, extent=2.5, depth=2.0, n_in=8, n_out=10, n_z=12, h_edge_frac=0.04)
fem = FootingFEM(mesh, MohrCoulomb(E=12000, nu=0.3, c=40, phi=0), rough=True)
res = fem.rigid_footing(settlement=0.08, nsteps=14, growth=1.15, verbose=1)
print(res.q_ult)                          # gross ultimate pressure [kPa]
res.settlement, res.pressure              # load-settlement curve

# 2D FEM: rough rigid circular footing, D = 2 m (axisymmetric); axisymmetric=False -> strip
from shallow_foundation.fem2d import Footing2D, footing_mesh_2d
mesh2 = footing_mesh_2d(B=2.0, extent=2.5, depth=2.0, n_in=20, n_out=40, n_z=40,
                        h_edge_frac=0.008, axisymmetric=True)
res2 = Footing2D(mesh2, MohrCoulomb(E=12000, nu=0.3, c=40, phi=0), rough=True).rigid_footing(
    settlement=0.3, nsteps=24, growth=1.12)
print(res2.q_ult / 40)                    # Nc of the circle (exact: 6.05)
```

Run the checks:

```powershell
python -m pytest -q tests
```

```powershell
python run_verification.py --quick
```

```powershell
python run_verification.py
```

## Theory summary

### LEM

`q_u = c Nc sc dc ic + q Nq sq dq iq + ½ γ' B' Nγ sγ dγ iγ`, with `Nq = e^{π tanφ} tan²(45°+φ/2)`,
`Nc = (Nq−1) cotφ` (exact strip solution; the original tabulated factors for `method="classic"`) and

| method | Nγ | shape / depth / inclination |
|---|---|---|
| `classic` | closed-form fit `2(Nq+1)tanφ/(1+0.4 sin4φ)` | sc = 1.3, sγ = 0.8 (square), 0.6 (circle); none |
| `general_a` | `(Nq−1) tan(1.4φ)` | Kp-based s, d; `(1−θ/90)²`, `(1−θ/φ)²` |
| `general_b` | `1.5 (Nq−1) tanφ` | `1+Nq/Nc·B'/L'`, `1+B'/L' sinφ`, `1−0.4B'/L'`; k = D/B or atan(D/B); α1 = α2 = 5; additive φ = 0 form |
| `general_c` | `2 (Nq+1) tanφ` | `1+Nq/Nc·B/L`, `1+B/L tanφ`, `1−0.4B/L`; `iq = (1−H/(V+A'c cotφ))^m` |
| EC7 Annex D | `2 (Nq−1) tanφ` | `sq = 1+B'/L' sinφ`, `sγ = 1−0.3B'/L'`, `sc = (sq Nq−1)/(Nq−1)`; no depth factors; undrained `(π+2) cu sc ic + q` |
| `undrained_chart` | – | `Nc = 5 (1+0.2 D/B)(1+0.2 B/L)`, D/B ≤ 2.5 (φ = 0 only) |

`N_override=(Nc, Nq, Nγ)` lets you reproduce textbook calculations that read factors from a table.

### FEM

* **Element**: trilinear hexahedron, 2×2×2 Gauss points, B-bar mean-dilatation
  — avoids volumetric locking of isochoric Tresca plastic flow.
* **Material**: `f = k σ1 − σ3 − 2c√k`, `k = (1+sinφ)/(1−sinφ)`; potential with ψ
  (associated by default). Returns to the main plane, the two edges and the apex are
  closed form (published principal-space algorithms); the consistent tangent is built in
  principal space (including the spin terms) and rotated back — verified against finite
  differences to ~1e-9.
* **Solver**: displacement control of all footing nodes (rigid footing; rough = horizontal
  displacements fixed), full Newton–Raphson with the consistent tangent, elastic predictor
  and step-increment extrapolation, backtracking line search, convergence
  `‖R_free‖ ≤ 10⁻⁶ |reaction|`. Sparse LU (SuperLU) each iteration.
* **Boundary conditions**: rollers on the symmetry planes and the far vertical sides,
  fixed base. Quarter model → pressures are averages over the full footing.

### 2D FEM (`fem2d.py`)

* Coordinates (x, z), half model x ≥ 0; x = r for axisymmetry. Strains keep the 6-component
  form of the 3D code with ε_yy = 0 (plane strain) or ε_yy = u/r (hoop strain), so the same
  Mohr–Coulomb return mapping and consistent tangent are used. Axisymmetric integrals are
  per radian (weight r).
* Elements: `quad4` (2×2 Gauss, B-bar including the hoop term, default) or `quad8`
  (serendipity, 2×2 reduced or 3×3 full integration).
* `Footing2D` subclasses the 3D `FootingFEM`, so `rigid_footing`, `flexible_elastic`, self
  weight, surcharge and the PCG option behave identically. Surface loads are integrated
  consistently along the top edges (including r for axisymmetry).

## Verification

`python run_verification.py` regenerates `results/verification_report.md` (every check
with its source) and `results/load_settlement.png`. Summary of the full run
(**86 / 86 benchmark checks pass**: 61 LEM + 25 FEM (14 for the 3D solver, 11 for the 2D
solver); the full run takes about 20 min, 7–10 min of it the fine 3D mesh with the PCG solver):

### LEM (61 checks)

| Benchmark | Source | Result |
|---|---|---|
| L1 Nc, Nq, Nγ for φ = 0–40° (general_c, classic, general_a, general_b, ec7) | standard foundation-engineering textbook tables | all within the rounding of the printed tables |
| L1 Nc vs exact closed form | exact plasticity solution | exact |
| L2 classic-method square footing worked example (B = 2 m, Df = 1.5 m, c' = 20 kPa, φ' = 25°) | standard foundation-engineering textbook | q_u = 1078.29 kPa, Q_all = 1438 kN reproduced with the textbook factors; with the code's own Nγ fit q_u is +1.0 % |
| L3 undrained limits (strip 2+π, undrained_chart 6.0 / 7.5, ec7 6.17, general_c 6.14, general_a 6.17) | exact plasticity solution; empirical undrained chart; EN 1997-1 D.3 | exact |
| L4 effective area B' = B − 2e, water-table cases, EC7 shape factors | effective-area method; textbook water-table cases; EN 1997-1 D.4 | exact |

### FEM

| Benchmark | Reference | FEM | Error |
|---|---|---|---|
| F1 flexible square load, σz/q below centre at z = 0.22, 0.52, 0.99, 1.44 B (element averages) | elastic half-space, exact: 0.951, 0.683, 0.342, 0.191 | 0.949, 0.683, 0.341, 0.191 | −0.17 % to +0.04 % |
| F1 centre settlement, layer H = 6B | finite-layer approximation: E s/(qB) = 0.939 | 0.951 | +1.3 % |
| F2 strip, Tresca, smooth | exact 2+π = 5.142 | 5.204 | +1.2 % |
| F2 strip, Tresca, rough | exact 2+π = 5.142 | 5.259 | +2.3 % |
| F3 strip, Mohr–Coulomb φ = 20°, weightless, hex8 | exact 14.83 | 15.42 | +4.0 % (tol. 5 %) |
| F3 strip, Mohr–Coulomb φ = 20°, weightless, hex20 | exact 14.83 | 14.95 | +0.8 % (tol. 2 %) |
| F4 rough square, Tresca, 3 meshes (7.4k / 14k / 25k DOF) | — | 6.470 / 6.315 / 6.195 | — |
| F4 rough square, Richardson h → 0 (p = 1.17) | published 3D FE (2006): 5.90 | 5.79 (≈ 5.75 after calibrating the extrapolation on the strip, see diagnosis) | −1.8 % (−2.5 %) |
| F4 extrapolated value inside limit-analysis bounds | published limit analysis (2004): 5.52 – 6.22 | 5.79 | inside |

**2D solver** (`fem2d.py`, 4-node B-bar quadrilaterals, 11k DOF, edge elements 0.004B):

| Benchmark | Reference | FEM | Error |
|---|---|---|---|
| F6 flexible strip load, σz/q below centre at z ≈ 0.25, 0.5, 1.0 B | exact plane-strain solution | 0.961, 0.818, 0.562 | 0.00 % to +0.27 % |
| F6 flexible circular load, σz/q below centre at z ≈ 0.25, 0.5, 1.0 B | exact axisymmetric solution | 0.914, 0.646, 0.296 | −0.05 % to +0.04 % |
| F7 strip, Tresca, smooth / rough | exact 2+π = 5.142 | 5.170 / 5.209 | +0.5 % / +1.3 % |
| F7 strip, Mohr–Coulomb φ = 20°, weightless, smooth | exact 14.83 | 15.14 | +2.0 % (tol. 3 %) |
| F8 circle, Tresca, smooth | exact axisymmetric 5.69 | 5.73 | +0.8 % |
| F8 circle, Tresca, rough | exact axisymmetric 6.05 | 6.10 | +0.9 % |

The 2D strip errors are 2–3× smaller than those of the 3D plane-strain slice (F2) because
the 2D mesh is 2.5× finer at the footing edge for a fraction of the cost. The circle
benchmarks (F8) are new: the 3D code has no circular meshes, so these are the only checks
of a circular footing; they also show the LEM shape factor for a circle on clay (ec7:
Nc·sc = 6.17) is within 2 % of the exact rough-circle value.

Notes on the FEM results

* Displacement-based FE limit loads converge **from above**; the error is concentrated at
  the footing edge/corner singularities. Use the Richardson-extrapolated value (or a fine
  mesh) for quantitative work — a single coarse 3D mesh over-predicts Nc by 5–10 %.
* Point-wise Gauss-point stresses of trilinear hexahedra oscillate by several percent;
  element-averaged stresses agree with the half-space solution to < 0.2 %. Post-process with averages.
* The associated φ = 20° case shows a slowly rising post-collapse branch (dilatant flow in a
  laterally confined domain); the reported value is the maximum at a settlement of 0.08 B.
* **LEM vs FEM (informational, F5)**: for the surface square footing on clay, the LEM shape
  factors give Nc·sc = 6.0 (undrained_chart), 6.14 (general_c) and 6.17 (ec7, general_a), i.e. +3.6 % to
  +6.5 % above the extrapolated 3D FEM value 5.79, consistent with the published 3D FE study (2006),
  which found sc = 1.147 rather than 1.2 for a rough square footing.

### Reference values used

The published 3D values are stored in `shallow_foundation/analytical.py`
(`PUBLISHED_3D_NC`). The published 3D FE value (2006) is computed from the study's fitted shape
factor `sc = 1 + 0.214 B/L − 0.067 (B/L)²` and the published limit-analysis bounds (2004) are as
quoted in the literature; please check them against the original papers before relying on
them in design documents.

## Error-reduction study (`verification/error_study.py`)

**A. MC strip, φ = 20° (exact 14.835)**: same element budget for each variant.

| Variant | DOF | q_max error | q_plateau error |
|---|---:|---:|---:|
| hex8 baseline | 12.7k | +3.97 % | +2.35 % |
| hex8 + fine zone to 3B | 12.7k | +4.63 % | +3.07 % |
| hex8 + fine zone, domain 8B × 4B | 13.8k | +4.27 % | +3.35 % |
| **hex20** baseline | 11.3k | **+0.76 %** | +0.71 % |
| hex20 + fine zone | 11.3k | +0.78 % | +0.73 % |

Element type dominates: hex8 is too stiff for dilatant frictional flow, and its post-collapse
rise is mostly an element artifact (not boundary confinement). Use `element="hex20"` for φ > 0.
`res.q_collapse()` (onset of plateau) removes the drift for hex8.

**B. Rough square, Tresca (published FE: 5.90)**

| Variant | DOF | Nc | error | time |
|---|---:|---:|---:|---:|
| hex8 coarse / medium / fine / extra-fine (PCG) | 7k / 14k / 25k / 47k | 6.470 / 6.315 / 6.195 / 6.098 | +9.7 / +7.1 / +5.1 / +3.4 % | 47 / 114 / 411 / 1550 s |
| hex20 coarse / medium / fine | 4k / 8k / 14k | 6.646 / 6.436 / 6.273 | +12.7 / +9.1 / +6.4 % | 21 / 87 / 480 s |

* In 3D Tresca the error is set by resolving the footing edge/corner singularity: hex20 is only
  marginally better per DOF than B-bar hex8 and ~4× slower (denser matrices).
* `solver="pcg"` (CG preconditioned by a once-factorised elastic stiffness) gives identical
  results 2–2.6× faster than refactorising every iteration (fine mesh: 411 s vs 1062 s).
* Extrapolation h → 0 is sensitive to the estimated order: hex8 levels 1–3 → 5.79, levels 2–4 →
  5.67; hex20 → 5.71. Best estimate ≈ 5.7 ± 0.1, inside the published limit-analysis bounds (5.52–6.22),
  2–4 % below the published FE value. Remaining lever: local (unstructured) refinement at the
  footing edges/corner, which this structured mesher cannot do.

## Why the FEM errors are large: diagnosis (`diagnostics/`)

Scripts `diagnostics/d1_*.py` … `d7_*.py`; their outputs are in `diagnostics/logs/` and
`diagnostics/shear_bands.png`.

| # | Experiment | Finding |
|---|---|---|
| D1 | Plane-strain strip on meshes graded **exactly like** the four 3D square meshes | Strip errors +10.2 / +8.2 / +6.6 / +5.3 % (rough), i.e. the same size as the 3D errors (+9.7 … +3.4 %). The 3D error is a resolution effect, not a 3D/corner effect. |
| D2 | Richardson extrapolation on that strip (exact answer known) | Order drifts 1.09 → 0.82; extrapolation gives +0.8 % (levels 1-3) and −1.4 % (levels 2-4). Calibrating the 3D extrapolations (5.79, 5.67) by these biases gives **5.75 for both**. |
| D3 | Refine only the edge, or only the mechanism zone | Edge-only refinement stalls at +4.0 % (zone ≈ 0.1B); zone-only refinement stalls at +3.6 % (edge 0.04B). A fitted model `err[%] ≈ 56·h_edge/B + 38·h_zone/B` predicts the uniform meshes of D4 (9.4 / 4.7 / 2.3 % vs measured 8.4 / 4.4 / 2.3 %). |
| D4 | Uniform meshes, hex8 and hex20 | hex8: 8.4 → 4.4 → 2.3 %, order p = 0.94. hex20 at the same node spacing: 3.6 → 2.4 %, order drops to 0.57, and 2.7× the run time. |
| D5 | hex8 (B-bar / plain) vs hex20 at equal node spacing, Tresca / MC ψ = 20° / MC ψ = 0 | hex8 excess over hex20: +0.4 % (Tresca), **+3.7 % (dilatant MC)**, +0.5 % (ψ = 0, runs not fully converged: indicative). Plain hex8 (no B-bar): +10.7 %. |
| D6 | Shear-strain maps at collapse | FE deformation fills the classical wedge–fan–passive zone; strain concentrates in the elements at the footing edge (the fan centre) and the outer slip line is smeared over a few elements, sharpening with refinement. |
| D7 | 3D square: domain 4B × 3.5B, 28 steps, tolerance 1e-9 | Steps and tolerance change Nc by < 0.02 %; the larger domain by −0.4 % (upper bound). Not the cause. |

**Conclusions**

1. **First-order convergence from discontinuous mechanisms.** The exact rigid-plastic collapse
   field has a singular point at the footing edge (every slip line of the fan passes through it,
   with a finite velocity jump) and velocity discontinuities along the outer slip line. A
   continuous displacement-based FE field must smear these over about an element, adding
   dissipation in proportion to h (error ≈ 0.85·h/B for uniform hex8). Higher-order interpolation
   cannot remove this: hex20 converges no faster, so the error per unit cost is worse.
2. **About 60 % of the error comes from the footing edge, about 40 % from the mechanism zone.**
   Both have to be refined together; refining one stalls at the level set by the other.
3. **The meshes used in 3D are coarse where it matters** (edge 0.026–0.05B, zone ≈ 0.07–0.12B),
   because structured refinement propagates through the whole domain and cost grows as h⁻³.
   This, not anything 3D-specific, explains the 3–10 % errors.
4. **Dilatant MC adds a locking error for hex8.** B-bar imposes one volumetric strain per
   element, which conflicts with plastic dilation ε_v = sinψ·γ in narrow shear zones; this gives
   the extra ~3.7 % for φ = ψ = 20° (and a slowly rising post-collapse curve). hex20 does not
   suffer from it, which is why it fixes the MC strip but not the Tresca square.
5. **Extrapolation needs calibration.** With a fixed refinement ratio on graded meshes the
   apparent order is not yet asymptotic; Richardson can be off by ±1.5 %. Calibrated on the strip,
   the rough-square value is **Nc ≈ 5.75**, about 2.5 % below the published 3D FE value (2006: 5.90),
   which is itself a displacement-FE result converging from above (no exact solution exists).
6. **Not the cause:** solver tolerance, load-step size, domain truncation (< 0.5 %), the return
   mapping (tangent verified to 1e-9) and elastic accuracy (< 0.2 %).

**What would actually reduce the error:** mesh refinement concentrated at the footing edge and
along the slip lines (unstructured or adaptive meshing), hex20 for frictional soil, and an
iterative solver (`solver="pcg"`) to afford it. Rigorous alternatives are finite-element limit
analysis with velocity-discontinuity elements (as used in published 3D limit analyses), which represents
the slip lines exactly.

## Limitations

* FEM: structured meshes for rectangular/square footings in 3D; circular footings only
  through the axisymmetric 2D solver (vertical load only, no eccentricity), small strains, linear elastic–perfectly plastic soil, no interface elements (fully
  smooth or fully rough base), embedment only via surcharge. Self-weight is implemented
  (K0 initial stresses, verified to be in equilibrium) but no Nγ benchmark is run because
  associated-flow Nγ analyses converge slowly with this element.
* `q_ult` is the maximum pressure reached, so push the footing far enough to see a plateau:
  the settlement at collapse scales with c/E (≈ 0.03 B for E = 1000 c, ≈ 0.1–0.2 B for
  E = 300 c). Check `res.pressure` has levelled off.
* Runtime: a direct sparse LU is refactorised every Newton iteration; 25k DOF ≈ 15–20 min on
  a laptop (`python run_verification.py --quick` takes a few minutes).
* 2D `quad8` elements: accurate for Tresca (strip +0.3 %, circle +0.6 % in trials) but
  2–3× slower than `quad4`, and the associated φ = 20° strip did not fully converge in
  trials; `quad4` (B-bar) is the default and is used for all 2D benchmarks.
* LEM: The classic method's Nγ uses a published closed-form fit (≈1–5 % from tabulated values);
  general_b inclination exponents default to α1 = α2 = 5.

## License

Released under the MIT License; see [LICENSE](LICENSE).
