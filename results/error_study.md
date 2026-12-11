## A. Strip, Mohr-Coulomb phi = 20 deg, weightless, smooth (exact Nc = 14.835)

| Variant | elements | DOF | q_max/c | error | q_plateau/c | error | time [s] | converged |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
| A0 hex8 baseline (verification mesh) | 2016 | 12654 | 15.424 | +3.97% | 15.184 | +2.35% | 46 | True |
| A1 hex8 + fine zone 3B x 1.5B | 2016 | 12654 | 15.522 | +4.63% | 15.290 | +3.07% | 52 | True |
| A2 hex8 + fine zone, larger domain 8B x 4B | 2204 | 13806 | 15.467 | +4.27% | 15.332 | +3.35% | 70 | True |
| A3 hex20 baseline grading | 504 | 11283 | 14.947 | +0.76% | 14.940 | +0.71% | 93 | True |
| A4 hex20 + fine zone 3B x 1.5B | 504 | 11283 | 14.950 | +0.78% | 14.943 | +0.73% | 75 | True |

## B. Rough square, Tresca (published 3D FE, 2006: Nc = 5.897)

| Variant | elements | DOF | Nc | vs 5.90 | time [s] | converged | Krylov its |
|---|---:|---:|---:|---:|---:|:---:|---:|
| B1 hex8 coarse, direct | 1960 | 7425 | 6.4699 | +9.71% | 47 | True | 0 |
| B2 hex8 coarse, PCG | 1960 | 7425 | 6.4699 | +9.71% | 47 | True | 2516 |
| B2m hex8 medium, PCG | 3888 | 14079 | 6.3149 | +7.08% | 114 | True | 3587 |
| B3 hex20 coarse | 245 | 4128 | 6.6458 | +12.69% | 21 | True | 0 |
| B4 hex20 medium | 486 | 7680 | 6.4356 | +9.13% | 87 | True | 0 |
| B5 hex20 fine | 968 | 14472 | 6.2727 | +6.36% | 480 | True | 0 |

## B. Rough square, Tresca (published 3D FE, 2006: Nc = 5.897)

| Variant | elements | DOF | Nc | vs 5.90 | time [s] | converged | Krylov its |
|---|---:|---:|---:|---:|---:|:---:|---:|
| B2f hex8 fine, PCG | 7260 | 25392 | 6.1954 | +5.05% | 411 | True | 4471 |
| B2x hex8 extra-fine, PCG | 13851 | 47040 | 6.0980 | +3.40% | 1550 | True | 5841 |

