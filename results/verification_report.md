# Verification report: 3D shallow foundation LEM + FEM

Generated 2026-12-11 11:11, mode = full, runtime 1339 s.

**86 / 86 benchmark checks passed** (rows marked *info* are comparisons, not benchmarks).

## LEM (limit equilibrium / bearing-capacity theory)

| Case | Quantity | Computed | Reference | Error | Tol. | Result | Source |
|---|---|---:|---:|---:|---:|:---:|---|
| L1 factor table | Nc(phi=0) | 5.1416 | 5.1400 | +0.03% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nq(phi=0) | 1.0000 | 1.0000 | -0.00% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Ngamma general_c(phi=0) | 0.0000 | 0.0000 | 0.0000 | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nc(phi=10) | 8.3449 | 8.3500 | -0.06% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nq(phi=10) | 2.4714 | 2.4700 | +0.06% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Ngamma general_c(phi=10) | 1.2242 | 1.2200 | +0.35% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nc(phi=20) | 14.8347 | 14.8300 | +0.03% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nq(phi=20) | 6.3994 | 6.4000 | -0.01% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Ngamma general_c(phi=20) | 5.3863 | 5.3900 | -0.07% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nc(phi=25) | 20.7205 | 20.7200 | +0.00% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nq(phi=25) | 10.6621 | 10.6600 | +0.02% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Ngamma general_c(phi=25) | 10.8763 | 10.8800 | -0.03% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nc(phi=30) | 30.1396 | 30.1400 | -0.00% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nq(phi=30) | 18.4011 | 18.4000 | +0.01% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Ngamma general_c(phi=30) | 22.4025 | 22.4000 | +0.01% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nc(phi=35) | 46.1236 | 46.1200 | +0.01% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nq(phi=35) | 33.2961 | 33.3000 | -0.01% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Ngamma general_c(phi=35) | 48.0288 | 48.0300 | -0.00% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nc(phi=40) | 75.3131 | 75.3100 | +0.00% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nq(phi=40) | 64.1952 | 64.2000 | -0.01% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Ngamma general_c(phi=40) | 109.4105 | 109.4100 | +0.00% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nc classic(phi=0) | 5.7124 | 5.7000 | +0.22% | ±0.05 | PASS | standard textbook table |
| L1 factor table | Nq classic(phi=0) | 1.0000 | 1.0000 | -0.00% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nc classic(phi=20) | 17.6903 | 17.6900 | +0.00% | ±0.005 | PASS | standard textbook table |
| L1 factor table | Nq classic(phi=20) | 7.4387 | 7.4400 | -0.02% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nc classic(phi=25) | 25.1346 | 25.1300 | +0.02% | ±0.005 | PASS | standard textbook table |
| L1 factor table | Nq classic(phi=25) | 12.7204 | 12.7200 | +0.00% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nc classic(phi=30) | 37.1624 | 37.1600 | +0.01% | ±0.005 | PASS | standard textbook table |
| L1 factor table | Nq classic(phi=30) | 22.4557 | 22.4600 | -0.02% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nc classic(phi=40) | 95.6630 | 95.6600 | +0.00% | ±0.005 | PASS | standard textbook table |
| L1 factor table | Nq classic(phi=40) | 81.2708 | 81.2700 | +0.00% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Ngamma general_a(phi=10) | 0.3669 | 0.3700 | -0.85% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Ngamma general_a(phi=20) | 2.8709 | 2.8700 | +0.03% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Ngamma general_a(phi=30) | 15.6680 | 15.6700 | -0.01% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Ngamma general_a(phi=40) | 93.6907 | 93.6900 | +0.00% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Ngamma general_b(phi=20) | 2.9478 | 2.9500 | -0.07% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Ngamma general_b(phi=30) | 15.0698 | 15.0700 | -0.00% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Ngamma general_b(phi=40) | 79.5406 | 79.5400 | +0.00% | ±0.006 | PASS | standard textbook table |
| L1 factor table | Nc vs exact closed form (phi=0) | 5.1416 | 5.1416 | +0.00% | 0.0% | PASS | exact closed form |
| L1 factor table | Nc vs exact closed form (phi=20) | 14.8347 | 14.8347 | +0.00% | 0.0% | PASS | exact closed form |
| L1 factor table | Nc vs exact closed form (phi=30) | 30.1396 | 30.1396 | +0.00% | 0.0% | PASS | exact closed form |
| L2 textbook worked example | Nc (computed) | 25.1346 | 25.1300 | +0.02% | ±0.006 | PASS | textbook square-footing worked example |
| L2 textbook worked example | Nq (computed) | 12.7204 | 12.7200 | +0.00% | ±0.006 | PASS | textbook square-footing worked example |
| L2 textbook worked example | q_u with textbook factors [kPa] | 1078.2880 | 1078.2900 | -0.00% | ±0.01 | PASS | textbook square-footing worked example |
| L2 textbook worked example | Q_all = q_u A / 3 [kN] | 1437.7173 | 1438.0000 | -0.02% | ±0.5 | PASS | textbook square-footing worked example |
| L2 textbook worked example | q_u with closed-form N_gamma fit [kPa] | 1089.5019 | 1078.2900 | +1.04% | 2.0% | PASS | textbook square-footing worked example (N_gamma from closed-form fit, 2% tolerance) |
| L3 undrained limits | strip Nc = q_u/c_u (general_a) | 5.1416 | 5.1416 | +0.00% | 0.0% | PASS | exact plasticity solution: Nc = 2 + pi |
| L3 undrained limits | strip Nc = q_u/c_u (general_b) | 5.1416 | 5.1416 | +0.00% | 0.0% | PASS | exact plasticity solution: Nc = 2 + pi |
| L3 undrained limits | strip Nc = q_u/c_u (general_c) | 5.1416 | 5.1416 | +0.00% | 0.0% | PASS | exact plasticity solution: Nc = 2 + pi |
| L3 undrained limits | strip Nc = q_u/c_u (ec7) | 5.1416 | 5.1416 | +0.00% | 0.0% | PASS | exact plasticity solution: Nc = 2 + pi |
| L3 undrained limits | square surface Nc (undrained_chart) | 6.0000 | 6.0000 | +0.00% | 0.0% | PASS | empirical undrained chart value |
| L3 undrained limits | strip D/B >= 2.5 Nc (undrained_chart) | 7.5000 | 7.5000 | +0.00% | 0.0% | PASS | empirical undrained chart: Nc,max = 7.5 (strip) |
| L3 undrained limits | square surface (pi+2) sc, EC7 | 6.1699 | 6.1699 | +0.00% | 0.0% | PASS | EN 1997-1 Annex D.3: sc = 1.2 |
| L3 undrained limits | square surface Nc sc (general_c) | 6.1416 | 6.1416 | +0.00% | 0.0% | PASS | shape factor sc = 1 + Nq/Nc B/L -> 5.14 + 1 |
| L3 undrained limits | square surface Nc sc (general_a) | 6.1699 | 6.1699 | +0.00% | 0.0% | PASS | shape factor sc = 1 + 0.2 Kp B/L = 1.2 |
| L4 eccentricity / water | B' = B - 2 e_B | 1.8000 | 1.8000 | +0.00% | 0.0% | PASS | effective-area method |
| L4 eccentricity / water | L' = L - 2 e_L | 2.7000 | 2.7000 | +0.00% | 0.0% | PASS | effective-area method |
| L4 eccentricity / water | q with water at surface [kPa] | 10.1900 | 10.1900 | +0.00% | 0.0% | PASS | textbook water-table case I |
| L4 eccentricity / water | deep water table: q_u unchanged | 730.9674 | 730.9674 | +0.00% | 0.0% | PASS | textbook water-table case III |
| L4 eccentricity / water | EC7 square sq = 1 + sin phi | 1.5000 | 1.5000 | +0.00% | 0.0% | PASS | EN 1997-1 D.4 |
| L4 eccentricity / water | EC7 square sgamma | 0.7000 | 0.7000 | +0.00% | 0.0% | PASS | EN 1997-1 D.4 |
| L4 eccentricity / water | EC7 Ngamma = 2(Nq-1)tan phi (phi=30) | 20.0931 | 20.0900 | +0.02% | ±0.005 | PASS | EN 1997-1 D.4 |

## FEM (3D elasto-plastic finite elements)

| Case | Quantity | Computed | Reference | Error | Tol. | Result | Source |
|---|---|---:|---:|---:|---:|:---:|---|
| F1 elastic square load | sigma_z/q at z = 0.215B (centre column) | 0.9491 | 0.9507 | -0.17% | 2.0% | PASS | elastic half-space closed form, exact |
| F1 elastic square load | sigma_z/q at z = 0.515B (centre column) | 0.6828 | 0.6834 | -0.09% | 2.0% | PASS | elastic half-space closed form, exact |
| F1 elastic square load | sigma_z/q at z = 0.986B (centre column) | 0.3410 | 0.3415 | -0.16% | 2.0% | PASS | elastic half-space closed form, exact |
| F1 elastic square load | sigma_z/q at z = 1.442B (centre column) | 0.1907 | 0.1906 | +0.04% | 2.0% | PASS | elastic half-space closed form, exact |
| F1 elastic square load | RMS error of sigma_z/q, z <= 2B | 0.0009 | 0.0000 | 0.0009 | ±0.01 | PASS | elastic half-space closed form, exact |
| F1 elastic square load | centre settlement E/(qB) (layer H = 6B) | 0.9509 | 0.9388 | +1.29% | 10.0% | PASS | finite-layer settlement approximation (approximate reference) |
| F2 strip, Tresca | Nc (smooth) | 5.2036 | 5.1416 | +1.21% | 3.0% | PASS | exact plasticity solution: 2 + pi |
| F2 strip, Tresca | Nc (rough) | 5.2585 | 5.1416 | +2.27% | 3.0% | PASS | exact plasticity solution: 2 + pi |
| F3 strip, Mohr-Coulomb | Nc (phi = 20, weightless, smooth, hex8) | 15.4237 | 14.8347 | +3.97% | 5.0% | PASS | exact plasticity solution (weightless MC strip) |
| F3 strip, Mohr-Coulomb | Nc (phi = 20, weightless, smooth, hex20) | 14.9472 | 14.8347 | +0.76% | 2.0% | PASS | exact plasticity solution (weightless MC strip) |
| F4 square, Tresca (3D) | Nc, fine mesh | 6.1954 | 5.8974 | +5.05% | 8.0% | PASS | published 3D FE study (2006), rough square |
| F4 square, Tresca (3D) | Nc, Richardson-extrapolated (h -> 0, p = 1.17) | 5.7937 | 5.8974 | -1.76% | 4.0% | PASS | published 3D FE study (2006), rough square |
| F4 square, Tresca (3D) | Nc extrapolated within limit-analysis bounds | 1.0000 | 1.0000 | +0.00% | ±0 | PASS | published limit-analysis bounds (2004) 5.52 - 6.22 |
| F5 LEM vs FEM (square, clay) | LEM undrained_chart / FEM extrapolated | 6.0000 | 5.7937 | +3.56% | – | info | informational: empirical LEM shape factors vs this FEM (F4) |
| F5 LEM vs FEM (square, clay) | LEM general_c / FEM extrapolated | 6.1416 | 5.7937 | +6.01% | – | info | informational: empirical LEM shape factors vs this FEM (F4) |
| F5 LEM vs FEM (square, clay) | LEM ec7 / FEM extrapolated | 6.1699 | 5.7937 | +6.49% | – | info | informational: empirical LEM shape factors vs this FEM (F4) |
| F5 LEM vs FEM (square, clay) | LEM general_a / FEM extrapolated | 6.1699 | 5.7937 | +6.49% | – | info | informational: empirical LEM shape factors vs this FEM (F4) |
| F6 2D elastic, strip load | sigma_z/q at z = 0.246B (x = 0.016B) | 0.9610 | 0.9610 | -0.00% | 1.0% | PASS | exact plane-strain strip-load solution |
| F6 2D elastic, strip load | sigma_z/q at z = 0.500B (x = 0.016B) | 0.8183 | 0.8181 | +0.02% | 1.0% | PASS | exact plane-strain strip-load solution |
| F6 2D elastic, strip load | sigma_z/q at z = 0.973B (x = 0.016B) | 0.5623 | 0.5608 | +0.27% | 1.0% | PASS | exact plane-strain strip-load solution |
| F6 2D elastic, circular load | sigma_z/q at z = 0.246B (x = 0.016B) | 0.9139 | 0.9138 | +0.01% | 1.0% | PASS | exact axisymmetric centreline solution |
| F6 2D elastic, circular load | sigma_z/q at z = 0.500B (x = 0.016B) | 0.6458 | 0.6461 | -0.05% | 1.0% | PASS | exact axisymmetric centreline solution |
| F6 2D elastic, circular load | sigma_z/q at z = 0.973B (x = 0.016B) | 0.2963 | 0.2961 | +0.04% | 1.0% | PASS | exact axisymmetric centreline solution |
| F7 2D plane-strain strip | Nc, Tresca (smooth) | 5.1696 | 5.1416 | +0.54% | 2.0% | PASS | exact plasticity solution: 2 + pi |
| F7 2D plane-strain strip | Nc, Tresca (rough) | 5.2093 | 5.1416 | +1.32% | 2.0% | PASS | exact plasticity solution: 2 + pi |
| F7 2D plane-strain strip | Nc (phi = 20, weightless, smooth) | 15.1368 | 14.8347 | +2.04% | 3.0% | PASS | exact plasticity solution (weightless MC strip) |
| F8 2D axisymmetric circle | Nc, Tresca (smooth) | 5.7338 | 5.6900 | +0.77% | 2.0% | PASS | exact axisymmetric plasticity solution |
| F8 2D axisymmetric circle | Nc, Tresca (rough) | 6.1045 | 6.0500 | +0.90% | 2.0% | PASS | exact axisymmetric plasticity solution |

![load-settlement curves](load_settlement.png)
