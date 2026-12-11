"""Example: 2 m x 2 m footing on clay (undrained) and on c'-phi' soil (drained), LEM + FEM.

    python examples/example_square_footing.py
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from shallow_foundation import lem  # noqa: E402
from shallow_foundation.fem import FootingFEM  # noqa: E402
from shallow_foundation.material import MohrCoulomb  # noqa: E402
from shallow_foundation.mesh import footing_mesh_3d  # noqa: E402

B = 2.0

# ---------------------------------------------------------------- 1. LEM, drained
soil = lem.Soil(c=10.0, phi=28.0, gamma=18.0, gamma_sat=19.5)
footing = lem.Footing(B=B, L=3.0, Df=1.2, shape="rectangle")
loads = lem.Loads(V=2500.0, HB=200.0, MB=150.0)  # kN, kN, kNm
print("LEM, drained c'-phi' soil, 2 x 3 m footing, Df = 1.2 m, inclined eccentric load")
for name, r in lem.compare_methods(soil, footing, loads, water_depth=2.0).items():
    print(f"  {name:9s} q_u = {r.qu:8.1f} kPa   Q_u = {r.Qu:8.0f} kN   (B' = {r.B_eff:.2f}, "
          f"L' = {r.L_eff:.2f}, FS = {r.Qu / loads.V:.2f})")

# ---------------------------------------------------------------- 2. LEM vs FEM, undrained clay
cu = 40.0
clay = lem.Soil(c=cu, phi=0.0, gamma=18.0)
sq = lem.Footing(B=B, shape="square")
print("\nUndrained clay, surface square footing, c_u = 40 kPa")
for m in ("undrained_chart", "general_c", "ec7"):
    print(f"  LEM {m:9s} q_u = {lem.bearing_capacity(clay, sq, m).qu:7.1f} kPa")

mesh = footing_mesh_3d(B, extent=2.5, depth=2.0, n_in=6, n_out=8, n_z=10, h_edge_frac=0.05)
fem = FootingFEM(mesh, MohrCoulomb(E=300 * cu, nu=0.3, c=cu, phi=0.0), rough=True)
# softer soil (E = 300 c_u) -> collapse needs a larger settlement than in the benchmarks
res = fem.rigid_footing(settlement=0.15 * B, nsteps=16, growth=1.15, verbose=1)
print(f"  FEM (coarse mesh, rough)  q_u = {res.q_ult:7.1f} kPa  (Nc = {res.q_ult / cu:.2f})")
print("  Note: this coarse mesh over-predicts the mesh-converged 3D value (Nc ~ 5.8-5.9) by ~10 %;"
      " see README / verification F4.")
