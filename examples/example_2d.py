"""2D examples: rigid strip footing (plane strain) and rigid circular footing
(axisymmetric) on undrained clay, compared with the LEM.

    python examples/example_2d.py
"""

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from shallow_foundation import lem  # noqa: E402
from shallow_foundation.fem2d import Footing2D, footing_mesh_2d  # noqa: E402
from shallow_foundation.material import MohrCoulomb  # noqa: E402

B, cu = 2.0, 40.0  # footing width / diameter [m], undrained strength [kPa]
clay = MohrCoulomb(E=300 * cu, nu=0.49, c=cu, phi=0.0)

for name, axi in (("strip (plane strain)", False), ("circle (axisymmetric)", True)):
    mesh = footing_mesh_2d(B, extent=2.5, depth=2.0, n_in=20, n_out=40, n_z=40, h_edge_frac=0.008,
                           axisymmetric=axi)
    res = Footing2D(mesh, clay, rough=True).rigid_footing(settlement=0.15 * B, nsteps=24, growth=1.12)
    shape = "circle" if axi else "strip"
    q_lem = lem.bearing_capacity(lem.Soil(c=cu, phi=0.0, gamma=18.0), lem.Footing(B=B, Df=0.0, shape=shape),
                                 "ec7").qu
    print(f"{name:22s} FEM Nc = {res.q_ult / cu:.3f}   LEM (ec7) Nc = {q_lem / cu:.3f}   "
          f"({2 * len(mesh.nodes)} dof, {res.runtime:.0f} s)")
