"""D7: are domain truncation or load-step size contributing?  3D rough square, Tresca,
coarse hex8 mesh (baseline Nc = 6.4699 with extent 2.5B, depth 2B, 14 steps)."""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from shallow_foundation.fem import FootingFEM
from shallow_foundation.material import MohrCoulomb
from shallow_foundation.mesh import footing_mesh_3d

mat = MohrCoulomb(1000.0, 0.3, 1.0, 0.0)
runs = {
    "baseline (2.5B x 2B, 14 steps)": (dict(extent=2.5, depth=2.0, n_out=8, n_z=10), 14, 1e-6),
    "larger domain 4B x 3.5B (same near-field sizes)": (dict(extent=4.0, depth=3.5, n_out=10, n_z=13), 14, 1e-6),
    "28 load steps": (dict(extent=2.5, depth=2.0, n_out=8, n_z=10), 28, 1e-6),
    "tighter tolerance 1e-9": (dict(extent=2.5, depth=2.0, n_out=8, n_z=10), 14, 1e-9),
}
for name, (kw, steps, tol) in runs.items():
    m = footing_mesh_3d(1.0, n_in=6, h_edge_frac=0.05, **kw)
    t = time.perf_counter()
    r = FootingFEM(m, mat, rough=True, solver="pcg").rigid_footing(0.04, nsteps=steps, growth=1.15 ** (14 / steps), tol=tol)
    print(f"{name:48s} dof={3*len(m.nodes):6d} Nc={r.q_ult:.4f} plateau={r.q_collapse():.4f} "
          f"conv={all(r.converged)} ({time.perf_counter()-t:.0f}s)", flush=True)
