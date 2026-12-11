"""D5: is the extra hex8 error for Mohr-Coulomb caused by the dilatancy constraint?
Smooth weightless strip; hex8 (B-bar and plain) vs hex20 at the same node spacing,
for associated (psi = phi = 20), non-associated (psi = 0) and Tresca."""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from shallow_foundation import analytical as an
from shallow_foundation.fem import FootingFEM
from shallow_foundation.material import MohrCoulomb
from shallow_foundation.mesh import strip_mesh

K8 = dict(extent=5.0, depth=2.5, n_in=12, n_out=24, n_z=24, h_edge_frac=0.02)
K20 = dict(extent=5.0, depth=2.5, n_in=6, n_out=12, n_z=12, h_edge_frac=0.04)  # same node spacing
cases = [("Tresca", 0.0, 0.0, 0.04, 2 + 3.141592653589793),
         ("MC phi=20 psi=20", 20.0, 20.0, 0.08, an.strip_exact_factors(20)[0]),
         ("MC phi=20 psi=0", 20.0, 0.0, 0.08, None)]
for name, phi, psi, s, exact in cases:
    mat = MohrCoulomb(1000.0, 0.3, 1.0, phi, psi)
    out = {}
    for label, kind, kw, bbar in (("hex8 B-bar", "hex8", K8, True), ("hex8 plain", "hex8", K8, False),
                                  ("hex20", "hex20", K20, None)):
        if bbar is False and phi == 0:
            continue  # plain hex8 locks for isochoric flow; not informative
        m = strip_mesh(1.0, element=kind, **kw)
        t = time.perf_counter()
        r = FootingFEM(m, mat, rough=False, bbar=bbar).rigid_footing(s, nsteps=18, growth=1.15)
        out[label] = r.q_collapse()
        err = f"{100*(out[label]/exact-1):+.2f}%" if exact else "n/a"
        print(f"{name:18s} {label:11s} dof={3*len(m.nodes):6d} q_plateau={out[label]:.4f} err={err} "
              f"conv={all(r.converged)} ({time.perf_counter()-t:.0f}s)", flush=True)
    print(f"{name:18s} hex8 B-bar / hex20 - 1 = {100*(out['hex8 B-bar']/out['hex20']-1):+.2f}%\n", flush=True)
