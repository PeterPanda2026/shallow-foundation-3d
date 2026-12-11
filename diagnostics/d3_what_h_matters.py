"""D3: which element size controls the error?  D4: clean convergence on uniform meshes.
Smooth strip, Tresca (exact 2 + pi)."""
import math, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from shallow_foundation.fem import FootingFEM
from shallow_foundation.material import MohrCoulomb
from shallow_foundation.mesh import HexMesh, strip_mesh, structured_hex, structured_hex20

EXACT = 2 + math.pi
mat = MohrCoulomb(1000.0, 0.3, 1.0, 0.0)


def zone_h(m):
    """mean element size inside the classical strip mechanism zone of a smooth strip
    (0 <= x <= b + 1B, depth <= 0.7B)"""
    xc, zc = m.xc, -m.zc[::-1]
    hx = np.diff(xc)[(xc[:-1] < 1.5)]
    hz = np.diff(zc)[(zc[:-1] < 0.7)]
    return 0.5 * (hx.mean() + hz.mean())


def run(m, label):
    t = time.perf_counter()
    r = FootingFEM(m, mat, rough=False).rigid_footing(0.04, nsteps=14, growth=1.15)
    e = 100 * (r.q_ult / EXACT - 1)
    print(f"{label:48s} elems={len(m.elems):6d} dof={3*len(m.nodes):6d} h_zone={zone_h(m):.4f}B "
          f"Nc={r.q_ult:.4f} err={e:+.2f}% ({time.perf_counter()-t:.0f}s)", flush=True)
    return e


print("D3a: refine only at the edge (outer counts fixed)")
for h in (0.05, 0.025, 0.0125, 0.00625):
    run(strip_mesh(1.0, extent=2.5, depth=2.0, n_in=8, n_out=10, n_z=12, h_edge_frac=h), f"  h_edge={h}")
print("D3b: refine element counts (h_edge fixed = 0.04)")
for f in (1, 2, 3, 4):
    run(strip_mesh(1.0, extent=2.5, depth=2.0, n_in=8 * f, n_out=10 * f, n_z=12 * f, h_edge_frac=0.04 / f ** 0),
        f"  counts x{f}")

print("D4: uniform meshes over 0 <= x <= 3B, depth 2B")


def uniform(h, kind):
    xc = np.linspace(0, 3.0, int(round(3.0 / h)) + 1)
    zc = np.linspace(-2.0, 0, int(round(2.0 / h)) + 1)
    yc = np.array([0.0, 0.05])
    nodes, elems = (structured_hex if kind == "hex8" else structured_hex20)(xc, yc, zc)
    return HexMesh(nodes, elems, xc, yc, zc, (0.5, 0.05), plane_strain=True, kind=kind)


res = {}
for kind, hs in (("hex8", (0.1, 0.05, 0.025)), ("hex20", (0.2, 0.1, 0.05))):
    res[kind] = [run(uniform(h, kind), f"  {kind} uniform h=B/{round(1/h)} (node spacing B/{round((2 if kind=='hex20' else 1)/h)})")
                 for h in hs]
    e = res[kind]
    print(f"  {kind}: observed order p = {math.log(e[0]/e[1])/math.log(2):.2f}, {math.log(e[1]/e[2])/math.log(2):.2f}")
