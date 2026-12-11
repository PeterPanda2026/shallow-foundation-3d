"""D1/D2: plane-strain strip on meshes graded exactly like the 3D square sequence.
Separates 'resolution' error from 3D-specific (corner) error, and tests Richardson
extrapolation where the exact answer (2 + pi) is known."""
import math, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from shallow_foundation.fem import FootingFEM
from shallow_foundation.material import MohrCoulomb
from shallow_foundation.mesh import strip_mesh

LEVELS = [dict(n_in=6, n_out=8, n_z=10, h_edge_frac=0.05), dict(n_in=8, n_out=10, n_z=12, h_edge_frac=0.04),
          dict(n_in=10, n_out=12, n_z=15, h_edge_frac=0.032), dict(n_in=12, n_out=15, n_z=19, h_edge_frac=0.0256)]
SQUARE = [6.4699, 6.3149, 6.1954, 6.0980]  # 3D rough square, same gradings (error_study B)
EXACT = 2 + math.pi
mat = MohrCoulomb(1000.0, 0.3, 1.0, 0.0)


def rich(q, r=1.25):
    d1, d2 = q[-3] - q[-2], q[-2] - q[-1]
    p = math.log(d1 / d2) / math.log(r)
    return q[-1] - d2 / (r ** p - 1), p


for rough in (True, False):
    qs = []
    for lv in LEVELS:
        m = strip_mesh(1.0, extent=2.5, depth=2.0, thickness=0.05, **lv)
        t = time.perf_counter()
        r = FootingFEM(m, mat, rough=rough).rigid_footing(0.04, nsteps=14, growth=1.15)
        qs.append(r.q_ult)
        print(f"strip {'rough ' if rough else 'smooth'} h={lv['h_edge_frac']:.4f}: Nc={r.q_ult:.4f} "
              f"err={100*(r.q_ult/EXACT-1):+.2f}%  ({time.perf_counter()-t:.0f}s)", flush=True)
    for a, b in ((0, 3), (1, 4)):
        q0, p = rich(qs[a:b])
        print(f"  Richardson levels {a+1}-{b}: Nc0={q0:.4f} (err {100*(q0/EXACT-1):+.2f}%), p={p:.2f}")
    if rough:
        print("  square/strip error ratio per level:",
              [round((s / 5.90 - 1) / (q / EXACT - 1), 2) for s, q in zip(SQUARE, qs)])
        print("  square excess over its own extrapolation vs strip excess over exact:")
        for s, q in zip(SQUARE, qs):
            print(f"    square {100*(s/5.70-1):+.2f}% (vs 5.70)   strip {100*(q/EXACT-1):+.2f}%")
