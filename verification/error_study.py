"""Error-reduction study for the two hardest FEM benchmarks.

Part A  Strip footing, weightless Mohr-Coulomb phi = 20 deg (exact Nc = 14.835):
        effect of (i) mesh grading that resolves the wide log-spiral mechanism,
        (ii) domain size (dilatant confinement), (iii) collapse-load definition
        (max vs onset of plateau) and (iv) element type (hex8 B-bar vs hex20).
Part B  Rough square footing, Tresca (published 3D FE, 2006: Nc = 5.90):
        hex20 vs hex8, and direct vs PCG linear solver.

    python verification/error_study.py [A] [B]
Results are appended to results/error_study.md.
"""

from __future__ import annotations

import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from shallow_foundation import analytical as an  # noqa: E402
from shallow_foundation.fem import FootingFEM  # noqa: E402
from shallow_foundation.material import MohrCoulomb  # noqa: E402
from shallow_foundation.mesh import footing_mesh_3d, strip_mesh  # noqa: E402

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(HERE, "results", "error_study.md")

NC20 = an.strip_exact_factors(20.0)[0]
NC_SQ = an.PUBLISHED_3D_NC["square_rough_fe_2006"]

# ----------------------------------------------------------------------------- part A
STRIP_VARIANTS = {
    # name: (mesh kwargs, element)
    "A0 hex8 baseline (verification mesh)":
        (dict(extent=5.0, depth=2.5, n_in=20, n_out=36, n_z=36, h_edge_frac=0.01), "hex8"),
    "A1 hex8 + fine zone 3B x 1.5B":
        (dict(extent=5.0, depth=2.5, n_in=20, n_out=8, n_z=10, h_edge_frac=0.01,
              fine_extent=3.0, n_fine=28, fine_depth=1.5, n_fine_z=26), "hex8"),
    "A2 hex8 + fine zone, larger domain 8B x 4B":
        (dict(extent=8.0, depth=4.0, n_in=20, n_out=10, n_z=12, h_edge_frac=0.01,
              fine_extent=3.0, n_fine=28, fine_depth=1.5, n_fine_z=26), "hex8"),
    "A3 hex20 baseline grading":
        (dict(extent=5.0, depth=2.5, n_in=10, n_out=18, n_z=18, h_edge_frac=0.02), "hex20"),
    "A4 hex20 + fine zone 3B x 1.5B":
        (dict(extent=5.0, depth=2.5, n_in=10, n_out=4, n_z=5, h_edge_frac=0.02,
              fine_extent=3.0, n_fine=14, fine_depth=1.5, n_fine_z=13), "hex20"),
}


def part_a():
    rows = []
    mat = MohrCoulomb(E=1000.0, nu=0.3, c=1.0, phi=20.0)
    for name, (kw, el) in STRIP_VARIANTS.items():
        mesh = strip_mesh(1.0, element=el, **kw)
        fem = FootingFEM(mesh, mat, rough=False)
        t = time.perf_counter()
        res = fem.rigid_footing(0.08, nsteps=20, growth=1.15)
        dt = time.perf_counter() - t
        qmax, qcol = res.q_ult, res.q_collapse(0.01)
        rows.append((name, len(mesh.elems), fem.ndof, qmax, 100 * (qmax / NC20 - 1), qcol,
                     100 * (qcol / NC20 - 1), dt, all(res.converged)))
        print(f"{name:45s} el={len(mesh.elems):5d} dof={fem.ndof:6d}  q_max={qmax:.3f} "
              f"({rows[-1][4]:+.2f}%)  q_plateau={qcol:.3f} ({rows[-1][6]:+.2f}%)  {dt:.0f}s", flush=True)
    lines = [f"## A. Strip, Mohr-Coulomb phi = 20 deg, weightless, smooth (exact Nc = {NC20:.3f})", "",
             "| Variant | elements | DOF | q_max/c | error | q_plateau/c | error | time [s] | converged |",
             "|---|---:|---:|---:|---:|---:|---:|---:|:---:|"]
    lines += [f"| {r[0]} | {r[1]} | {r[2]} | {r[3]:.3f} | {r[4]:+.2f}% | {r[5]:.3f} | {r[6]:+.2f}% | "
              f"{r[7]:.0f} | {r[8]} |" for r in rows]
    return lines


# ----------------------------------------------------------------------------- part B
SQUARE_VARIANTS = {
    "B1 hex8 coarse, direct": (dict(n_in=6, n_out=8, n_z=10, h_edge_frac=0.05), "hex8", "direct"),
    "B2 hex8 coarse, PCG": (dict(n_in=6, n_out=8, n_z=10, h_edge_frac=0.05), "hex8", "pcg"),
    "B2m hex8 medium, PCG": (dict(n_in=8, n_out=10, n_z=12, h_edge_frac=0.04), "hex8", "pcg"),
    "B2f hex8 fine, PCG": (dict(n_in=10, n_out=12, n_z=15, h_edge_frac=0.032), "hex8", "pcg"),
    "B2x hex8 extra-fine, PCG": (dict(n_in=12, n_out=15, n_z=19, h_edge_frac=0.0256), "hex8", "pcg"),
    "B3 hex20 coarse": (dict(n_in=3, n_out=4, n_z=5, h_edge_frac=0.10), "hex20", "direct"),
    "B4 hex20 medium": (dict(n_in=4, n_out=5, n_z=6, h_edge_frac=0.08), "hex20", "direct"),
    "B5 hex20 fine": (dict(n_in=5, n_out=6, n_z=8, h_edge_frac=0.064), "hex20", "direct"),
}


def part_b(names=None):
    rows = []
    mat = MohrCoulomb(E=1000.0, nu=0.3, c=1.0, phi=0.0)
    for name, (kw, el, solver) in SQUARE_VARIANTS.items():
        if names and not any(name.startswith(n) for n in names):
            continue
        mesh = footing_mesh_3d(1.0, extent=2.5, depth=2.0, element=el, **kw)
        fem = FootingFEM(mesh, mat, rough=True, solver=solver)
        t = time.perf_counter()
        res = fem.rigid_footing(0.04, nsteps=14, growth=1.15)
        dt = time.perf_counter() - t
        q = res.q_ult
        rows.append((name, len(mesh.elems), fem.ndof, q, 100 * (q / NC_SQ - 1), dt, all(res.converged),
                     sum(fem.krylov_iterations) if solver == "pcg" else 0))
        print(f"{name:25s} el={len(mesh.elems):5d} dof={fem.ndof:6d} Nc={q:.4f} ({rows[-1][4]:+.2f}%) "
              f"{dt:.0f}s", flush=True)
    lines = [f"## B. Rough square, Tresca (published 3D FE, 2006: Nc = {NC_SQ:.3f})", "",
             "| Variant | elements | DOF | Nc | vs 5.90 | time [s] | converged | Krylov its |",
             "|---|---:|---:|---:|---:|---:|:---:|---:|"]
    lines += [f"| {r[0]} | {r[1]} | {r[2]} | {r[3]:.4f} | {r[4]:+.2f}% | {r[5]:.0f} | {r[6]} | {r[7]} |"
              for r in rows]
    return lines, rows


if __name__ == "__main__":
    args = sys.argv[1:] or ["A", "B"]
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    out = []
    if "A" in args:
        out += part_a() + [""]
    if "B" in args:
        out += part_b([a for a in args if a.startswith("B") and len(a) > 1] or None)[0] + [""]
    with open(OUT, "a", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")
