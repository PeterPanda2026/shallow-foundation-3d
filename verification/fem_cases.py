"""Verification of the 3D FEM solver against exact and published benchmark solutions.

F1  Flexible square load on an elastic layer: vertical stress below the centre vs. the
    exact elastic half-space solution; centre settlement vs. finite-layer approximation.
F2  Rigid strip footing on Tresca soil (3D plane-strain slice): exact Nc = 2 + pi
    (smooth and rough).
F3  Rigid strip footing on weightless Mohr-Coulomb soil, phi = 20 deg: exact
    exact Nc = 14.83 (hex8 B-bar and hex20 elements).
F4  Rigid rough square footing on Tresca soil (quarter 3D model): a published 3D FE study
    (2006) Nc = 5.90 and published limit-analysis bounds (2004) 5.52 - 6.22,
    with Richardson extrapolation over two meshes.
F5  LEM vs FEM cross-check for the same square footing.
F6  2D solver, elastic: vertical stress below the centre of a flexible strip load (plane
    strain) and a flexible circular load (axisymmetric) vs. the exact closed forms.
F7  2D solver, plane strain: rigid strip on Tresca soil (exact 2 + pi, smooth and rough)
    and on weightless Mohr-Coulomb soil, phi = 20 deg (exact 14.83).
F8  2D solver, axisymmetric: rigid circular footing on Tresca soil vs. the exact
    axisymmetric solutions Nc = 5.69 (smooth) and 6.05 (rough).

Run ``python verification/fem_cases.py [--quick]``.
"""

from __future__ import annotations

import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from shallow_foundation import analytical as an  # noqa: E402
from shallow_foundation import lem  # noqa: E402
from shallow_foundation.fem import FootingFEM  # noqa: E402
from shallow_foundation.fem2d import Footing2D, footing_mesh_2d  # noqa: E402
from shallow_foundation.material import MohrCoulomb  # noqa: E402
from shallow_foundation.mesh import footing_mesh_3d, strip_mesh  # noqa: E402
from verification.lem_cases import Check  # noqa: E402

CURVES = {}  # load-settlement curves kept for plotting


def _log(msg):
    print(msg, flush=True)


# ------------------------------------------------------------------------------ F1
def case_elastic(quick=False):
    E, nu, q, B = 10_000.0, 0.3, 100.0, 1.0
    H = 6.0
    mesh = footing_mesh_3d(B, extent=6.0, depth=H, n_in=6 if quick else 8,
                           n_out=10 if quick else 14, n_z=14 if quick else 20, h_edge_frac=0.05)
    fem = FootingFEM(mesh, MohrCoulomb(E, nu, c=1e9, phi=0.0))
    u, sig = fem.flexible_elastic(q)
    xg = fem.el.xg
    # element-averaged stresses of the element column below the footing centre
    # (individual Gauss-point stresses of trilinear hexahedra oscillate by several %)
    col = np.flatnonzero((xg[..., 0] < mesh.xc[1]).all(1) & (xg[..., 1] < mesh.yc[1]).all(1))
    pts = xg[col].mean(axis=1)
    szz = -sig[col, :, 2].mean(axis=1)
    sel = -pts[:, 2] <= 2.0 * B
    pts, szz = pts[sel], szz[sel]
    ref = an.rect_load_sigma_z(q, -B / 2, B / 2, -B / 2, B / 2, pts[:, 0], pts[:, 1], -pts[:, 2])
    out = []
    for zt in (0.25, 0.5, 1.0, 1.5):
        i = np.argmin(np.abs(-pts[:, 2] - zt * B))
        out.append(Check("F1 elastic square load", f"sigma_z/q at z = {-pts[i, 2]:.3f}B (centre column)",
                         szz[i] / q, ref[i] / q, 0.02, "elastic half-space closed form, exact"))
    rms = float(np.sqrt(np.mean(((szz - ref) / q) ** 2)))
    out.append(Check("F1 elastic square load", "RMS error of sigma_z/q, z <= 2B", rms, 0.0, 0.0,
                     "elastic half-space closed form, exact", abs_tol=0.01))
    centre = np.flatnonzero((np.abs(mesh.nodes[:, 0]) < 1e-9) & (np.abs(mesh.nodes[:, 1]) < 1e-9)
                            & (np.abs(mesh.nodes[:, 2]) < 1e-9))[0]
    s_fe = -u[3 * centre + 2]
    s_st = an.flexible_rect_center_settlement(q, B, B, H, E, nu)
    out.append(Check("F1 elastic square load", "centre settlement E/(qB) (layer H = 6B)",
                     s_fe * E / (q * B), s_st * E / (q * B), 0.10,
                     "finite-layer settlement approximation (approximate reference)"))
    return out


# ------------------------------------------------------------------------------ F2/F3
def _strip(mat, rough, quick, settlement, extent=3.0, depth=2.0, steps=16, growth=1.15, element="hex8"):
    if element == "hex20":
        kw = dict(n_in=6, n_out=10, n_z=10, h_edge_frac=0.04) if quick else \
            dict(n_in=10, n_out=18, n_z=18, h_edge_frac=0.02)
    else:
        kw = dict(n_in=12, n_out=24, n_z=24, h_edge_frac=0.02) if quick else \
            dict(n_in=20, n_out=36, n_z=36, h_edge_frac=0.01)
    mesh = strip_mesh(1.0, extent=extent, depth=depth, element=element, **kw)
    t = time.perf_counter()
    res = FootingFEM(mesh, mat, rough=rough).rigid_footing(settlement, nsteps=steps, growth=growth)
    _log(f"    strip {element} {'rough' if rough else 'smooth'} phi={mat.phi}: q/c = {res.q_ult / mat.c:.4f} "
         f"({len(mesh.elems)} el, {time.perf_counter() - t:.1f} s, all converged = {all(res.converged)})")
    return res


def case_strip_tresca(quick=False):
    out = []
    mat = MohrCoulomb(E=1000.0, nu=0.3, c=1.0, phi=0.0)
    for rough in (False, True):
        res = _strip(mat, rough, quick, 0.03)
        CURVES[f"strip_tresca_{'rough' if rough else 'smooth'}"] = (res.settlement, res.pressure)
        out.append(Check("F2 strip, Tresca", f"Nc ({'rough' if rough else 'smooth'})", res.q_ult,
                         an.STRIP_NC, 0.03, "exact plasticity solution: 2 + pi"))
    return out


def case_strip_mc(quick=False):
    """Weightless MC strip, phi = 20 deg. hex8 B-bar elements over-predict frictional
    collapse loads (about +4 %), hex20 elements reduce this to < 1 % (see error_study.py)."""
    phi = 20.0
    mat = MohrCoulomb(E=1000.0, nu=0.3, c=1.0, phi=phi)  # associated flow
    nc, _ = an.strip_exact_factors(phi)
    src = "exact plasticity solution (weightless MC strip)"
    out = []
    for element, tol in (("hex8", 0.05), ("hex20", 0.02)):
        res = _strip(mat, False, quick, 0.08, extent=5.0, depth=2.5, steps=20, element=element)
        CURVES[f"strip_mc20_smooth_{element}"] = (res.settlement, res.pressure)
        out.append(Check("F3 strip, Mohr-Coulomb", f"Nc (phi = 20, weightless, smooth, {element})",
                         res.q_ult, nc, tol, src))
    return out


# ------------------------------------------------------------------------------ F4/F5
SQUARE_MESHES = {  # edge element sizes in constant ratio 1.25
    "coarse": dict(n_in=6, n_out=8, n_z=10, h_edge_frac=0.05),
    "medium": dict(n_in=8, n_out=10, n_z=12, h_edge_frac=0.04),
    "fine": dict(n_in=10, n_out=12, n_z=15, h_edge_frac=0.032),
}


def square_footing_nc(level, rough=True):
    mat = MohrCoulomb(E=1000.0, nu=0.3, c=1.0, phi=0.0)
    mesh = footing_mesh_3d(1.0, extent=2.5, depth=2.0, **SQUARE_MESHES[level])
    t = time.perf_counter()
    res = FootingFEM(mesh, mat, rough=rough, solver="pcg").rigid_footing(0.04, nsteps=14, growth=1.15)
    _log(f"    square {level}: Nc = {res.q_ult:.4f} ({len(mesh.elems)} el, {3 * len(mesh.nodes)} dof, "
         f"{time.perf_counter() - t:.1f} s, all converged = {all(res.converged)})")
    CURVES[f"square_tresca_rough_{level}"] = (res.settlement, res.pressure)
    return res.q_ult, SQUARE_MESHES[level]["h_edge_frac"]


def richardson(values, hs):
    """Extrapolate q(h) = q0 + C h^p to h -> 0. Three values: p is estimated (clipped to
    [0.5, 2]); two values: p = 1. Returns (q0, p)."""
    if len(values) == 3:
        (q1, q2, q3), r = values, hs[0] / hs[1]
        d1, d2 = q1 - q2, q2 - q3
        p = math.log(d1 / d2) / math.log(r) if d1 * d2 > 0 else 1.0
        p = min(max(p, 0.5), 2.0)
        return q3 - d2 / (r ** p - 1.0), p
    (q1, q2), r = values, hs[0] / hs[1]
    return q2 - (q1 - q2) / (r - 1.0), 1.0


def case_square_tresca(quick=False):
    levels = ("coarse", "medium") if quick else ("coarse", "medium", "fine")
    runs = [square_footing_nc(lv) for lv in levels]
    n_ext, p = richardson([r[0] for r in runs], [r[1] for r in runs])
    n2 = runs[-1][0]
    _log(f"    Richardson: Nc(h->0) = {n_ext:.4f}, order p = {p:.2f}")
    ref = an.PUBLISHED_3D_NC["square_rough_fe_2006"]
    lo, hi = an.PUBLISHED_3D_NC["square_fela_2004_lower"], an.PUBLISHED_3D_NC["square_fela_2004_upper"]
    src = "published 3D FE study (2006), rough square"
    out = [
        Check("F4 square, Tresca (3D)", f"Nc, {levels[-1]} mesh", n2, ref, 0.08, src),
        Check("F4 square, Tresca (3D)", f"Nc, Richardson-extrapolated (h -> 0, p = {p:.2f})", n_ext, ref,
              0.04, src),
        Check("F4 square, Tresca (3D)", "Nc extrapolated within limit-analysis bounds",
              float(lo <= n_ext <= hi), 1.0, 0.0, f"published limit-analysis bounds (2004) {lo} - {hi}"),
    ]
    # LEM vs FEM for the same problem
    clay = lem.Soil(c=1.0, phi=0.0, gamma=0.0)
    sq = lem.Footing(B=1.0, shape="square")
    for m in ("undrained_chart", "general_c", "ec7", "general_a"):
        out.append(Check("F5 LEM vs FEM (square, clay)", f"LEM {m} / FEM extrapolated",
                         lem.bearing_capacity(clay, sq, m).qu, n_ext, 0.0,
                         "informational: empirical LEM shape factors vs this FEM (F4)", info=True))
    return out



# ------------------------------------------------------------------------------ F6-F8 (2D solver)
def _mesh2d(quick, axi, extent=2.5, depth=2.0):
    n = (24, 48, 48, 0.006) if quick else (30, 60, 60, 0.004)
    return footing_mesh_2d(1.0, extent, depth, *n, element="quad4", axisymmetric=axi)


def case_2d_elastic(quick=False):
    out = []
    for axi in (False, True):
        m = footing_mesh_2d(1.0, 6.0, 6.0, 12, 24, 30, 0.02, element="quad8", axisymmetric=axi)
        fe = Footing2D(m, MohrCoulomb(10_000.0, 0.3, c=1e9, phi=0.0))
        _, sig = fe.flexible_elastic(1.0)
        first = np.flatnonzero(m.nodes[m.elems][:, :, 0].min(axis=1) == 0.0)  # column at x = 0
        xg = fe.el.xg[first].reshape(-1, 2)
        s = -sig[first, :, 2].ravel()
        for zt in (0.25, 0.5, 1.0):
            i = int(np.argmin(np.abs(-xg[:, 1] - zt) + 10 * xg[:, 0]))
            z, x = -xg[i, 1], xg[i, 0]
            if axi:
                ref = 1 - (1 + (0.5 / z) ** 2) ** -1.5
                name, src = "F6 2D elastic, circular load", "exact axisymmetric centreline solution"
            else:
                a = 2 * math.atan(0.5 / z)
                ref = (a + math.sin(a)) / math.pi
                name, src = "F6 2D elastic, strip load", "exact plane-strain strip-load solution"
            out.append(Check(name, f"sigma_z/q at z = {z:.3f}B (x = {x:.3f}B)", s[i], ref, 0.01, src))
    return out


def _run2d(name, mat, axi, rough, settlement, quick, **mkw):
    m = _mesh2d(quick, axi, **mkw)
    t = time.perf_counter()
    r = Footing2D(m, mat, rough=rough).rigid_footing(settlement, nsteps=24, growth=1.12)
    _log(f"    2D {name}: q/c = {r.q_ult / mat.c:.4f} ({2 * len(m.nodes)} dof, "
         f"{time.perf_counter() - t:.1f} s, all converged = {all(r.converged)})")
    CURVES[f"2d_{name.replace(' ', '_')}"] = (r.settlement, r.pressure)
    return r


def case_2d_strip(quick=False):
    out = []
    tresca = MohrCoulomb(1000.0, 0.3, 1.0, 0.0)
    for rough in (False, True):
        tag = "rough" if rough else "smooth"
        r = _run2d(f"strip tresca {tag}", tresca, False, rough, 0.03, quick)
        out.append(Check("F7 2D plane-strain strip", f"Nc, Tresca ({tag})", r.q_ult, an.STRIP_NC, 0.02,
                         "exact plasticity solution: 2 + pi"))
    mc = MohrCoulomb(1000.0, 0.3, 1.0, 20.0)
    r = _run2d("strip mc20 smooth", mc, False, False, 0.08, quick, extent=4.0, depth=2.5)
    out.append(Check("F7 2D plane-strain strip", "Nc (phi = 20, weightless, smooth)", r.q_ult,
                     an.strip_exact_factors(20.0)[0], 0.03, "exact plasticity solution (weightless MC strip)"))
    return out


def case_2d_circle(quick=False):
    out = []
    tresca = MohrCoulomb(1000.0, 0.3, 1.0, 0.0)
    for rough, key in ((False, "circle_smooth_exact"), (True, "circle_rough_exact")):
        tag = "rough" if rough else "smooth"
        r = _run2d(f"circle tresca {tag}", tresca, True, rough, 0.03, quick)
        out.append(Check("F8 2D axisymmetric circle", f"Nc, Tresca ({tag})", r.q_ult, an.PUBLISHED_3D_NC[key],
                         0.02, "exact axisymmetric plasticity solution"))
    return out

ALL_CASES = [case_elastic, case_strip_tresca, case_strip_mc, case_square_tresca,
             case_2d_elastic, case_2d_strip, case_2d_circle]


def run_all(quick=False):
    checks = []
    for c in ALL_CASES:
        _log(f"  running {c.__name__} ...")
        checks += c(quick)
    return checks


if __name__ == "__main__":
    quick = "--quick" in sys.argv
    for ch in run_all(quick):
        print(f"{'INFO' if ch.info else ('PASS' if ch.passed else 'FAIL')}  {ch.case:30s} {ch.quantity:48s} "
              f"{ch.computed:10.4f} {ch.reference:10.4f} {100 * ch.rel_err:+8.2f}%")
