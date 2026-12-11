"""3D elasto-plastic finite-element analysis of shallow foundations.

* 8-node hexahedra, 2x2x2 Gauss integration with the B-bar (mean-dilatation) method
  to avoid volumetric locking under isochoric (Tresca) plastic flow, or
  20-node serendipity hexahedra with 2x2x2 reduced (default) or 3x3x3 full integration.
* Linear elastic - perfectly plastic Mohr-Coulomb / Tresca soil (``material.py``).
* Rigid footing loaded by prescribed vertical displacement (smooth or rough interface).
* Nonlinear equations solved by full Newton-Raphson with the consistent (algorithmic)
  tangent of the closed-form Mohr-Coulomb return mapping in principal space, a
  backtracking line search and an elastic-stiffness fallback; stresses are always updated
  from the converged state of the previous step (no path dependence on iterations).
  Linear systems: sparse LU every iteration (solver='direct') or preconditioned CG/GMRES
  with a once-factorised elastic preconditioner (solver='pcg').
* Optional self weight with K0 initial stresses and a uniform surcharge outside the footing.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .material import MohrCoulomb
from .mesh import HexMesh

_XI8 = np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1],
                 [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1]], float)
# hex20 (serendipity) natural coordinates: 8 corners, then the 12 mid-side nodes
_XI20 = np.vstack([_XI8, np.array([
    [0, -1, -1], [1, 0, -1], [0, 1, -1], [-1, 0, -1],
    [-1, -1, 0], [1, -1, 0], [1, 1, 0], [-1, 1, 0],
    [0, -1, 1], [1, 0, 1], [0, 1, 1], [-1, 0, 1]], float)])


def gauss_points(n: int):
    """Tensor-product Gauss rule with n points per direction: (points (n^3, 3), weights)."""
    x, w = np.polynomial.legendre.leggauss(n)
    P = np.array(np.meshgrid(x, x, x, indexing="ij")).reshape(3, -1).T
    W = np.prod(np.array(np.meshgrid(w, w, w, indexing="ij")).reshape(3, -1).T, axis=1)
    return P, W


def shape_hex8(gp):
    """N (ng, 8) and dN/dxi (ng, 3, 8) of the trilinear hexahedron."""
    t = 1 + gp[:, None, :] * _XI8[None, :, :]  # (ng, 8, 3)
    N = np.prod(t, axis=2) / 8.0
    dN = np.empty((len(gp), 3, 8))
    for d in range(3):
        o = [i for i in range(3) if i != d]
        dN[:, d, :] = _XI8[None, :, d] / 8.0 * t[:, :, o[0]] * t[:, :, o[1]]
    return N, dN


def shape_hex20(gp):
    """N (ng, 20) and dN/dxi (ng, 3, 20) of the 20-node serendipity hexahedron."""
    ng = len(gp)
    N = np.empty((ng, 20))
    dN = np.empty((ng, 3, 20))
    for a, xa in enumerate(_XI20):
        if np.all(xa != 0):  # corner node
            t = 1 + gp * xa  # (ng, 3)
            s = gp @ xa - 2.0
            N[:, a] = t.prod(1) * s / 8.0
            for d in range(3):
                o = [i for i in range(3) if i != d]
                dN[:, d, a] = xa[d] * t[:, o[0]] * t[:, o[1]] * (s + t[:, d]) / 8.0
        else:  # mid-side node: xa[m] = 0
            m = int(np.flatnonzero(xa == 0)[0])
            o = [i for i in range(3) if i != m]
            q = 1 - gp[:, m] ** 2
            t1, t2 = 1 + gp[:, o[0]] * xa[o[0]], 1 + gp[:, o[1]] * xa[o[1]]
            N[:, a] = q * t1 * t2 / 4.0
            dN[:, m, a] = -2 * gp[:, m] * t1 * t2 / 4.0
            dN[:, o[0], a] = q * xa[o[0]] * t2 / 4.0
            dN[:, o[1], a] = q * t1 * xa[o[1]] / 4.0
    return N, dN


class HexElement:
    """Pre-computed strain-displacement matrices for all elements and Gauss points.

    kind='hex8'  : trilinear, 2x2x2 Gauss, B-bar (mean dilatation) by default.
    kind='hex20' : quadratic serendipity, 2x2x2 reduced (default, common for collapse analyses)
                   or 3x3x3 full integration.
    """

    def __init__(self, nodes: np.ndarray, elems: np.ndarray, kind: str = "hex8",
                 bbar: bool | None = None, integration: str | None = None):
        self.kind = kind
        nen = elems.shape[1]
        if kind == "hex8":
            assert nen == 8
            gp, gw = gauss_points(2 if integration in (None, "full") else 1)
            self.N, dNdxi = shape_hex8(gp)
            bbar = True if bbar is None else bbar
        elif kind == "hex20":
            assert nen == 20
            gp, gw = gauss_points(3 if integration == "full" else 2)
            self.N, dNdxi = shape_hex20(gp)
            bbar = False if bbar is None else bbar
        else:
            raise ValueError(kind)
        self.nen, self.nde = nen, 3 * nen
        Xe = nodes[elems]  # (ne, nen, 3)
        J = np.einsum("gin,enj->egij", dNdxi, Xe)
        self.detJ = np.linalg.det(J)
        if np.any(self.detJ <= 0):
            raise ValueError("non-positive Jacobian in mesh")
        dNdx = np.linalg.solve(J, np.broadcast_to(dNdxi, J.shape[:2] + dNdxi.shape[1:]))
        self.wdet = self.detJ * gw[None, :]
        self.vol = self.wdet.sum(axis=1)
        ne, ng = self.detJ.shape
        B = np.zeros((ne, ng, 6, self.nde))
        cols = 3 * np.arange(nen)
        B[:, :, 0, cols] = dNdx[:, :, 0]
        B[:, :, 1, cols + 1] = dNdx[:, :, 1]
        B[:, :, 2, cols + 2] = dNdx[:, :, 2]
        B[:, :, 3, cols] = dNdx[:, :, 1]
        B[:, :, 3, cols + 1] = dNdx[:, :, 0]
        B[:, :, 4, cols + 1] = dNdx[:, :, 2]
        B[:, :, 4, cols + 2] = dNdx[:, :, 1]
        B[:, :, 5, cols] = dNdx[:, :, 2]
        B[:, :, 5, cols + 2] = dNdx[:, :, 0]
        if bbar:
            mean = np.einsum("egjn,eg->ejn", dNdx, self.wdet) / self.vol[:, None, None]
            corr = (mean[:, None] - dNdx) / 3.0  # (ne, ng, 3, nen)
            for i in range(3):
                for j in range(3):
                    B[:, :, i, cols + j] += corr[:, :, j]
        self.B = B
        self.xg = np.einsum("gn,enj->egj", self.N, Xe)  # Gauss point coordinates
        self.edof = (3 * elems[:, :, None] + np.arange(3)).reshape(len(elems), self.nde)

    def element_matrices(self, Dg: np.ndarray, elems=None) -> np.ndarray:
        """Element stiffness matrices sum_g B^T D_g B w_g. Dg is (6,6) or (ne_sel, ng, 6, 6)."""
        B = self.B if elems is None else self.B[elems]
        w = self.wdet if elems is None else self.wdet[elems]
        DB = np.matmul(Dg, B)
        return np.matmul(np.swapaxes(B, -1, -2) * w[..., None, None], DB).sum(axis=1)

    def stiffness(self, D: np.ndarray, ndof: int) -> sp.csr_matrix:
        Ke = self.element_matrices(D)
        r = np.repeat(self.edof, self.nde, axis=1).ravel()
        c = np.tile(self.edof, (1, self.nde)).ravel()
        return sp.csr_matrix((Ke.ravel(), (r, c)), shape=(ndof, ndof))

    def strain(self, u: np.ndarray) -> np.ndarray:
        return np.matmul(self.B, u[self.edof][:, None, :, None])[..., 0]

    def internal_force(self, sig: np.ndarray, ndof: int) -> np.ndarray:
        fe = np.matmul(np.swapaxes(self.B, -1, -2), (sig * self.wdet[..., None])[..., None]).sum(axis=1)[..., 0]
        return np.bincount(self.edof.ravel(), fe.ravel(), minlength=ndof)

    def body_force(self, bz: float, ndof: int) -> np.ndarray:
        fe = np.einsum("gn,eg->en", self.N, self.wdet) * bz
        f = np.zeros(ndof)
        np.add.at(f, self.edof[:, 2::3].ravel(), fe.ravel())
        return f


Hex8BBar = HexElement  # backwards-compatible name


@dataclass
class FootingResult:
    settlement: np.ndarray  # footing settlement (positive downwards)
    pressure: np.ndarray  # average footing pressure (gross) on the full footing
    iterations: list = field(default_factory=list)
    converged: list = field(default_factory=list)
    u: np.ndarray | None = None
    stress: np.ndarray | None = None
    plastic: np.ndarray | None = None
    runtime: float = 0.0

    @property
    def q_ult(self) -> float:
        """Maximum pressure reached during the analysis."""
        return float(np.max(self.pressure))

    def q_collapse(self, frac: float = 0.01) -> float:
        """Pressure at the onset of the plateau: the first increment whose stiffness
        dp/ds drops below ``frac`` x the initial (elastic) stiffness. Unlike ``q_ult`` it
        excludes any slow post-collapse rise (e.g. dilatancy against the model boundaries).
        Returns ``q_ult`` if no plateau is reached."""
        k = np.diff(self.pressure) / np.diff(self.settlement)
        flat = np.flatnonzero(k < frac * k[0])
        return float(self.pressure[flat[0]]) if len(flat) else self.q_ult


class FootingFEM:
    """Rigid (displacement-controlled) or flexible (pressure-loaded) footing on soil."""

    def __init__(self, mesh: HexMesh, material: MohrCoulomb, rough: bool = True,
                 gamma: float = 0.0, K0: float = 1.0, surcharge: float = 0.0,
                 bbar: bool | None = None, integration: str | None = None,
                 solver: str = "direct"):
        self.mesh, self.mat, self.rough = mesh, material, rough
        self.gamma, self.K0, self.surcharge = gamma, K0, surcharge
        nodes = mesh.nodes
        self.nn = len(nodes)
        self.ndof = 3 * self.nn
        self.dpn, self.vdir, self.hdirs = 3, 2, (0, 1)  # dofs per node, vertical / horizontal dirs
        self.el = HexElement(nodes, mesh.elems, kind=mesh.kind, bbar=bbar, integration=integration)
        if solver not in ("direct", "pcg"):
            raise ValueError("solver must be 'direct' or 'pcg'")
        self.solver = solver
        self.K = self.el.stiffness(material.D, self.ndof)

        tol = 1e-9 * max(np.ptp(nodes[:, 0]), np.ptp(nodes[:, 2]))
        x, y, z = nodes.T
        b, l = mesh.footing_half
        fixed = np.zeros(self.ndof, bool)
        fixed[0::3] |= (np.abs(x) < tol) | (np.abs(x - x.max()) < tol)
        fixed[1::3] |= (np.abs(y) < tol) | (np.abs(y - y.max()) < tol)
        if mesh.plane_strain:
            fixed[1::3] = True
        bottom = np.abs(z - z.min()) < tol
        fixed[0::3] |= bottom
        fixed[1::3] |= bottom
        fixed[2::3] |= bottom
        top = np.abs(z - z.max()) < tol
        infoot = top & (x <= b + tol)
        if not mesh.plane_strain:
            infoot &= y <= l + tol
        self.footing_nodes = np.flatnonzero(infoot)
        self.base_fixed = fixed.copy()
        self.top_tol = tol

        # external loads: gravity + surcharge on surface faces outside the footing
        self.f_ext = np.zeros(self.ndof)
        if gamma:
            self.f_ext += self.el.body_force(-gamma, self.ndof)
        if surcharge:
            self.f_ext += self._surface_load(surcharge, inside=False)
        # initial geostatic stresses (zz = -(q + gamma*depth), xx = yy = K0*zz)
        depth = -self.el.xg[..., 2]
        szz = -(surcharge + gamma * depth)
        sig0 = np.zeros(self.el.xg.shape[:2] + (6,))
        sig0[..., 2] = szz
        sig0[..., 0] = sig0[..., 1] = K0 * szz
        self.sig0 = sig0

    # ------------------------------------------------------------------ helpers
    def _surface_load(self, p: float, inside: bool) -> np.ndarray:
        """Nodal forces of a uniform downward pressure p on top faces inside/outside the footing."""
        _, fn, mid, cen, area = self.mesh.top_faces()
        b, l = self.mesh.footing_half
        inf = cen[:, 0] < b
        if not self.mesh.plane_strain:
            inf &= cen[:, 1] < l
        sel = inf if inside else ~inf
        f = np.zeros(self.ndof)
        if mid is None:  # bilinear face: A/4 per corner
            np.add.at(f, (3 * fn[sel] + 2).ravel(), np.repeat(-p * area[sel] / 4.0, 4))
        else:  # 8-node serendipity face: corners -A/12, mid-sides +A/3
            np.add.at(f, (3 * fn[sel] + 2).ravel(), np.repeat(p * area[sel] / 12.0, 4))
            np.add.at(f, (3 * mid[sel] + 2).ravel(), np.repeat(-p * area[sel] / 3.0, 4))
        return f

    def _factor(self, fixed):
        free = np.flatnonzero(~fixed)
        Kff = self.K[free][:, free].tocsc()
        return free, spla.splu(Kff, permc_spec="COLAMD")

    def _reduced_pattern(self, free):
        """Pre-compute the CSC sparsity pattern of the free-free stiffness block so that
        tangent matrices can be assembled with a single ``np.bincount``."""
        loc = -np.ones(self.ndof, int)
        loc[free] = np.arange(len(free))
        nde = self.el.nde
        ed = loc[self.el.edof]  # (ne, nde), -1 for constrained dofs
        r = np.repeat(ed, nde, axis=1).ravel()
        c = np.tile(ed, (1, nde)).ravel()
        keep = (r >= 0) & (c >= 0)
        n = len(free)
        key = c[keep].astype(np.int64) * n + r[keep]  # column-major -> CSC order
        ukey, inv = np.unique(key, return_inverse=True)
        cols, rows = np.divmod(ukey, n)
        indptr = np.searchsorted(cols, np.arange(n + 1))
        return dict(keep=keep, inv=inv, rows=rows.astype(np.int32), indptr=indptr, n=n,
                    nnz=len(ukey))

    def _tangent_solve(self, pat, Dt_plastic, plastic, rhs):
        """Solve K_t du = rhs with the direct solver or, for solver='pcg', with
        conjugate gradients (GMRES for non-associated flow) preconditioned by the
        factorised elastic stiffness, which is computed only once per analysis."""
        if self.solver == "direct":
            return self._tangent_lu(pat, Dt_plastic, plastic).solve(rhs)
        Kt = self._tangent_matrix(pat, Dt_plastic, plastic)
        if getattr(self, "_pc_pat", None) is not pat:
            lu_el = self._tangent_lu(pat, None, None)
            self._pc = spla.LinearOperator(Kt.shape, matvec=lu_el.solve)
            self._pc_pat = pat
        it_count = [0]

        def cb(_):
            it_count[0] += 1

        if abs(self.mat.phi - self.mat.psi) < 1e-12:
            du, info = spla.cg(Kt, rhs, rtol=self.pcg_rtol, maxiter=self.pcg_maxiter, M=self._pc, callback=cb)
        else:
            du, info = spla.gmres(Kt, rhs, rtol=self.pcg_rtol, restart=60, maxiter=self.pcg_maxiter // 60 + 1,
                                  M=self._pc, callback=cb, callback_type="pr_norm")
        self.krylov_iterations.append(it_count[0])
        if info != 0:  # Krylov solver stalled: fall back to a direct solve
            self.krylov_fallbacks += 1
            return spla.splu(Kt, permc_spec="COLAMD").solve(rhs)
        return du

    pcg_rtol = 1e-6
    pcg_maxiter = 600

    def _tangent_lu(self, pat, Dt_plastic, plastic):
        if Dt_plastic is None:  # elastic factorisation: cached per boundary-condition set
            if getattr(self, "_lu_el_pat", None) is not pat:
                self._lu_el = spla.splu(self._tangent_matrix(pat, None, None), permc_spec="COLAMD")
                self._lu_el_pat = pat
            return self._lu_el
        return spla.splu(self._tangent_matrix(pat, Dt_plastic, plastic), permc_spec="COLAMD")

    def _tangent_matrix(self, pat, Dt_plastic, plastic):
        """Assemble the free-free consistent tangent stiffness (CSC)."""
        el = self.el
        if not hasattr(self, "_Ke_el"):
            self._Ke_el = el.element_matrices(self.mat.D)
        Ke = self._Ke_el
        if Dt_plastic is not None and len(Dt_plastic):
            Ke = Ke.copy()
            ep = np.flatnonzero(plastic.any(axis=1))  # elements with plastic points
            Dg = np.broadcast_to(self.mat.D, (len(ep), plastic.shape[1], 6, 6)).copy()
            full = np.zeros(plastic.shape + (6, 6))
            full[plastic] = Dt_plastic
            mask = plastic[ep]
            Dg[mask] = full[ep][mask]
            Ke[ep] = el.element_matrices(Dg, ep)
        data = np.bincount(pat["inv"], Ke.ravel()[pat["keep"]], minlength=pat["nnz"])
        n = pat["n"]
        return sp.csc_matrix((data, pat["rows"], pat["indptr"]), shape=(n, n))

    # ------------------------------------------------------------------ analyses
    def flexible_elastic(self, p: float):
        """Linear elastic response to a uniform flexible pressure p on the footing area."""
        free, lu = self._factor(self.base_fixed)
        f = self._surface_load(p, inside=True)
        u = np.zeros(self.ndof)
        u[free] = lu.solve(f[free])
        sig = np.einsum("ij,egj->egi", self.mat.D, self.el.strain(u))
        return u, sig

    def rigid_footing(self, settlement: float, nsteps: int = 30, tol: float = 1e-6,
                      maxit: int = 40, growth: float = 1.0, verbose: int = 0) -> FootingResult:
        """Push the rigid footing down to ``settlement`` in ``nsteps`` displacement steps.

        Full Newton-Raphson with the consistent (algorithmic) Mohr-Coulomb tangent and a
        backtracking line search. ``growth`` > 1 makes the steps geometrically larger
        (small steps first). Convergence: ||R_free|| <= tol * |footing reaction|.
        Returns the load-settlement curve (gross average pressure on the full footing).
        """
        t0 = time.perf_counter()
        self.krylov_iterations, self.krylov_fallbacks = [], 0
        fixed = self.base_fixed.copy()
        fn = self.footing_nodes
        zdofs = self.dpn * fn + self.vdir
        fixed[zdofs] = True
        if self.rough:
            for h in self.hdirs:
                fixed[self.dpn * fn + h] = True
        free = np.flatnonzero(~fixed)
        pat = self._reduced_pattern(free)
        A = self.mesh.footing_area_model

        w = growth ** np.arange(nsteps)
        incs = settlement * np.cumsum(w) / w.sum()

        u = np.zeros(self.ndof)
        sig_n = self.sig0.copy()
        ne, ng = sig_n.shape[:2]
        D = self.mat.D
        s_hist, p_hist, its, conv = [0.0], [], [], []
        f_int = self.el.internal_force(sig_n, self.ndof)
        p_hist.append(-np.sum(f_int[zdofs] - self.f_ext[zdofs]) / A)
        plastic = np.zeros((ne, ng), bool)

        def residual(uu, u_n, sig_n):
            deps = self.el.strain(uu - u_n)
            trial = sig_n + deps @ D.T
            sig, pl, Dt = self.mat.return_map(trial.reshape(-1, 6), tangent=True)
            f_int = self.el.internal_force(sig.reshape(ne, ng, 6), self.ndof)
            return self.f_ext - f_int, sig.reshape(ne, ng, 6), pl.reshape(ne, ng), Dt, f_int

        lu_el = None
        du_prev, d_prev = None, 0.0
        for step, d in enumerate(incs):
            u_n = u.copy()
            u[zdofs] = -d
            # predictor for the free dofs: elastic solution for the first step, then
            # extrapolation of the previous step's increment (moving only the footing
            # nodes would create a spurious plastic layer below the footing)
            if du_prev is None:
                if lu_el is None:
                    lu_el = self._tangent_lu(pat, None, None)
                dup = np.zeros(self.ndof)
                dup[zdofs] = -d
                u[free] += lu_el.solve(-(self.K @ dup)[free])
            else:
                u[free] += du_prev[free] * (d - incs[step - 1]) / d_prev
            ok = False
            r, sig, pl, Dt, f_int = residual(u, u_n, sig_n)
            for it in range(1, maxit + 1):
                reac = np.abs(np.sum(f_int[zdofs] - self.f_ext[zdofs])) + 1e-30
                rn = np.linalg.norm(r[free])
                if verbose > 1:
                    print(f"    it {it}: |r| = {rn:.3e}  tol*reac = {tol * reac:.3e}")
                if rn <= tol * reac:
                    ok = True
                    break
                du = self._tangent_solve(pat, Dt, pl, r[free])
                alpha = 1.0
                for _ in range(8):  # backtracking line search on ||R||
                    ut = u.copy()
                    ut[free] += alpha * du
                    res = residual(ut, u_n, sig_n)
                    if np.linalg.norm(res[0][free]) < rn:
                        break
                    alpha *= 0.5
                else:  # fall back to an elastic (initial-stiffness) correction
                    if lu_el is None:
                        lu_el = self._tangent_lu(pat, None, None)
                    ut = u.copy()
                    ut[free] += lu_el.solve(r[free])
                    res = residual(ut, u_n, sig_n)
                u = ut
                r, sig, pl, Dt, f_int = res
            du_prev, d_prev = u - u_n, d - (incs[step - 1] if step else 0.0)
            sig_n = sig
            plastic = pl
            p = -np.sum(f_int[zdofs] - self.f_ext[zdofs]) / A
            s_hist.append(d)
            p_hist.append(p)
            its.append(it)
            conv.append(ok)
            if verbose:
                print(f"  step {step + 1:3d}  s = {d:.5g}  p = {p:.5g}  iters = {it}"
                      f"{'' if ok else ' (NOT converged)'}  plastic GPs = {plastic.sum()}")
        return FootingResult(np.array(s_hist), np.array(p_hist), its, conv, u, sig_n, plastic,
                             time.perf_counter() - t0)
