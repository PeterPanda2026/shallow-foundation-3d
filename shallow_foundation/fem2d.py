"""2D (plane-strain and axisymmetric) elasto-plastic finite-element analysis of
shallow foundations.

The 2D solver shares the material model, the Newton-Raphson load stepping, the
consistent tangent and the linear solvers with the 3D solver (``fem.FootingFEM``); only
the element, the mesh and the loads are two-dimensional.

* Coordinates (x, z): x horizontal (radius r for axisymmetry), z vertical upwards, ground
  surface at z = 0. Half model x >= 0 (symmetry plane / axis at x = 0).
* Strains and stresses keep the full 6-component Voigt form of the 3D code
  (xx, yy, zz, xy, yz, xz), with y the out-of-plane (plane strain: eps_yy = 0) or hoop
  (axisymmetric: eps_yy = u / r) direction, so the 3D Mohr-Coulomb return mapping is used
  unchanged.
* Elements: 4-node quadrilaterals with 2x2 Gauss points and the B-bar (mean dilatation)
  method (default), or 8-node serendipity quadrilaterals with 2x2 reduced (default) or 3x3
  full integration.
* Results are per unit length (plane strain) or per radian (axisymmetric); footing
  pressures are average pressures on the full footing.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .fem import FootingFEM
from .material import MohrCoulomb
from .mesh import depth_axis, edge_refined_axis

_XI4 = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]], float)
_XI8Q = np.vstack([_XI4, np.array([[0, -1], [1, 0], [0, 1], [-1, 0]], float)])


def gauss_points_2d(n: int):
    """Tensor-product Gauss rule with n points per direction: (points (n^2, 2), weights)."""
    x, w = np.polynomial.legendre.leggauss(n)
    P = np.array(np.meshgrid(x, x, indexing="ij")).reshape(2, -1).T
    W = np.prod(np.array(np.meshgrid(w, w, indexing="ij")).reshape(2, -1).T, axis=1)
    return P, W


def shape_quad4(gp):
    """N (ng, 4) and dN/dxi (ng, 2, 4) of the bilinear quadrilateral."""
    t = 1 + gp[:, None, :] * _XI4[None, :, :]  # (ng, 4, 2)
    N = t[:, :, 0] * t[:, :, 1] / 4.0
    dN = np.empty((len(gp), 2, 4))
    dN[:, 0, :] = _XI4[None, :, 0] * t[:, :, 1] / 4.0
    dN[:, 1, :] = _XI4[None, :, 1] * t[:, :, 0] / 4.0
    return N, dN


def shape_quad8(gp):
    """N (ng, 8) and dN/dxi (ng, 2, 8) of the 8-node serendipity quadrilateral."""
    ng = len(gp)
    N = np.empty((ng, 8))
    dN = np.empty((ng, 2, 8))
    xi, eta = gp[:, 0], gp[:, 1]
    for a, (xa, ea) in enumerate(_XI8Q):
        if xa != 0 and ea != 0:  # corner
            s = xi * xa + eta * ea - 1.0
            N[:, a] = (1 + xi * xa) * (1 + eta * ea) * s / 4.0
            dN[:, 0, a] = xa * (1 + eta * ea) * (2 * xi * xa + eta * ea) / 4.0
            dN[:, 1, a] = ea * (1 + xi * xa) * (xi * xa + 2 * eta * ea) / 4.0
        elif xa == 0:  # mid-side on eta = +-1
            N[:, a] = (1 - xi ** 2) * (1 + eta * ea) / 2.0
            dN[:, 0, a] = -xi * (1 + eta * ea)
            dN[:, 1, a] = (1 - xi ** 2) * ea / 2.0
        else:  # mid-side on xi = +-1
            N[:, a] = (1 + xi * xa) * (1 - eta ** 2) / 2.0
            dN[:, 0, a] = xa * (1 - eta ** 2) / 2.0
            dN[:, 1, a] = -eta * (1 + xi * xa)
    return N, dN


def _shape(kind, gp):
    return shape_quad4(gp) if kind == "quad4" else shape_quad8(gp)


class QuadElement:
    """Pre-computed strain-displacement matrices (6-component Voigt strain) for all
    elements and Gauss points; same interface as ``fem.HexElement``."""

    def __init__(self, nodes: np.ndarray, elems: np.ndarray, kind: str = "quad4",
                 axisymmetric: bool = False, bbar: bool | None = None,
                 integration: str | None = None):
        self.kind = kind
        nen = elems.shape[1]
        if kind == "quad4":
            assert nen == 4
            gp, gw = gauss_points_2d(2 if integration in (None, "full") else 1)
            bbar = True if bbar is None else bbar
        elif kind == "quad8":
            assert nen == 8
            gp, gw = gauss_points_2d(3 if integration == "full" else 2)
            bbar = False if bbar is None else bbar
        else:
            raise ValueError(kind)
        self.N, dNdxi = _shape(kind, gp)
        self.nen, self.nde = nen, 2 * nen
        Xe = nodes[elems]  # (ne, nen, 2)
        J = np.einsum("gin,enj->egij", dNdxi, Xe)
        self.detJ = np.linalg.det(J)
        if np.any(self.detJ <= 0):
            raise ValueError("non-positive Jacobian in mesh")
        dNdx = np.linalg.solve(J, np.broadcast_to(dNdxi, J.shape[:2] + dNdxi.shape[1:]))
        self.xg = np.einsum("gn,enj->egj", self.N, Xe)  # Gauss point coordinates (x, z)
        self.wdet = self.detJ * gw[None, :]
        if axisymmetric:  # integrate over r dr dz (per radian)
            self.wdet = self.wdet * self.xg[..., 0]
        self.vol = self.wdet.sum(axis=1)
        ne, ng = self.detJ.shape
        B = np.zeros((ne, ng, 6, self.nde))
        cu, cw = 2 * np.arange(nen), 2 * np.arange(nen) + 1
        B[:, :, 0, cu] = dNdx[:, :, 0]  # eps_xx = du/dx
        B[:, :, 2, cw] = dNdx[:, :, 1]  # eps_zz = dw/dz
        B[:, :, 5, cu] = dNdx[:, :, 1]  # gamma_xz = du/dz + dw/dx
        B[:, :, 5, cw] = dNdx[:, :, 0]
        if axisymmetric:  # hoop strain eps_yy = u / r
            B[:, :, 1, cu] = self.N[None, :, :] / self.xg[..., 0][..., None]
        if bbar:  # replace the volumetric part by its element average
            Bv = B[:, :, 0] + B[:, :, 1] + B[:, :, 2]  # (ne, ng, nde)
            mean = np.einsum("egn,eg->en", Bv, self.wdet) / self.vol[:, None]
            corr = (mean[:, None, :] - Bv) / 3.0
            for i in range(3):
                B[:, :, i] += corr
        self.B = B
        self.edof = (2 * elems[:, :, None] + np.arange(2)).reshape(len(elems), self.nde)

    def element_matrices(self, Dg, elems=None):
        B = self.B if elems is None else self.B[elems]
        w = self.wdet if elems is None else self.wdet[elems]
        return np.matmul(np.swapaxes(B, -1, -2) * w[..., None, None], np.matmul(Dg, B)).sum(axis=1)

    def stiffness(self, D, ndof):
        import scipy.sparse as sp
        Ke = self.element_matrices(D)
        r = np.repeat(self.edof, self.nde, axis=1).ravel()
        c = np.tile(self.edof, (1, self.nde)).ravel()
        return sp.csr_matrix((Ke.ravel(), (r, c)), shape=(ndof, ndof))

    def strain(self, u):
        return np.matmul(self.B, u[self.edof][:, None, :, None])[..., 0]

    def internal_force(self, sig, ndof):
        fe = np.matmul(np.swapaxes(self.B, -1, -2), (sig * self.wdet[..., None])[..., None]).sum(axis=1)[..., 0]
        return np.bincount(self.edof.ravel(), fe.ravel(), minlength=ndof)

    def body_force(self, bz, ndof):
        fe = np.einsum("gn,eg->en", self.N, self.wdet) * bz
        f = np.zeros(ndof)
        np.add.at(f, self.edof[:, 1::2].ravel(), fe.ravel())
        return f


# ---------------------------------------------------------------------- meshes
@dataclass
class QuadMesh:
    nodes: np.ndarray  # (nn, 2): x (or r), z
    elems: np.ndarray  # (ne, 4) or (ne, 8)
    xc: np.ndarray
    zc: np.ndarray
    b: float  # footing half-width (plane strain) or radius (axisymmetric)
    axisymmetric: bool = False
    kind: str = "quad4"
    plane_strain: bool = True  # attribute read by shared code; True for both 2D cases

    @property
    def footing_area_model(self) -> float:
        """Footing area of the model: b per unit length, or b^2/2 per radian."""
        return self.b ** 2 / 2.0 if self.axisymmetric else self.b

    def top_elements(self):
        nx, nz = len(self.xc) - 1, len(self.zc) - 1
        return np.arange(nx) + nx * (nz - 1)


def structured_quad(xc, zc, kind="quad4"):
    """Quadrilaterals on the grid xc x zc (node numbering x fastest)."""
    xc, zc = np.asarray(xc, float), np.asarray(zc, float)
    if kind == "quad4":
        nx = len(xc)
        X, Z = np.meshgrid(xc, zc, indexing="xy")
        nodes = np.column_stack([X.ravel(), Z.ravel()])
        i, k = np.meshgrid(np.arange(len(xc) - 1), np.arange(len(zc) - 1), indexing="xy")
        i, k = i.ravel(), k.ravel()
        nid = lambda a, c: a + nx * c  # noqa: E731
        elems = np.column_stack([nid(i, k), nid(i + 1, k), nid(i + 1, k + 1), nid(i, k + 1)])
        return nodes, elems

    def dbl(c):
        out = np.empty(2 * len(c) - 1)
        out[0::2], out[1::2] = c, 0.5 * (c[:-1] + c[1:])
        return out

    X2, Z2 = dbl(xc), dbl(zc)
    i, k = np.meshgrid(np.arange(len(xc) - 1), np.arange(len(zc) - 1), indexing="xy")
    i, k = i.ravel(), k.ravel()
    off = _XI8Q.astype(int)
    I = 2 * i[:, None] + 1 + off[None, :, 0]
    K = 2 * k[:, None] + 1 + off[None, :, 1]
    gid = I + len(X2) * K
    used, elems = np.unique(gid, return_inverse=True)
    elems = elems.reshape(gid.shape)
    nodes = np.column_stack([X2[used % len(X2)], Z2[used // len(X2)]])
    return nodes, elems


def footing_mesh_2d(B: float, extent: float = 4.0, depth: float = 3.0, n_in: int = 24,
                    n_out: int = 48, n_z: int = 48, h_edge_frac: float = 0.005,
                    element: str = "quad4", axisymmetric: bool = False,
                    fine_extent: float = 0.0, n_fine: int = 0, fine_depth: float = 0.0,
                    n_fine_z: int = 0) -> QuadMesh:
    """Half model (x >= 0) of a strip of width B (plane strain) or a circle of diameter B
    (axisymmetric). ``extent`` and ``depth`` are measured in B from the footing edge and
    the surface; elements of size ``h_edge_frac * B`` at the footing edge grow
    geometrically outwards and downwards; optional fine zones as in ``mesh.footing_mesh_3d``."""
    b = B / 2.0
    h = h_edge_frac * B
    xc = edge_refined_axis(b, b + extent * B, n_in, n_out, h, fine_extent * B, n_fine)
    zc = depth_axis(depth * B, n_z, h, fine_depth * B, n_fine_z)
    nodes, elems = structured_quad(xc, zc, element)
    return QuadMesh(nodes, elems, xc, zc, b, axisymmetric, element)


# ---------------------------------------------------------------------- analysis
class Footing2D(FootingFEM):
    """Rigid strip (plane strain) or circular (axisymmetric) footing; same analyses as
    :class:`fem.FootingFEM` (``rigid_footing``, ``flexible_elastic``)."""

    def __init__(self, mesh: QuadMesh, material: MohrCoulomb, rough: bool = True,
                 gamma: float = 0.0, K0: float = 1.0, surcharge: float = 0.0,
                 bbar: bool | None = None, integration: str | None = None,
                 solver: str = "direct"):
        self.mesh, self.mat, self.rough = mesh, material, rough
        self.gamma, self.K0, self.surcharge = gamma, K0, surcharge
        nodes = mesh.nodes
        self.nn = len(nodes)
        self.ndof = 2 * self.nn
        self.dpn, self.vdir, self.hdirs = 2, 1, (0,)
        self.el = QuadElement(nodes, mesh.elems, mesh.kind, mesh.axisymmetric, bbar, integration)
        if solver not in ("direct", "pcg"):
            raise ValueError("solver must be 'direct' or 'pcg'")
        self.solver = solver
        self.K = self.el.stiffness(material.D, self.ndof)

        x, z = nodes.T
        tol = 1e-9 * max(np.ptp(x), np.ptp(z))
        fixed = np.zeros(self.ndof, bool)
        fixed[0::2] |= (np.abs(x) < tol) | (np.abs(x - x.max()) < tol)  # symmetry / axis, far side
        bottom = np.abs(z - z.min()) < tol
        fixed[0::2] |= bottom
        fixed[1::2] |= bottom
        top = np.abs(z - z.max()) < tol
        self.footing_nodes = np.flatnonzero(top & (x <= mesh.b + tol))
        self.base_fixed = fixed
        self.top_tol = tol

        self.f_ext = np.zeros(self.ndof)
        if gamma:
            self.f_ext += self.el.body_force(-gamma, self.ndof)
        if surcharge:
            self.f_ext += self._surface_load(surcharge, inside=False)
        szz = -(surcharge + gamma * (-self.el.xg[..., 1]))
        sig0 = np.zeros(self.el.xg.shape[:2] + (6,))
        sig0[..., 2] = szz
        sig0[..., 0] = sig0[..., 1] = K0 * szz
        self.sig0 = sig0

    def _surface_load(self, p: float, inside: bool) -> np.ndarray:
        """Consistent nodal forces of a uniform downward pressure p on the top edges
        inside (x < b) or outside the footing (weighted by r for axisymmetry)."""
        m = self.mesh
        top = m.top_elements()
        xe = m.nodes[m.elems[top]]  # (nt, nen, 2)
        x1, x2 = xe[:, 0, 0], xe[:, 1, 0]  # bottom-left/right corners share x with the top edge
        cen = 0.5 * (x1 + x2)
        sel = cen < m.b if inside else cen >= m.b
        g, w = np.polynomial.legendre.leggauss(3)
        N, _ = _shape(m.kind, np.column_stack([g, np.ones(3)]))  # on the edge eta = +1
        f = np.zeros(self.ndof)
        for e, a, c in zip(top[sel], x1[sel], x2[sel]):
            xs = 0.5 * (a + c) + 0.5 * (c - a) * g
            r = xs if m.axisymmetric else np.ones(3)
            fe = -p * (N * (w * r * 0.5 * (c - a))[:, None]).sum(axis=0)
            np.add.at(f, 2 * m.elems[e] + 1, fe)
        return f
