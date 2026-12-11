"""Structured, graded 8-node hexahedral meshes for shallow-foundation problems.

Coordinates: x, y horizontal, z vertical (upwards); ground surface at z = 0, soil in
z < 0. The footing centre is at the origin; meshes model one quarter (x, y >= 0) of a
rectangular footing using the two symmetry planes, or a one-element-thick slice
(x >= 0) for plane strain.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


def geometric(length: float, n: int, h0: float) -> np.ndarray:
    """n geometric element sizes summing to ``length`` with first size ``h0``."""
    if n == 1:
        return np.array([length])
    if abs(h0 * n - length) < 1e-12 * length:
        return np.full(n, length / n)
    # solve h0 (r^n - 1)/(r - 1) = length for r by bisection
    lo, hi = (1e-6, 1.0) if h0 * n > length else (1.0, 100.0)
    for _ in range(200):
        r = 0.5 * (lo + hi)
        s = h0 * n if abs(r - 1) < 1e-14 else h0 * (r ** n - 1) / (r - 1)
        if s > length:
            hi = r
        else:
            lo = r
    return h0 * r ** np.arange(n) * length / (h0 * (r ** n - 1) / (r - 1))


def _graded(length: float, n: int, h0: float, fine_len: float = 0.0, n_fine: int = 0):
    """Element sizes over ``length`` starting at h0. With a fine zone, the first
    ``fine_len`` is covered by ``n_fine`` slowly growing elements and the remaining
    length by ``n`` elements growing from the last fine size."""
    if fine_len <= 0 or n_fine <= 0 or fine_len >= length:
        return geometric(length, n, h0)
    hf = geometric(fine_len, n_fine, h0)
    return np.concatenate([hf, geometric(length - fine_len, n, hf[-1])])


def edge_refined_axis(half_width: float, extent: float, n_in: int, n_out: int,
                      h_edge: float, fine_len: float = 0.0, n_fine: int = 0) -> np.ndarray:
    """Grid coordinates 0..extent with a node at ``half_width`` (footing edge) and the
    finest elements (size h_edge) on both sides of the edge; optionally a fine zone of
    length ``fine_len`` with ``n_fine`` elements outside the edge."""
    hin = geometric(half_width, n_in, h_edge)[::-1]  # fine at the edge
    hout = _graded(extent - half_width, n_out, h_edge, fine_len, n_fine)
    return np.concatenate([[0.0], np.cumsum(np.concatenate([hin, hout]))])


def depth_axis(depth: float, n: int, h_top: float, fine_len: float = 0.0, n_fine: int = 0) -> np.ndarray:
    h = _graded(depth, n, h_top, fine_len, n_fine)
    return -np.concatenate([[0.0], np.cumsum(h)])[::-1]  # ascending from -depth to 0


@dataclass
class HexMesh:
    nodes: np.ndarray  # (nn, 3)
    elems: np.ndarray  # (ne, 8) or (ne, 20)
    xc: np.ndarray
    yc: np.ndarray
    zc: np.ndarray
    footing_half: tuple  # (b, l): footing half-dimensions in the model (l = slice thickness for plane strain)
    plane_strain: bool = False
    quarter: bool = True
    kind: str = "hex8"

    @property
    def footing_area_model(self) -> float:
        b, l = self.footing_half
        return b * l

    @property
    def symmetry_factor(self) -> float:
        """Multiplier from model reaction to the full footing (quarter -> x4, strip -> x2)."""
        return 2.0 if self.plane_strain else 4.0

    def top_faces(self):
        """Top-surface faces: (element index, corner node ids (4,), mid-side node ids (4,)
        or None for hex8, centroid (2,), area)."""
        nx, ny = len(self.xc) - 1, len(self.yc) - 1
        nz = len(self.zc) - 1
        top = np.arange(nx * ny) + nx * ny * (nz - 1)
        fn = self.elems[top][:, 4:8]
        xy = self.nodes[fn][:, :, :2]
        cen = xy.mean(axis=1)
        dx = xy[:, 1, 0] - xy[:, 0, 0]
        dy = xy[:, 2, 1] - xy[:, 1, 1]
        mid = self.elems[top][:, 16:20] if self.kind == "hex20" else None
        return top, fn, mid, cen, np.abs(dx * dy)


def structured_hex(xc, yc, zc) -> tuple:
    nx, ny, nz = len(xc), len(yc), len(zc)
    X, Y, Z = np.meshgrid(xc, yc, zc, indexing="ij")
    nodes = np.column_stack([X.ravel(order="F"), Y.ravel(order="F"), Z.ravel(order="F")])

    def nid(i, j, k):
        return i + nx * (j + ny * k)

    i, j, k = np.meshgrid(np.arange(nx - 1), np.arange(ny - 1), np.arange(nz - 1), indexing="ij")
    i, j, k = i.ravel(order="F"), j.ravel(order="F"), k.ravel(order="F")
    elems = np.column_stack([
        nid(i, j, k), nid(i + 1, j, k), nid(i + 1, j + 1, k), nid(i, j + 1, k),
        nid(i, j, k + 1), nid(i + 1, j, k + 1), nid(i + 1, j + 1, k + 1), nid(i, j + 1, k + 1),
    ])
    return nodes, elems


def structured_hex20(xc, yc, zc) -> tuple:
    """20-node serendipity hexahedra on the grid xc x yc x zc (straight edges)."""
    from .fem import _XI20  # natural coordinates define the local node order

    def dbl(c):
        c = np.asarray(c, float)
        out = np.empty(2 * len(c) - 1)
        out[0::2], out[1::2] = c, 0.5 * (c[:-1] + c[1:])
        return out

    X2, Y2, Z2 = dbl(xc), dbl(yc), dbl(zc)
    n2 = (len(X2), len(Y2), len(Z2))
    i, j, k = np.meshgrid(np.arange(len(xc) - 1), np.arange(len(yc) - 1), np.arange(len(zc) - 1),
                          indexing="ij")
    i, j, k = i.ravel(order="F"), j.ravel(order="F"), k.ravel(order="F")
    off = _XI20.astype(int)
    I = 2 * i[:, None] + 1 + off[None, :, 0]
    J = 2 * j[:, None] + 1 + off[None, :, 1]
    K = 2 * k[:, None] + 1 + off[None, :, 2]
    gid = I + n2[0] * (J + n2[1] * K)
    used, elems = np.unique(gid, return_inverse=True)
    elems = elems.reshape(gid.shape)
    gi = used % n2[0]
    gj = (used // n2[0]) % n2[1]
    gk = used // (n2[0] * n2[1])
    nodes = np.column_stack([X2[gi], Y2[gj], Z2[gk]])
    return nodes, elems


def _build(xc, yc, zc, element):
    if element == "hex8":
        return structured_hex(xc, yc, zc)
    if element == "hex20":
        return structured_hex20(xc, yc, zc)
    raise ValueError("element must be 'hex8' or 'hex20'")


def footing_mesh_3d(B: float, L: float | None = None, extent: float = 4.0, depth: float = 3.0,
                    n_in: int = 8, n_out: int = 12, n_z: int = 14, h_edge_frac: float = 0.04,
                    element: str = "hex8", fine_extent: float = 0.0, n_fine: int = 0,
                    fine_depth: float = 0.0, n_fine_z: int = 0) -> HexMesh:
    """Quarter mesh of a B x L rectangular (or square) footing on the surface.

    extent, depth : lateral extent from the footing edge and depth, in multiples of B.
    h_edge_frac   : element size at the footing edge as a fraction of B.
    element       : 'hex8' (B-bar) or 'hex20' (quadratic serendipity).
    fine_extent, n_fine, fine_depth, n_fine_z : optional fine zone (in multiples of B)
        beyond the footing edge / below the surface, to resolve wide failure mechanisms;
        n_out / n_z elements then cover the rest of the domain.
    """
    L = B if L is None else L
    b, l = B / 2.0, L / 2.0
    h = h_edge_frac * B
    xc = edge_refined_axis(b, b + extent * B, n_in, n_out, h, fine_extent * B, n_fine)
    n_in_y = max(int(round(n_in * l / b)), n_in) if L > B else n_in
    yc = edge_refined_axis(l, l + extent * B, n_in_y, n_out, h, fine_extent * B, n_fine)
    zc = depth_axis(depth * B, n_z, h, fine_depth * B, n_fine_z)
    nodes, elems = _build(xc, yc, zc, element)
    return HexMesh(nodes, elems, xc, yc, zc, (b, l), plane_strain=False, kind=element)


def strip_mesh(B: float, extent: float = 4.0, depth: float = 3.0, n_in: int = 12, n_out: int = 24,
               n_z: int = 24, h_edge_frac: float = 0.02, thickness: float | None = None,
               element: str = "hex8", fine_extent: float = 0.0, n_fine: int = 0,
               fine_depth: float = 0.0, n_fine_z: int = 0) -> HexMesh:
    """One-element-thick plane-strain slice (x >= 0) of a strip footing of width B.
    Arguments as for :func:`footing_mesh_3d`."""
    b = B / 2.0
    h = h_edge_frac * B
    xc = edge_refined_axis(b, b + extent * B, n_in, n_out, h, fine_extent * B, n_fine)
    t = thickness if thickness is not None else 0.05 * B
    yc = np.array([0.0, t])
    zc = depth_axis(depth * B, n_z, h, fine_depth * B, n_fine_z)
    nodes, elems = _build(xc, yc, zc, element)
    return HexMesh(nodes, elems, xc, yc, zc, (b, t), plane_strain=True, kind=element)
