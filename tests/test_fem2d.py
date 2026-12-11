import math

import numpy as np
import pytest

from shallow_foundation.fem2d import (Footing2D, QuadElement, footing_mesh_2d, shape_quad4,
                                      shape_quad8)
from shallow_foundation.material import MohrCoulomb

TRESCA = MohrCoulomb(1000.0, 0.3, 1.0, 0.0)


@pytest.mark.parametrize("shape", [shape_quad4, shape_quad8])
def test_shape_functions(shape):
    rng = np.random.default_rng(0)
    gp = rng.uniform(-1, 1, (6, 2))
    N, dN = shape(gp)
    assert np.allclose(N.sum(axis=1), 1.0)
    assert np.allclose(dN.sum(axis=2), 0.0, atol=1e-12)
    e = 1e-7
    for d in range(2):
        Np, _ = shape(gp + e * np.eye(2)[d])
        assert np.allclose((Np - N) / e, dN[:, d], atol=1e-5)


@pytest.mark.parametrize("kind", ["quad4", "quad8"])
@pytest.mark.parametrize("axi", [False, True])
def test_patch_constant_strain(kind, axi):
    """A displacement field with constant strain is reproduced exactly (plane strain:
    linear u, w; axisymmetric: u = a r gives constant hoop strain a)."""
    m = footing_mesh_2d(1.0, 1.0, 1.0, 4, 4, 5, 0.05, kind, axi)
    el = QuadElement(m.nodes, m.elems, kind, axi, bbar=False)
    x, z = m.nodes.T
    u = np.zeros(2 * len(x))
    u[0::2] = 0.01 * x + (0.0 if axi else 0.02 * z)
    u[1::2] = 0.03 * z - 0.005 * x
    exp = [0.01, 0.01 if axi else 0.0, 0.03, 0.0, 0.0, -0.005 if axi else 0.015]
    assert np.allclose(el.strain(u), exp, atol=1e-12)


@pytest.mark.parametrize("axi", [False, True])
def test_surface_load_total(axi):
    m = footing_mesh_2d(1.0, 2.0, 1.0, 6, 8, 6, 0.05, "quad8", axi)
    fe = Footing2D(m, TRESCA)
    total = fe._surface_load(2.0, inside=True).sum()
    assert total == pytest.approx(-2.0 * m.footing_area_model, rel=1e-12)


@pytest.mark.parametrize("axi", [False, True])
def test_geostatic_equilibrium(axi):
    """Initial K0 stresses balance self weight plus surcharge exactly (zero residual)
    everywhere except at the footing nodes, which carry the surcharge under the footing."""
    m = footing_mesh_2d(1.0, 2.0, 1.5, 6, 8, 8, 0.05, "quad4", axi)
    fe = Footing2D(m, TRESCA, gamma=18.0, K0=1.0, surcharge=10.0)
    r = fe.f_ext - fe.el.internal_force(fe.sig0, fe.ndof)
    free = ~fe.base_fixed
    free[2 * fe.footing_nodes + 1] = False  # the footing carries the surcharge under it
    assert np.abs(r[free]).max() < 1e-9 * np.abs(fe.f_ext).max()


@pytest.mark.parametrize("axi,exact", [
    (False, lambda z: (2 * math.atan(0.5 / z) + math.sin(2 * math.atan(0.5 / z))) / math.pi),
    (True, lambda z: 1 - (1 + (0.5 / z) ** 2) ** -1.5),
])
def test_elastic_centreline_stress(axi, exact):
    m = footing_mesh_2d(1.0, 6.0, 6.0, 12, 24, 30, 0.02, "quad8", axi)
    fe = Footing2D(m, TRESCA)
    _, sig = fe.flexible_elastic(1.0)
    first = np.flatnonzero(fe.mesh.nodes[fe.mesh.elems][:, :, 0].min(axis=1) == 0.0)
    xg = fe.el.xg[first].reshape(-1, 2)
    s = -sig[first, :, 2].ravel()
    for zt in (0.3, 0.7):
        i = np.argmin(np.abs(-xg[:, 1] - zt) + 10 * xg[:, 0])
        assert s[i] == pytest.approx(exact(-xg[i, 1]), rel=0.02)


def test_strip_tresca_coarse():
    m = footing_mesh_2d(1.0, 2.0, 1.5, 10, 16, 16, 0.02)
    r = Footing2D(m, TRESCA, rough=False).rigid_footing(0.03, nsteps=14, growth=1.2)
    assert all(r.converged)
    assert 2 + math.pi < r.q_ult < 1.06 * (2 + math.pi)
