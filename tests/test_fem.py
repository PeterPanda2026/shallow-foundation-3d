import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from shallow_foundation.fem import FootingFEM, Hex8BBar  # noqa: E402
from shallow_foundation.material import MohrCoulomb  # noqa: E402
from shallow_foundation.mesh import footing_mesh_3d, strip_mesh, structured_hex  # noqa: E402


def _distorted_block():
    xc = np.array([0.0, 0.3, 0.8, 1.0])
    nodes, elems = structured_hex(xc, xc, xc - 1.0)
    rng = np.random.default_rng(0)
    interior = np.all((nodes > -0.99) & (nodes < 0.99) & (np.abs(nodes) > 0.01), axis=1)
    nodes[interior] += rng.uniform(-0.08, 0.08, size=(interior.sum(), 3))
    return nodes, elems


def test_patch_test_uniform_strain_is_exact():
    """Linear displacement field -> exact constant strain in distorted B-bar hexahedra."""
    nodes, elems = _distorted_block()
    el = Hex8BBar(nodes, elems)
    G = np.array([[1e-3, 2e-4, -3e-4], [5e-4, -2e-3, 1e-4], [0.0, 3e-4, 4e-4]])
    u = (nodes @ G.T).ravel()
    eps = el.strain(u)
    ref = np.array([G[0, 0], G[1, 1], G[2, 2], G[0, 1] + G[1, 0], G[1, 2] + G[2, 1], G[2, 0] + G[0, 2]])
    assert np.allclose(eps, ref, atol=1e-12)


def test_stiffness_symmetric_and_rigid_body_free():
    nodes, elems = _distorted_block()
    el = Hex8BBar(nodes, elems)
    K = el.stiffness(MohrCoulomb(1000, 0.3, 1, 0).D, 3 * len(nodes)).toarray()
    assert np.allclose(K, K.T, atol=1e-8 * np.abs(K).max())
    for d in range(3):
        u = np.zeros(3 * len(nodes))
        u[d::3] = 1.0
        assert np.abs(K @ u).max() < 1e-8 * np.abs(K).max()


def test_geostatic_state_is_in_equilibrium():
    mesh = footing_mesh_3d(1.0, extent=1.5, depth=1.5, n_in=3, n_out=4, n_z=5, h_edge_frac=0.1)
    fem = FootingFEM(mesh, MohrCoulomb(1e4, 0.3, 50, 30), gamma=18.0, K0=0.5, surcharge=10.0)
    r = fem.f_ext - fem.el.internal_force(fem.sig0, fem.ndof)
    free = ~fem.base_fixed
    free[3 * fem.footing_nodes + 2] = False  # the footing nodes carry the surcharge under the footing
    assert np.abs(r[free]).max() < 1e-9 * np.abs(fem.f_ext).max()


def test_strip_tresca_close_to_exact_coarse():
    mesh = strip_mesh(1.0, extent=3, depth=2, n_in=8, n_out=14, n_z=14, h_edge_frac=0.03)
    res = FootingFEM(mesh, MohrCoulomb(1000.0, 0.3, 1.0, 0.0), rough=False).rigid_footing(
        0.03, nsteps=12, growth=1.2)
    assert all(res.converged)
    assert abs(res.q_ult / (2 + math.pi) - 1) < 0.06


# ----------------------------------------------------------------------------- hex20
from shallow_foundation.fem import FootingResult, HexElement, _XI20, shape_hex20  # noqa: E402
from shallow_foundation.mesh import structured_hex20  # noqa: E402


def test_hex20_shape_functions():
    N, _ = shape_hex20(_XI20)
    assert np.allclose(N, np.eye(20))
    gp = np.random.default_rng(2).uniform(-1, 1, (6, 3))
    N, dN = shape_hex20(gp)
    assert np.allclose(N.sum(1), 1.0) and np.allclose(dN.sum(2), 0.0)
    h = 1e-6
    for d in range(3):
        e = np.zeros(3)
        e[d] = h
        fd = (shape_hex20(gp + e)[0] - shape_hex20(gp - e)[0]) / (2 * h)
        assert np.allclose(fd, dN[:, d, :], atol=1e-8)


def test_hex20_quadratic_patch_test():
    """hex20 reproduces a complete quadratic displacement field exactly."""
    nodes, elems = structured_hex20([0, .3, 1.], [0, .5, .8, 1.], [-1, -.4, 0])
    el = HexElement(nodes, elems, kind="hex20", integration="full")
    x, y, z = nodes.T
    u = np.column_stack([0.01 * x * x + 0.02 * y * z, 0.03 * x * y, -0.01 * z * z + 0.02 * x * z]).ravel()
    X, Y, Z = el.xg[..., 0], el.xg[..., 1], el.xg[..., 2]
    ref = np.stack([0.02 * X, 0.03 * X, 0.02 * X - 0.02 * Z, 0.02 * Z + 0.03 * Y, 0 * Y, 0.02 * Z + 0.02 * Y], -1)
    assert np.allclose(el.strain(u), ref, atol=1e-14)


def test_hex20_surface_load_and_geostatic_equilibrium():
    mesh = footing_mesh_3d(1.0, extent=1.5, depth=1.5, n_in=2, n_out=3, n_z=3, h_edge_frac=0.15,
                           element="hex20")
    fem = FootingFEM(mesh, MohrCoulomb(1e4, 0.3, 50, 30), gamma=18.0, K0=0.5, surcharge=10.0)
    assert np.isclose(fem._surface_load(1.0, inside=True).sum(), -0.25)
    r = fem.f_ext - fem.el.internal_force(fem.sig0, fem.ndof)
    free = ~fem.base_fixed
    free[3 * fem.footing_nodes + 2] = False
    assert np.abs(r[free]).max() < 1e-9 * np.abs(fem.f_ext).max()


def test_q_collapse_ignores_post_collapse_drift():
    s = np.linspace(0, 0.1, 21)
    p = np.minimum(100 * s, 5.0) + 0.5 * np.maximum(s - 0.05, 0)  # plateau 5 + slow drift
    res = FootingResult(s, p)
    assert res.q_ult > 5.0 and np.isclose(res.q_collapse(), 5.0)
