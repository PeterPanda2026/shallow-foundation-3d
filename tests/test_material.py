import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from shallow_foundation.material import MohrCoulomb, principal_values, voigt_to_tensor  # noqa: E402

RNG = np.random.default_rng(1)


def _random_stresses(n=500, scale=60.0, shift=80.0):
    s = RNG.normal(size=(n, 6)) * scale
    s[:, :3] -= RNG.uniform(0, shift, size=(n, 1))
    return s


def test_principal_values_match_eigh():
    s = _random_stresses()
    ref = np.linalg.eigvalsh(voigt_to_tensor(s))[:, ::-1]
    assert np.allclose(principal_values(s), ref, atol=1e-9)


@pytest.mark.parametrize("phi,psi", [(0, 0), (30, 30), (30, 10)])
def test_return_lands_on_yield_surface(phi, psi):
    mat = MohrCoulomb(1000.0, 0.3, 10.0, phi, psi)
    sig, pl = mat.return_map(_random_stresses())
    s = np.linalg.eigvalsh(voigt_to_tensor(sig))[:, ::-1]
    f = mat.yield_value(s)
    assert np.all(f <= 1e-8 * mat.sigc + 1e-9)
    assert np.allclose(f[pl], 0.0, atol=1e-8)
    if phi == 0:  # Tresca: s1 - s3 = 2 c on the yield surface
        assert np.allclose(s[pl, 0] - s[pl, 2], 2 * mat.c)


@pytest.mark.parametrize("phi,psi", [(0, 0), (30, 30), (30, 10)])
def test_consistent_tangent_matches_finite_difference(phi, psi):
    mat = MohrCoulomb(1000.0, 0.3, 10.0, phi, psi)
    worst = 0.0
    for st in _random_stresses(150):
        _, pl, Dt = mat.return_map(st[None], tangent=True)
        if not pl[0]:
            continue
        Dfd = np.zeros((6, 6))
        h = 1e-7
        for j in range(6):
            de = np.zeros(6)
            de[j] = h
            sp, _ = mat.return_map((st + mat.D @ de)[None])
            sm, _ = mat.return_map((st - mat.D @ de)[None])
            Dfd[:, j] = (sp[0] - sm[0]) / (2 * h)
        worst = max(worst, np.abs(Dfd - Dt[0]).max() / np.abs(mat.D).max())
    assert worst < 1e-6
