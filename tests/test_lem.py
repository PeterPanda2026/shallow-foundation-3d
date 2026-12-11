import os
import sys

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from shallow_foundation import lem  # noqa: E402
from verification.lem_cases import run_all  # noqa: E402

CHECKS = run_all()


@pytest.mark.parametrize("check", CHECKS, ids=[f"{c.case}|{c.quantity}" for c in CHECKS])
def test_lem_benchmark(check):
    assert check.passed, (f"{check.quantity}: computed {check.computed:.5g}, "
                          f"reference {check.reference:.5g} ({check.source})")


def test_inclination_reduces_capacity():
    soil = lem.Soil(c=10, phi=30, gamma=18)
    ftg = lem.Footing(B=2, L=3, Df=1)
    for m in ("general_a", "general_b", "general_c", "ec7"):
        q0 = lem.bearing_capacity(soil, ftg, m, lem.Loads(V=1000)).qu
        q1 = lem.bearing_capacity(soil, ftg, m, lem.Loads(V=1000, HB=150)).qu
        assert q1 < q0, m


def test_strip_has_no_shape_effect():
    soil = lem.Soil(c=10, phi=25, gamma=18)
    r = lem.bearing_capacity(soil, lem.Footing(B=2, shape="strip"), "general_c")
    assert r.sc == r.sq == r.sg == 1.0


def test_too_large_eccentricity_raises():
    with pytest.raises(ValueError):
        lem.bearing_capacity(lem.Soil(c=10, phi=30), lem.Footing(B=2, shape="square"), "ec7",
                             lem.Loads(V=100, MB=120))
