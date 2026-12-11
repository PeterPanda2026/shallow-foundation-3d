"""Closed-form and published reference solutions used to verify the LEM and FEM codes."""

from __future__ import annotations

import math

import numpy as np

# ------------------------------------------------------------------ plasticity references
STRIP_NC = 2.0 + math.pi  # exact, strip, Tresca, smooth or rough


def strip_exact_factors(phi_deg: float):
    """Exact (Nc, Nq) of a weightless Mohr-Coulomb strip (exact closed form)."""
    p = math.radians(phi_deg)
    nq = math.exp(math.pi * math.tan(p)) * math.tan(math.pi / 4 + p / 2) ** 2
    nc = (nq - 1) / math.tan(p) if phi_deg > 0 else STRIP_NC
    return nc, nq


# Published 3D undrained (Tresca) bearing-capacity factors for surface footings
PUBLISHED_3D_NC = {
    # Smooth circle - exact axisymmetric solution (1955)
    "circle_smooth_exact": 5.69,
    # Rough circle - exact axisymmetric solution (1960)
    "circle_rough_exact": 6.05,
    # Published 3D FE study of square/rectangular footings (Int. J. Geomech. 6(3), 2006): rough square,
    # 3D FE; their fitted shape factor sc = 1 + 0.214 B/L - 0.067 (B/L)^2 -> 1.147 x 5.14
    "square_rough_fe_2006": (2 + math.pi) * (1 + 0.214 - 0.067),
    # Published 3D finite-element limit-analysis study (Can. Geotech. J. 41(2), 2004):
    # analysis bounds for a surface square footing
    "square_fela_2004_lower": 5.52,
    "square_fela_2004_upper": 6.22,  # bound values quoted from memory: verify in the paper
    # Empirical undrained-chart value for a surface square / circle
    "square_undrained_chart": 6.0,
}


# ------------------------------------------------------------------ elasticity references
def _rect_corner_stress(a, b, z):
    """sigma_z / q at depth z below the corner of a uniformly loaded a x b rectangle on an
    elastic half-space (closed-form integration of the point-load solution).

    a, b may be negative (signed areas for superposition); the result is odd in a and b.
    """
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    z = np.asarray(z, float)
    R = np.sqrt(a * a + b * b + z * z)
    with np.errstate(divide="ignore", invalid="ignore"):
        t1 = np.arctan2(a * b, z * R)
        t2 = a * b * z / R * (1.0 / (a * a + z * z) + 1.0 / (b * b + z * z))
    return np.nan_to_num((t1 + t2) / (2 * np.pi))


def rect_load_sigma_z(q, x1, x2, y1, y2, x, y, z):
    """Vertical stress (compression positive) at (x, y, depth z) under a uniform pressure q
    on the rectangle [x1, x2] x [y1, y2] at the surface of an elastic half-space."""
    F = _rect_corner_stress
    return q * (F(x2 - x, y2 - y, z) - F(x1 - x, y2 - y, z)
                - F(x2 - x, y1 - y, z) + F(x1 - x, y1 - y, z))


def layer_corner_settlement(q, a, b, H, E, nu):
    """Settlement of the corner of a flexible a x b (a >= b) rectangular load on an elastic
    layer of thickness H over a rigid base (finite-layer approximation).
    H = inf gives the exact half-space corner settlement."""
    if a < b:
        a, b = b, a
    m = a / b
    if math.isinf(H):
        F1 = (m * math.log((1 + math.sqrt(m * m + 1)) / m) + math.log(m + math.sqrt(m * m + 1))) / math.pi
        F2 = 0.0
    else:
        n = H / b
        s1 = math.sqrt(m * m + 1)
        s2 = math.sqrt(m * m + n * n)
        s3 = math.sqrt(m * m + n * n + 1)
        F1 = (m * math.log((1 + s1) * s2 / (m * (1 + s3))) + math.log((m + s1) * math.sqrt(1 + n * n) / (m + s3))) / math.pi
        F2 = n / (2 * math.pi) * math.atan(m / (n * s3))
    return q * b / E * ((1 - nu ** 2) * F1 + (1 - nu - 2 * nu ** 2) * F2)


def flexible_rect_center_settlement(q, B, L, H, E, nu):
    """Centre settlement of a flexible B x L load = 4 corner solutions of B/2 x L/2."""
    return 4.0 * layer_corner_settlement(q, L / 2, B / 2, H, E, nu)
