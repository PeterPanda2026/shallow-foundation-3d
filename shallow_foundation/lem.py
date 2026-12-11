"""Limit-equilibrium (LEM) bearing capacity of 3D shallow foundations.

The classical bearing-capacity equation (method 'classic', generalised in methods
'general_a', 'general_b', 'general_c' and EN 1997-1:2004 Annex D) is the limit-equilibrium
solution of a plane-strain classical wedge-fan-wedge failure mechanism, extended to finite 3D footings
with empirical shape, depth and load-inclination factors:

    q_u = c Nc sc dc ic  +  q Nq sq dq iq  +  0.5 gamma' B' Ngamma sgamma dgamma igamma

Load eccentricity is handled with the effective-area concept
(B' = B - 2 e_B, L' = L - 2 e_L, Q_u = q_u A').

Units are free but must be consistent (kN, m, kPa, kN/m^3 are used in the examples).
Angles are given in degrees.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field, asdict
from typing import Optional

GAMMA_W = 9.81  # unit weight of water [kN/m^3]

METHODS = ("classic", "general_a", "general_b", "general_c", "ec7", "undrained_chart")


# --------------------------------------------------------------------------------------
# Input data
# --------------------------------------------------------------------------------------
@dataclass
class Soil:
    """Soil strength parameters.

    For an undrained (total stress) analysis give ``phi=0`` and ``c=c_u``.
    """

    c: float = 0.0  # cohesion c' (drained) or undrained strength c_u [kPa]
    phi: float = 0.0  # friction angle [deg]
    gamma: float = 18.0  # bulk unit weight above water table [kN/m^3]
    gamma_sat: Optional[float] = None  # saturated unit weight (default = gamma)

    @property
    def gsat(self) -> float:
        return self.gamma if self.gamma_sat is None else self.gamma_sat


@dataclass
class Footing:
    """Footing geometry. ``shape`` is 'strip', 'rectangle', 'square' or 'circle'.

    B is the width (diameter for a circle); L >= B is the length (ignored for strip,
    square and circle).
    """

    B: float
    L: Optional[float] = None
    Df: float = 0.0  # embedment depth
    shape: str = "rectangle"

    def __post_init__(self):
        self.shape = self.shape.lower()
        if self.shape not in ("strip", "rectangle", "square", "circle"):
            raise ValueError(f"unknown footing shape {self.shape!r}")
        if self.shape in ("square", "circle"):
            self.L = self.B
        if self.shape == "rectangle":
            if self.L is None:
                raise ValueError("rectangular footing needs L")
            if self.L < self.B:
                self.B, self.L = self.L, self.B

    @property
    def area(self) -> float:
        if self.shape == "circle":
            return math.pi * self.B ** 2 / 4.0
        if self.shape == "strip":
            return self.B  # per unit length
        return self.B * self.L


@dataclass
class Loads:
    """Resultant loads at foundation base level.

    V  vertical load; HB/HL horizontal load components parallel to B / L;
    MB/ML moments producing eccentricity along B / L (e_B = MB/V, e_L = ML/V).
    For a strip footing all quantities are per unit length.
    """

    V: float = 1.0
    HB: float = 0.0
    HL: float = 0.0
    MB: float = 0.0
    ML: float = 0.0


@dataclass
class BearingResult:
    method: str
    Nc: float
    Nq: float
    Ng: float
    sc: float
    sq: float
    sg: float
    dc: float
    dq: float
    dg: float
    ic: float
    iq: float
    ig: float
    B_eff: float
    L_eff: Optional[float]
    A_eff: float
    q: float  # (effective) overburden pressure at foundation level
    gamma_eff: float  # unit weight used in the N_gamma term
    qu: float  # gross ultimate bearing pressure on the effective area
    Qu: float  # ultimate load = qu * A'
    terms: dict = field(default_factory=dict)

    def as_dict(self):
        return asdict(self)


# --------------------------------------------------------------------------------------
# Bearing-capacity factors
# --------------------------------------------------------------------------------------
def nq_exact(phi_deg: float) -> float:
    """Exact strip Nq = exp(pi tan phi) tan^2(45 + phi/2)."""
    p = math.radians(phi_deg)
    return math.exp(math.pi * math.tan(p)) * math.tan(math.pi / 4 + p / 2) ** 2


def nc_from_nq(nq: float, phi_deg: float, nc0: float = math.pi + 2.0) -> float:
    """Nc = (Nq - 1) cot phi, with the phi -> 0 limit nc0."""
    if phi_deg < 1e-9:
        return nc0
    return (nq - 1.0) / math.tan(math.radians(phi_deg))


def factors(method: str, phi_deg: float):
    """Return (Nc, Nq, Ngamma) for the given method."""
    method = method.lower()
    p = math.radians(phi_deg)
    if method == "classic":
        a = math.exp((0.75 * math.pi - p / 2.0) * math.tan(p))
        nq = a ** 2 / (2.0 * math.cos(math.pi / 4 + p / 2) ** 2)
        nc = nc_from_nq(nq, phi_deg, nc0=1.5 * math.pi + 1.0)
        # published closed-form fit to the classic method's N_gamma
        ng = 2.0 * (nq + 1.0) * math.tan(p) / (1.0 + 0.4 * math.sin(4.0 * p))
        return nc, nq, ng
    nq = nq_exact(phi_deg)
    nc = nc_from_nq(nq, phi_deg)
    if method == "general_a":
        ng = (nq - 1.0) * math.tan(1.4 * p)
    elif method == "general_b":
        ng = 1.5 * (nq - 1.0) * math.tan(p)
    elif method == "general_c":
        ng = 2.0 * (nq + 1.0) * math.tan(p)
    elif method in ("ec7", "undrained_chart"):
        ng = 2.0 * (nq - 1.0) * math.tan(p)
    else:
        raise ValueError(f"unknown method {method!r}")
    return nc, nq, ng


# --------------------------------------------------------------------------------------
# Helpers
# --------------------------------------------------------------------------------------
def effective_dimensions(footing: Footing, loads: Loads):
    """Effective footing dimensions (effective-area method) B', L', A'."""
    V = loads.V
    eB = abs(loads.MB / V) if V else 0.0
    eL = abs(loads.ML / V) if V else 0.0
    if footing.shape == "strip":
        Bp = footing.B - 2.0 * eB
        if Bp <= 0:
            raise ValueError("eccentricity too large: B' <= 0")
        return Bp, None, Bp
    if footing.shape == "circle":
        if eB or eL:
            # equivalent square of equal area (common practice)
            b = math.sqrt(footing.area)
            Bp, Lp = b - 2 * eB, b - 2 * eL
        else:
            return footing.B, footing.B, footing.area
    else:
        Bp, Lp = footing.B - 2.0 * eB, footing.L - 2.0 * eL
    if Bp <= 0 or Lp <= 0:
        raise ValueError("eccentricity too large: effective dimension <= 0")
    if Bp > Lp:
        Bp, Lp = Lp, Bp
    return Bp, Lp, Bp * Lp


def overburden(soil: Soil, footing: Footing, water_depth: Optional[float], B: float):
    """Overburden q at foundation level and unit weight for the N_gamma term.

    Drained analysis uses effective stresses with the three standard water-table cases
    (standard textbook treatment). Undrained (phi = 0)
    analysis uses total stresses.
    """
    g, gs, Df = soil.gamma, soil.gsat, footing.Df
    undrained = soil.phi < 1e-9
    if water_depth is None or water_depth >= Df + B:
        return g * Df, g
    if undrained:
        dw = max(min(water_depth, Df), 0.0)
        return g * dw + gs * (Df - dw), (g if water_depth > Df else gs)
    gp = gs - GAMMA_W
    if water_depth <= Df:
        dw = max(water_depth, 0.0)
        return g * dw + gp * (Df - dw), gp
    d = water_depth - Df
    return g * Df, gp + d / B * (g - gp)


def _k_depth(Df: float, B: float) -> float:
    r = Df / B
    return r if r <= 1.0 else math.atan(r)


# --------------------------------------------------------------------------------------
# Main entry point
# --------------------------------------------------------------------------------------
def bearing_capacity(
    soil: Soil,
    footing: Footing,
    method: str = "general_c",
    loads: Optional[Loads] = None,
    water_depth: Optional[float] = None,
    N_override: Optional[tuple] = None,
    incl_alpha=(5.0, 5.0),
) -> BearingResult:
    """Ultimate bearing capacity of a shallow foundation by limit-equilibrium theory.

    Parameters
    ----------
    soil, footing, loads : input data (``loads=None`` means central vertical load)
    method : 'classic', 'general_a', 'general_b', 'general_c', 'ec7' or 'undrained_chart' (phi = 0 only)
    water_depth : depth of the water table below ground surface (None = deep)
    N_override : optional (Nc, Nq, Ngamma) to use instead of the computed factors,
        e.g. to reproduce a textbook example that reads factors from a table.
    incl_alpha : exponents (alpha1, alpha2) of the general_b inclination factors.
    """
    method = method.lower()
    if method not in METHODS:
        raise ValueError(f"method must be one of {METHODS}")
    loads = loads or Loads(V=1.0)
    phi, c = soil.phi, soil.c
    undrained = phi < 1e-9
    p = math.radians(phi)

    Bp, Lp, Ap = effective_dimensions(footing, loads)
    strip = footing.shape == "strip"
    BL = 0.0 if strip else Bp / Lp  # B'/L'
    B, Df = footing.B, footing.Df
    q, gam = overburden(soil, footing, water_depth, Bp)

    if method == "undrained_chart":
        if not undrained:
            raise ValueError("undrained_chart applies to phi = 0 only")
        nc = 5.0 * (1.0 + 0.2 * min(Df / B, 2.5)) * (1.0 + 0.2 * BL)
        qu = c * nc + q
        return BearingResult(method, nc, 1.0, 0.0, 1, 1, 1, 1, 1, 1, 1, 1, 1, Bp, Lp, Ap,
                             q, gam, qu, qu * Ap, {"c": c * nc, "q": q, "g": 0.0})

    nc, nq, ng = N_override if N_override is not None else factors(method, phi)
    tanp = math.tan(p)
    H = math.hypot(loads.HB, loads.HL)
    V = loads.V
    sc = sq = sg = dc = dq = dg = ic = iq = ig = 1.0

    if method == "classic":
        if footing.shape == "circle":
            sc, sg = 1.3, 0.6
        elif not strip:
            sc, sg = 1.0 + 0.3 * BL, 1.0 - 0.2 * BL  # square: 1.3, 0.8
        # The classic method has no depth / inclination factors.

    elif method == "general_a":
        Kp = math.tan(math.pi / 4 + p / 2) ** 2
        sc = 1.0 + 0.2 * Kp * BL
        dc = 1.0 + 0.2 * math.sqrt(Kp) * Df / B
        if phi > 10.0:
            sq = sg = 1.0 + 0.1 * Kp * BL
            dq = dg = 1.0 + 0.1 * math.sqrt(Kp) * Df / B
        theta = math.degrees(math.atan2(H, V))
        ic = iq = (1.0 - theta / 90.0) ** 2
        ig = (1.0 - theta / phi) ** 2 if phi > 0 and theta < phi else (0.0 if phi > 0 else 1.0)

    elif method in ("general_b", "general_c"):
        k = _k_depth(Df, B)
        if undrained:
            # general_b: sc' = 0.2 B'/L' (additive form); general_c: sc = 1 + (Nq/Nc) B/L, Nq = 1
            sc = 1.0 + (0.2 * BL if method == "general_b" else BL / nc)
            dc = 1.0 + 0.4 * k
        else:
            sc = 1.0 + (nq / nc) * BL
            sq = 1.0 + BL * (math.sin(p) if method == "general_b" else tanp)
            sg = max(1.0 - 0.4 * BL, 0.6)
            dq = 1.0 + 2.0 * tanp * (1.0 - math.sin(p)) ** 2 * k
            dc = dq - (1.0 - dq) / (nc * tanp) if method == "general_c" else 1.0 + 0.4 * k
        if H > 0:
            if method == "general_b":
                a1, a2 = incl_alpha
                if undrained:
                    ic = 1.0 - (0.5 - 0.5 * math.sqrt(max(1.0 - H / (Ap * c), 0.0)))
                else:
                    base = V + Ap * c / tanp
                    iq = max(1.0 - 0.5 * H / base, 0.0) ** a1
                    ig = max(1.0 - 0.7 * H / base, 0.0) ** a2
                    ic = iq - (1.0 - iq) / (nq - 1.0)
            else:
                ic, iq, ig = _inclination_general_c(H, V, loads, Ap, c, phi, nc, Bp, Lp, strip)

    elif method == "ec7":
        if undrained:
            # EN 1997-1 Annex D.3: R/A' = (pi+2) cu bc sc ic + q
            sc = 1.0 + 0.2 * BL
            if H > 0:
                ic = 0.5 * (1.0 + math.sqrt(max(1.0 - H / (Ap * c), 0.0)))
        else:
            if footing.shape in ("square", "circle"):
                sq, sg = 1.0 + math.sin(p), 0.7
            elif not strip:
                sq, sg = 1.0 + BL * math.sin(p), 1.0 - 0.3 * BL
            sc = (sq * nq - 1.0) / (nq - 1.0)
            if H > 0:
                ic, iq, ig = _inclination_general_c(H, V, loads, Ap, c, phi, nc, Bp, Lp, strip)

    if undrained and method == "general_b":
        # general_b phi = 0 additive form: 5.14 cu (1 + sc' + dc' - ic')
        tc = c * nc * (sc + dc + ic - 2.0)
    else:
        tc = c * nc * sc * dc * ic
    tq = q * nq * sq * dq * iq
    tg = 0.5 * gam * Bp * ng * sg * dg * ig
    if undrained and method in ("general_b", "ec7"):
        tq = q  # Nq = 1 and no modifiers on q in the phi = 0 form
    qu = tc + tq + tg
    return BearingResult(method, nc, nq, ng, sc, sq, sg, dc, dq, dg, ic, iq, ig,
                         Bp, Lp, Ap, q, gam, qu, qu * Ap, {"c": tc, "q": tq, "g": tg})


def _inclination_general_c(H, V, loads, Ap, c, phi, nc, Bp, Lp, strip):
    """general_c / EC7 inclination factors (load inclination in direction theta)."""
    if strip:
        m = 2.0
    else:
        mB = (2.0 + Bp / Lp) / (1.0 + Bp / Lp)
        mL = (2.0 + Lp / Bp) / (1.0 + Lp / Bp)
        th = math.atan2(abs(loads.HB), abs(loads.HL))  # angle from the L axis
        m = mL * math.cos(th) ** 2 + mB * math.sin(th) ** 2
    if phi < 1e-9:
        return 1.0 - m * H / (Ap * c * nc), 1.0, 1.0
    tanp = math.tan(math.radians(phi))
    base = max(1.0 - H / (V + Ap * c / tanp), 0.0)
    iq = base ** m
    ig = base ** (m + 1.0)
    ic = iq - (1.0 - iq) / (nc * tanp)
    return ic, iq, ig


def allowable(result: BearingResult, FS: float = 3.0, net: bool = False) -> float:
    """Allowable bearing pressure (gross, or net of the overburden if ``net``)."""
    if net:
        return (result.qu - result.q) / FS
    return result.qu / FS


def compare_methods(soil: Soil, footing: Footing, loads: Optional[Loads] = None,
                    water_depth: Optional[float] = None):
    """Run all applicable methods and return {method: BearingResult}."""
    out = {}
    for m in METHODS:
        if m == "undrained_chart" and soil.phi > 0:
            continue
        out[m] = bearing_capacity(soil, footing, m, loads, water_depth)
    return out
