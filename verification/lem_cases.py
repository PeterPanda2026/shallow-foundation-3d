"""Verification of the LEM module against published tables, a textbook example and
exact limiting cases.

Each case returns a list of ``Check`` records (computed vs. reference with tolerance).
"""

from __future__ import annotations

import math
import os
import sys
from dataclasses import dataclass

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from shallow_foundation import lem  # noqa: E402
from shallow_foundation.analytical import strip_exact_factors  # noqa: E402


@dataclass
class Check:
    case: str
    quantity: str
    computed: float
    reference: float
    rel_tol: float
    source: str
    abs_tol: float = 0.0  # e.g. rounding of a printed table (0.005 for 2 decimals)
    info: bool = False  # informational comparison, not a pass/fail benchmark

    @property
    def rel_err(self) -> float:
        if self.reference == 0:
            return abs(self.computed)
        return (self.computed - self.reference) / abs(self.reference)

    @property
    def passed(self) -> bool:
        err = abs(self.computed - self.reference)
        return err <= max(self.rel_tol * abs(self.reference), self.abs_tol, 1e-12)


# --------------------------------------------------------------------------- tables
# general_c factors as tabulated in standard foundation-engineering textbooks
# (bearing-capacity factor table, Nc/Nq exact closed form, Ngamma = 2(Nq+1)tan phi)
TABLE_GENERAL_C = {
    0: (5.14, 1.00, 0.00),
    10: (8.35, 2.47, 1.22),
    20: (14.83, 6.40, 5.39),
    25: (20.72, 10.66, 10.88),
    30: (30.14, 18.40, 22.40),
    35: (46.12, 33.30, 48.03),
    40: (75.31, 64.20, 109.41),
}
# classic-method Nc, Nq (standard textbook table)
TABLE_CLASSIC = {0: (5.70, 1.00), 20: (17.69, 7.44), 25: (25.13, 12.72), 30: (37.16, 22.46),
                  40: (95.66, 81.27)}
# N_gamma of general_a and general_b (standard textbook tables)
NG_GENERAL_A = {10: 0.37, 20: 2.87, 30: 15.67, 40: 93.69}
NG_GENERAL_B = {20: 2.95, 30: 15.07, 40: 79.54}


def case_factor_tables():
    out = []
    for phi, (nc, nq, ng) in TABLE_GENERAL_C.items():
        c_nc, c_nq, c_ng = lem.factors("general_c", phi)
        src = "standard textbook table"
        out += [Check("L1 factor table", f"Nc(phi={phi})", c_nc, nc, 0.0, src, 0.006),
                Check("L1 factor table", f"Nq(phi={phi})", c_nq, nq, 0.0, src, 0.006),
                Check("L1 factor table", f"Ngamma general_c(phi={phi})", c_ng, ng, 0.0, src, 0.006)]
    for phi, (nc, nq) in TABLE_CLASSIC.items():
        c_nc, c_nq, _ = lem.factors("classic", phi)
        src = "standard textbook table"
        # The classic method's phi = 0 value 5.7 is 1.5 pi + 1 = 5.712 rounded to one decimal
        atol = 0.05 if phi == 0 else 0.005
        out += [Check("L1 factor table", f"Nc classic(phi={phi})", c_nc, nc, 0.0, src, atol),
                Check("L1 factor table", f"Nq classic(phi={phi})", c_nq, nq, 0.0, src, 0.006)]
    for phi, ng in NG_GENERAL_A.items():
        out.append(Check("L1 factor table", f"Ngamma general_a(phi={phi})", lem.factors("general_a", phi)[2],
                         ng, 0.0, "standard textbook table", 0.006))
    for phi, ng in NG_GENERAL_B.items():
        out.append(Check("L1 factor table", f"Ngamma general_b(phi={phi})", lem.factors("general_b", phi)[2],
                         ng, 0.0, "standard textbook table", 0.006))
    # exact (weightless) closed-form factors
    for phi in (0, 20, 30):
        nc, nq = strip_exact_factors(phi)
        out.append(Check("L1 factor table", f"Nc vs exact closed form (phi={phi})",
                         lem.factors("ec7", phi)[0], nc, 1e-12, "exact closed form"))
    return out


def case_textbook_example():
    """Standard foundation-engineering textbook (classic method, square footing worked example):
    B = 2 m square, Df = 1.5 m, c' = 20 kPa, phi' = 25 deg, gamma = 16.5 kN/m^3.
    Textbook: Nc = 25.13, Nq = 12.72, Ngamma = 8.34 (tabulated values),
    q_u = 1.3 c Nc + q Nq + 0.4 gamma B Ngamma = 1078.29 kPa, Q_all (FS = 3) = 1438 kN."""
    soil = lem.Soil(c=20.0, phi=25.0, gamma=16.5)
    ftg = lem.Footing(B=2.0, Df=1.5, shape="square")
    src = "textbook square-footing worked example"
    r_tab = lem.bearing_capacity(soil, ftg, "classic", N_override=(25.13, 12.72, 8.34))
    r_own = lem.bearing_capacity(soil, ftg, "classic")
    return [
        Check("L2 textbook worked example", "Nc (computed)", r_own.Nc, 25.13, 0.0, src, 0.006),
        Check("L2 textbook worked example", "Nq (computed)", r_own.Nq, 12.72, 0.0, src, 0.006),
        Check("L2 textbook worked example", "q_u with textbook factors [kPa]", r_tab.qu, 1078.29, 0.0, src, 0.01),
        Check("L2 textbook worked example", "Q_all = q_u A / 3 [kN]", lem.allowable(r_tab, 3.0) * ftg.area, 1438.0,
              0.0, src, 0.5),
        Check("L2 textbook worked example", "q_u with closed-form N_gamma fit [kPa]", r_own.qu, 1078.29, 0.02,
              src + " (N_gamma from closed-form fit, 2% tolerance)"),
    ]


def case_undrained_limits():
    cu = 50.0
    clay = lem.Soil(c=cu, phi=0.0, gamma=18.0)
    strip = lem.Footing(B=2.0, shape="strip")
    square = lem.Footing(B=2.0, shape="square")
    deep_strip = lem.Footing(B=1.0, Df=3.0, shape="strip")
    out = []
    for m in ("general_a", "general_b", "general_c", "ec7"):
        out.append(Check("L3 undrained limits", f"strip Nc = q_u/c_u ({m})",
                         lem.bearing_capacity(clay, strip, m).qu / cu, 2 + math.pi, 1e-9,
                         "exact plasticity solution: Nc = 2 + pi"))
    out += [
        Check("L3 undrained limits", "square surface Nc (undrained_chart)",
              lem.bearing_capacity(clay, square, "undrained_chart").qu / cu, 6.0, 1e-9, "empirical undrained chart value"),
        Check("L3 undrained limits", "strip D/B >= 2.5 Nc (undrained_chart)",
              (lem.bearing_capacity(clay, deep_strip, "undrained_chart").qu - 18.0 * 3.0) / cu, 7.5, 1e-9,
              "empirical undrained chart: Nc,max = 7.5 (strip)"),
        Check("L3 undrained limits", "square surface (pi+2) sc, EC7",
              lem.bearing_capacity(clay, square, "ec7").qu / cu, (2 + math.pi) * 1.2, 1e-9,
              "EN 1997-1 Annex D.3: sc = 1.2"),
        Check("L3 undrained limits", "square surface Nc sc (general_c)",
              lem.bearing_capacity(clay, square, "general_c").qu / cu, (2 + math.pi) + 1.0, 1e-9,
              "shape factor sc = 1 + Nq/Nc B/L -> 5.14 + 1"),
        Check("L3 undrained limits", "square surface Nc sc (general_a)",
              lem.bearing_capacity(clay, square, "general_a").qu / cu, (2 + math.pi) * 1.2, 1e-9,
              "shape factor sc = 1 + 0.2 Kp B/L = 1.2"),
    ]
    return out


def case_effective_area_and_water():
    """Effective-area method and water-table corrections."""
    soil = lem.Soil(c=0.0, phi=30.0, gamma=18.0, gamma_sat=20.0)
    ftg = lem.Footing(B=2.0, L=3.0, Df=1.0, shape="rectangle")
    loads = lem.Loads(V=1000.0, MB=100.0, ML=150.0)  # e_B = 0.1, e_L = 0.15
    r = lem.bearing_capacity(soil, ftg, "ec7", loads)
    out = [
        Check("L4 eccentricity / water", "B' = B - 2 e_B", r.B_eff, 1.8, 1e-12, "effective-area method"),
        Check("L4 eccentricity / water", "L' = L - 2 e_L", r.L_eff, 2.7, 1e-12, "effective-area method"),
    ]
    # water table at the surface: q = gamma' Df, N_gamma term uses gamma'
    r_w = lem.bearing_capacity(soil, ftg, "ec7", water_depth=0.0)
    out.append(Check("L4 eccentricity / water", "q with water at surface [kPa]", r_w.q, (20.0 - 9.81) * 1.0,
                     1e-12, "textbook water-table case I"))
    # water table deeper than Df + B: no effect
    r_d = lem.bearing_capacity(soil, ftg, "ec7", water_depth=5.0)
    r_0 = lem.bearing_capacity(soil, ftg, "ec7")
    out.append(Check("L4 eccentricity / water", "deep water table: q_u unchanged", r_d.qu, r_0.qu, 1e-12,
                     "textbook water-table case III"))
    # EC7 drained square: sc, sq, sgamma
    sq = lem.bearing_capacity(lem.Soil(c=10.0, phi=30.0, gamma=18.0), lem.Footing(B=2.0, shape="square"), "ec7")
    out += [Check("L4 eccentricity / water", "EC7 square sq = 1 + sin phi", sq.sq, 1.5, 1e-12, "EN 1997-1 D.4"),
            Check("L4 eccentricity / water", "EC7 square sgamma", sq.sg, 0.7, 1e-12, "EN 1997-1 D.4"),
            Check("L4 eccentricity / water", "EC7 Ngamma = 2(Nq-1)tan phi (phi=30)", sq.Ng, 20.09, 0.0,
                  "EN 1997-1 D.4", 0.005)]
    return out


ALL_CASES = [case_factor_tables, case_textbook_example, case_undrained_limits, case_effective_area_and_water]


def run_all():
    checks = []
    for c in ALL_CASES:
        checks += c()
    return checks


if __name__ == "__main__":
    for ch in run_all():
        print(f"{'PASS' if ch.passed else 'FAIL'}  {ch.case:28s} {ch.quantity:45s} "
              f"{ch.computed:12.4f} {ch.reference:12.4f} {100 * ch.rel_err:+8.3f}%")
