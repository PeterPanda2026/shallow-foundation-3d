"""Run all LEM and FEM verification benchmarks and write results/verification_report.md
plus load-settlement plots.

    python run_verification.py            # full meshes (about 30-40 min on a laptop)
    python run_verification.py --quick    # coarser meshes (a few minutes)
    python run_verification.py --lem-only
"""

from __future__ import annotations

import datetime as dt
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from verification import fem_cases, lem_cases  # noqa: E402


def _table(checks):
    lines = ["| Case | Quantity | Computed | Reference | Error | Tol. | Result | Source |",
             "|---|---|---:|---:|---:|---:|:---:|---|"]
    for c in checks:
        err = f"{100 * c.rel_err:+.2f}%" if c.reference else f"{c.computed:.4f}"
        tol = "–" if c.info else (f"{100 * c.rel_tol:.1f}%" if c.rel_tol else f"±{c.abs_tol:g}")
        lines.append(f"| {c.case} | {c.quantity} | {c.computed:.4f} | {c.reference:.4f} | {err} | {tol} | "
                     f"{'info' if c.info else ('PASS' if c.passed else '**FAIL**')} | {c.source} |")
    return "\n".join(lines)


def _plot(curves, path):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return False
    fig, axes = plt.subplots(1, 3, figsize=(16, 4.2))
    from shallow_foundation.analytical import STRIP_NC, PUBLISHED_3D_NC, strip_exact_factors
    ax = axes[0]
    for k, (s, p) in curves.items():
        if k.startswith("strip"):
            ax.plot(s, p, label=k.replace("_", " "))
    ax.axhline(STRIP_NC, ls="--", c="k", lw=0.8, label="exact strip 2+π")
    ax.axhline(strip_exact_factors(20)[0], ls=":", c="k", lw=0.8, label="exact strip, φ=20°")
    ax.set(xlabel="settlement / B", ylabel="q / c", title="Plane-strain strip (3D slice)")
    ax.legend(fontsize=8)
    ax = axes[1]
    for k, (s, p) in curves.items():
        if k.startswith("square"):
            ax.plot(s, p, label=k.replace("_", " "))
    ax.axhline(PUBLISHED_3D_NC["square_rough_fe_2006"], ls="--", c="k", lw=0.8,
               label="published 3D FE (2006)")
    ax.axhspan(PUBLISHED_3D_NC["square_fela_2004_lower"], PUBLISHED_3D_NC["square_fela_2004_upper"],
               color="0.85", label="limit-analysis bounds (2004)")
    ax.set(xlabel="settlement / B", ylabel="q / c_u", title="Rough square footing, Tresca (3D)")
    ax.legend(fontsize=8)
    ax = axes[2]
    for k, (s, p) in curves.items():
        if k.startswith("2d_") and "mc20" not in k:
            ax.plot(s, p, label=k[3:].replace("_", " "))
    ax.axhline(STRIP_NC, ls="--", c="k", lw=0.8, label="exact strip 2+π")
    ax.axhline(PUBLISHED_3D_NC["circle_smooth_exact"], ls=":", c="C3", lw=0.8, label="exact circle, smooth")
    ax.axhline(PUBLISHED_3D_NC["circle_rough_exact"], ls="-.", c="C3", lw=0.8, label="exact circle, rough")
    ax.set(xlabel="settlement / B", ylabel="q / c_u", title="2D solver: strip and circle, Tresca")
    ax.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)
    return True


def main():
    quick = "--quick" in sys.argv
    lem_only = "--lem-only" in sys.argv
    os.makedirs(os.path.join(HERE, "results"), exist_ok=True)
    t0 = time.perf_counter()
    print("LEM verification ...")
    lem_checks = lem_cases.run_all()
    fem_checks = []
    if not lem_only:
        print(f"FEM verification ({'quick' if quick else 'full'} meshes) ...")
        fem_checks = fem_cases.run_all(quick)
    allc = [c for c in lem_checks + fem_checks if not c.info]
    npass = sum(c.passed for c in allc)
    report = [
        "# Verification report: 3D shallow foundation LEM + FEM",
        "",
        f"Generated {dt.datetime.now():%Y-%m-%d %H:%M}, mode = "
        f"{'lem-only' if lem_only else ('quick' if quick else 'full')}, "
        f"runtime {time.perf_counter() - t0:.0f} s.",
        "",
        f"**{npass} / {len(allc)} benchmark checks passed** (rows marked *info* are comparisons, "
        "not benchmarks).",
        "",
        "## LEM (limit equilibrium / bearing-capacity theory)",
        "",
        _table(lem_checks),
    ]
    if fem_checks:
        report += ["", "## FEM (3D elasto-plastic finite elements)", "", _table(fem_checks)]
        if _plot(fem_cases.CURVES, os.path.join(HERE, "results", "load_settlement.png")):
            report += ["", "![load-settlement curves](load_settlement.png)"]
    path = os.path.join(HERE, "results", "verification_report.md" if not quick else "verification_report_quick.md")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("\n".join(report) + "\n")
    print(f"{npass}/{len(allc)} checks passed -> {os.path.relpath(path)}")
    for c in allc:
        if not c.passed:
            print(f"  FAIL: {c.case} | {c.quantity}: {c.computed:.4f} vs {c.reference:.4f}")
    return 0 if npass == len(allc) else 1


if __name__ == "__main__":
    sys.exit(main())
