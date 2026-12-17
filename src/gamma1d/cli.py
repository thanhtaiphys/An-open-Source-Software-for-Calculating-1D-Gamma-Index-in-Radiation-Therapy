"""Command-line interface for 1D Gamma Index verification."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

from gamma1d.gamma import (
    compute_gamma_1d_legacy_jksus2023,
    compute_gamma_1d_low1998,
    interpolate_profile,
)
from gamma1d.io import load_measured_profile, load_pdd_from_3ddose
from gamma1d.plotting import plot_gamma_1d


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Compute 1D Gamma Index between a measured profile and an EGSnrc .3ddose PDD or profile."
    )
    parser.add_argument("--measured", type=Path, required=True, help="Measured 2-column profile (.txt).")
    parser.add_argument("--threeddose", type=Path, default=None, help="EGSnrc/DOSXYZnrc .3ddose file.")
    parser.add_argument("--evaluated", type=Path, default=None, help="Alternative 2-column evaluated profile (.txt).")
    parser.add_argument(
        "--mode",
        choices=("low1998_tg218", "legacy_jksus2023"),
        default="low1998_tg218",
        help="Gamma evaluation mode (default: low1998_tg218).",
    )
    parser.add_argument("--dta", type=float, default=3.0, help="Distance-to-agreement criterion in mm.")
    parser.add_argument("--dd", type=float, default=3.0, help="Dose-difference criterion in percent.")
    parser.add_argument(
        "--threshold",
        type=float,
        default=10.0,
        help="Low-dose threshold (% of reference Dmax, low1998_tg218 mode).",
    )
    parser.add_argument(
        "--normalization",
        choices=("global", "local"),
        default="global",
        help="Dose normalization mode for low1998_tg218.",
    )
    parser.add_argument("--plot", type=Path, default=None, help="Optional 300 DPI PNG output path.")
    parser.add_argument("--json", action="store_true", help="Emit JSON summary to stdout.")
    args = parser.parse_args(argv)

    if (args.threeddose is None) == (args.evaluated is None):
        parser.error("Provide exactly one of --threeddose or --evaluated")

    z_ref, d_ref = load_measured_profile(args.measured)
    if args.threeddose is not None:
        z_eval, d_eval = load_pdd_from_3ddose(args.threeddose)
    else:
        z_eval, d_eval = load_measured_profile(args.evaluated)

    # Normalize reference to 100% of maximum for direct PDD comparison
    d_ref_norm = 100.0 * d_ref / float(np.max(d_ref))
    d_eval_norm = 100.0 * d_eval / float(np.max(d_eval))

    if args.mode == "legacy_jksus2023":
        z_lo = max(float(np.min(z_ref)), float(np.min(z_eval)))
        z_hi = min(float(np.max(z_ref)), float(np.max(z_eval)))
        z_grid, ref_i = interpolate_profile(z_ref, d_ref_norm, z_lo, 0.1, z_hi)
        _, eval_i = interpolate_profile(z_eval, d_eval_norm, z_lo, 0.1, z_hi)
        res = compute_gamma_1d_legacy_jksus2023(
            z_grid, ref_i, z_grid, eval_i, dta_mm=args.dta, dd_pct=args.dd
        )
        plot_zr, plot_dr, plot_ze, plot_de = z_grid, ref_i, z_grid, eval_i
    else:
        res = compute_gamma_1d_low1998(
            z_ref,
            d_ref_norm,
            z_eval,
            d_eval_norm,
            dta_mm=args.dta,
            dd_pct=args.dd,
            dose_threshold_pct=args.threshold,
            normalization=args.normalization,
            coord_unit="cm",
        )
        plot_zr, plot_dr, plot_ze, plot_de = z_ref, d_ref_norm, z_eval, d_eval_norm

    if args.plot is not None:
        plot_gamma_1d(plot_zr, plot_dr, plot_ze, plot_de, res, args.plot)

    summary = {
        "mode": res.mode,
        "dta_mm": res.dta_mm,
        "dd_pct": res.dd_pct,
        "dose_threshold_pct": res.dose_threshold_pct,
        "normalization": res.normalization,
        "evaluated_points": int(np.sum(res.evaluated_mask)),
        "pass_rate_pct": round(res.pass_rate_pct, 4),
        "mean_gamma": round(res.mean_gamma, 4),
        "max_gamma": round(res.max_gamma, 4),
    }
    if args.json:
        print(json.dumps(summary, indent=2))
    else:
        print(
            f"[{res.mode}] {res.dd_pct:.1f}%/{res.dta_mm:.1f}mm ({res.normalization}): "
            f"Pass Rate = {res.pass_rate_pct:.2f}% | "
            f"Mean gamma = {res.mean_gamma:.4f} | Max gamma = {res.max_gamma:.4f} "
            f"(N = {summary['evaluated_points']})"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
