"""Publication-quality 300 DPI colorblind-safe plotting for 1D Gamma verification."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from gamma1d.gamma import Gamma1DResult


def plot_gamma_1d(
    z_ref: np.ndarray,
    dose_ref: np.ndarray,
    z_eval: np.ndarray,
    dose_eval: np.ndarray,
    result: Gamma1DResult,
    output_path: str | Path,
    *,
    coord_label: str = "Depth (cm)",
) -> Path:
    """Save a 2-panel 300 DPI dose comparison and 1D Gamma Index figure."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(7.2, 5.8), sharex=True, height_ratios=[2.0, 1.2], layout="constrained"
    )

    ax1.plot(z_ref, dose_ref, color="#0072B2", linewidth=1.8, label="Reference (Measured)")
    ax1.plot(
        z_eval,
        dose_eval,
        color="#D55E00",
        linestyle="--",
        linewidth=1.6,
        label="Evaluated (Monte Carlo / TPS)",
    )
    ax1.set_ylabel("Relative Dose (%)")
    ax1.set_title(
        f"1D Gamma Verification ({result.dd_pct:.1f}% / {result.dta_mm:.1f} mm, {result.mode})"
        f" — Pass Rate: {result.pass_rate_pct:.2f}%"
    )
    ax1.grid(True, linestyle=":", alpha=0.5)
    ax1.legend(frameon=False)

    valid_z = result.positions[result.evaluated_mask]
    valid_g = result.gamma[result.evaluated_mask]
    ax2.plot(valid_z, valid_g, color="#009E73", linewidth=1.4, label="Gamma Index")
    ax2.axhline(1.0, color="#CC79A7", linestyle="--", linewidth=1.3, label="Pass Limit (gamma = 1)")
    ax2.set_xlabel(coord_label)
    ax2.set_ylabel("Gamma Index")
    ax2.set_ylim(bottom=0.0, top=max(1.5, float(np.nanmax(valid_g)) * 1.15))
    ax2.grid(True, linestyle=":", alpha=0.5)
    ax2.legend(frameon=False, loc="upper right")

    fig.savefig(
        out,
        dpi=300,
        metadata={
            "Author": "Thanh Tai Duong",
            "Title": "1D Gamma Index Radiotherapy Dose Verification",
            "Software": "gamma1d-rt",
        },
    )
    plt.close(fig)
    return out
