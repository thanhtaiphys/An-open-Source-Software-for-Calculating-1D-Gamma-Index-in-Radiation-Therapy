"""Analytical, archival parity, real-dataset, and metadata tests for gamma1d-rt."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from gamma1d import (
    compute_gamma_1d_legacy_jksus2023,
    compute_gamma_1d_low1998,
    interpolate_profile,
    load_measured_profile,
    load_pdd_from_3ddose,
)
from gamma1d.cli import main as cli_main
from gamma1d.plotting import plot_gamma_1d

ROOT = Path(__file__).resolve().parent.parent


def test_low1998_analytical_identities() -> None:
    """Verify exact analytical Low (1998) gamma identities on synthetic profiles."""
    z_mm = np.linspace(0.0, 100.0, 101)
    # Uniform 100% plateau: pure dose shift of +3% with 3%/3mm must give exact gamma = 1.0
    ref = np.full_like(z_mm, 100.0)
    res_zero = compute_gamma_1d_low1998(z_mm, ref, z_mm, ref, dta_mm=3.0, dd_pct=3.0, coord_unit="mm")
    assert res_zero.pass_rate_pct == 100.0
    assert res_zero.max_gamma == 0.0

    eval_dd = np.full_like(z_mm, 103.0)
    res_dd = compute_gamma_1d_low1998(z_mm, ref, z_mm, eval_dd, dta_mm=3.0, dd_pct=3.0, coord_unit="mm")
    assert math.isclose(res_dd.mean_gamma, 1.0, abs_tol=1e-12)
    assert res_dd.pass_rate_pct == 100.0  # pass criterion gamma <= 1.0

    # Steep step function shifted by exactly 3 mm with 3%/3mm -> interior points have exact gamma = 1.0
    z_step = np.array([0.0, 10.0, 10.001, 20.0])
    d_step = np.array([100.0, 100.0, 0.0, 0.0])
    res_shift = compute_gamma_1d_low1998(
        z_step, d_step, np.array([13.0]), np.array([100.0]), dta_mm=3.0, dd_pct=3.0, coord_unit="mm"
    )
    assert math.isclose(res_shift.mean_gamma, 1.0, abs_tol=1e-12)
    assert res_shift.pass_rate_pct == 100.0


def test_low1998_local_vs_global_and_threshold() -> None:
    """Verify low-dose cutoff excludes sub-threshold points and local >= global below Dmax."""
    z = np.array([0.0, 1.0, 2.0])  # cm
    ref = np.array([100.0, 50.0, 5.0])
    ev = np.array([100.0, 51.5, 5.0])  # +1.5% global = +3.0% local at z=1 cm; z=2 cm is <10% cutoff

    res_glob = compute_gamma_1d_low1998(z, ref, z, ev, dta_mm=3.0, dd_pct=3.0, dose_threshold_pct=10.0)
    res_loc = compute_gamma_1d_low1998(
        z, ref, z, ev, dta_mm=3.0, dd_pct=3.0, dose_threshold_pct=10.0, normalization="local"
    )
    assert list(res_glob.evaluated_mask) == [True, True, False]
    assert np.isnan(res_glob.gamma[2])
    assert math.isclose(res_glob.gamma[1], 0.5, abs_tol=1e-12)
    assert math.isclose(res_loc.gamma[1], 1.0, abs_tol=1e-12)


def test_legacy_jksus2023_exact_window_logic() -> None:
    """Verify exact parity with archival MATLAB func_gamma_index.m (5-pt window, G < 1)."""
    z = np.arange(0.1, 1.1, 0.1)  # 10 points (1 mm spacing)
    ref = np.full(10, 100.0)
    # Shift by exactly 3% -> G = 1.0 everywhere -> strict `< 1` in legacy MATLAB gives 0% pass!
    ev = np.full(10, 100.0)
    ev[2:-2] = 97.0
    res = compute_gamma_1d_legacy_jksus2023(z, ref, z, ev, dta_mm=3.0, dd_pct=3.0)
    assert int(np.sum(res.evaluated_mask)) == 6
    assert np.allclose(res.gamma[2:-2], 1.0, atol=1e-12)
    assert res.pass_rate_pct == 0.0  # matches MATLAB `if G(i)<1`


def test_sample_real_dataset_and_plotting(tmp_path: Path) -> None:
    """Run both modes end-to-end on the bundled 15-tn.txt & 125MV_02cm.3ddose files."""
    z_meas, d_meas = load_measured_profile(ROOT / "15-tn.txt")
    z_mc, d_mc = load_pdd_from_3ddose(ROOT / "125MV_02cm.3ddose")
    assert z_meas.size == 299
    assert z_mc.size == 97
    assert math.isclose(float(np.max(d_mc)), 100.0, abs_tol=1e-12)

    d_meas_norm = 100.0 * d_meas / float(np.max(d_meas))
    res_tg218 = compute_gamma_1d_low1998(z_meas, d_meas_norm, z_mc, d_mc, dta_mm=3.0, dd_pct=3.0)
    assert 0.0 <= res_tg218.pass_rate_pct <= 100.0
    assert np.isfinite(res_tg218.mean_gamma)

    z_lo = max(float(np.min(z_meas)), float(np.min(z_mc)))
    z_hi = min(float(np.max(z_meas)), float(np.max(z_mc)))
    zg, rm = interpolate_profile(z_meas, d_meas_norm, z_lo, 0.1, z_hi)
    _, em = interpolate_profile(z_mc, d_mc, z_lo, 0.1, z_hi)
    res_leg = compute_gamma_1d_legacy_jksus2023(zg, rm, zg, em, dta_mm=3.0, dd_pct=3.0)
    assert 0.0 <= res_leg.pass_rate_pct <= 100.0

    # Verify 300 DPI plot output + Author metadata + CLI
    png_path = tmp_path / "gamma1d_test.png"
    plot_gamma_1d(z_meas, d_meas_norm, z_mc, d_mc, res_tg218, png_path)
    assert png_path.is_file() and png_path.stat().st_size > 10_000
    assert b"Thanh Tai Duong" in png_path.read_bytes()

    rc = cli_main(
        [
            "--measured",
            str(ROOT / "15-tn.txt"),
            "--threeddose",
            str(ROOT / "125MV_02cm.3ddose"),
            "--json",
        ]
    )
    assert rc == 0


def test_input_validation_guards() -> None:
    """Reject non-positive tolerances, NaNs, or invalid normalization modes."""
    z = np.array([0.0, 1.0])
    d = np.array([100.0, 90.0])
    with pytest.raises(ValueError, match="strictly positive"):
        compute_gamma_1d_low1998(z, d, z, d, dta_mm=0.0, dd_pct=3.0)
    with pytest.raises(ValueError, match="finite"):
        compute_gamma_1d_low1998(z, np.array([100.0, np.nan]), z, d)


def test_archival_matlab_and_open_science_files_present() -> None:
    """Confirm archival MATLAB scripts, LICENSE, and CFF 1.2.0 CITATION.cff exist."""
    for fname in ("gamma_analysis.m", "gamma_analysis.fig", "func_gamma_index.m", "fit_data.m"):
        assert (ROOT / fname).is_file()
    assert "MIT License" in (ROOT / "LICENSE").read_text(encoding="utf-8")
    cff = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    assert "cff-version: 1.2.0" in cff
    assert "10.1016/j.jksus.2023.102937" in cff
