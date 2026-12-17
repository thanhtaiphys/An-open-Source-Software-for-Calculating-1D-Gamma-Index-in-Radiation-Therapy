"""Vectorized 1D Gamma Index algorithms: Low (1998)/AAPM TG-218 and archival JKSUS (2023)."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np


@dataclass(frozen=True)
class Gamma1DResult:
    """Structured result of a 1D Gamma Index evaluation."""

    mode: str
    positions: np.ndarray
    gamma: np.ndarray
    evaluated_mask: np.ndarray
    pass_rate_pct: float
    mean_gamma: float
    max_gamma: float
    dta_mm: float
    dd_pct: float
    dose_threshold_pct: float
    normalization: str


def interpolate_profile(
    z: np.ndarray,
    dose: np.ndarray,
    z_start: float,
    step: float,
    z_end: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Piecewise-linear interpolation matching MATLAB fit_data.m on [z_start, z_end]."""
    z_arr = np.asarray(z, dtype=np.float64)
    d_arr = np.asarray(dose, dtype=np.float64)
    if z_arr.ndim != 1 or d_arr.ndim != 1 or z_arr.size != d_arr.size:
        raise ValueError("z and dose must be 1D arrays of identical length")
    if step <= 0.0 or z_end < z_start:
        raise ValueError("step must be positive and z_end >= z_start")
    order = np.argsort(z_arr)
    z_sorted, d_sorted = z_arr[order], d_arr[order]
    n_steps = int(np.floor((z_end - z_start) / step + 1e-12)) + 1
    z_new = z_start + np.arange(n_steps, dtype=np.float64) * step
    z_new = z_new[z_new <= z_end + 1e-12]
    d_new = np.interp(z_new, z_sorted, d_sorted)
    return z_new, d_new


def compute_gamma_1d_low1998(
    z_ref: np.ndarray,
    dose_ref: np.ndarray,
    z_eval: np.ndarray,
    dose_eval: np.ndarray,
    *,
    dta_mm: float = 3.0,
    dd_pct: float = 3.0,
    dose_threshold_pct: float = 10.0,
    normalization: Literal["global", "local"] = "global",
    coord_unit: Literal["cm", "mm"] = "cm",
) -> Gamma1DResult:
    """Compute the full-search 1D Gamma Index (Low et al., Med Phys 1998; AAPM TG-218).

    Evaluates every point in ``(z_eval, dose_eval)`` above ``dose_threshold_pct`` of
    ``max(dose_ref)`` against all reference points ``(z_ref, dose_ref)`` using true
    physical distances in millimeters and pass criterion ``gamma <= 1.0``.
    """
    if dta_mm <= 0.0 or dd_pct <= 0.0:
        raise ValueError("dta_mm and dd_pct must be strictly positive")
    if not (0.0 <= dose_threshold_pct < 100.0):
        raise ValueError("dose_threshold_pct must be in [0, 100)")
    if normalization not in ("global", "local"):
        raise ValueError("normalization must be 'global' or 'local'")
    if coord_unit not in ("cm", "mm"):
        raise ValueError("coord_unit must be 'cm' or 'mm'")

    zr = np.asarray(z_ref, dtype=np.float64)
    dr = np.asarray(dose_ref, dtype=np.float64)
    ze = np.asarray(z_eval, dtype=np.float64)
    de = np.asarray(dose_eval, dtype=np.float64)
    if zr.ndim != 1 or dr.ndim != 1 or zr.size != dr.size or zr.size == 0:
        raise ValueError("z_ref and dose_ref must be non-empty 1D arrays of equal length")
    if ze.ndim != 1 or de.ndim != 1 or ze.size != de.size or ze.size == 0:
        raise ValueError("z_eval and dose_eval must be non-empty 1D arrays of equal length")
    if not (
        np.all(np.isfinite(zr))
        and np.all(np.isfinite(dr))
        and np.all(np.isfinite(ze))
        and np.all(np.isfinite(de))
    ):
        raise ValueError("Input coordinate and dose arrays must be finite")

    dmax_ref = float(np.max(dr))
    if dmax_ref <= 0.0:
        raise ValueError("Reference dose maximum must be strictly positive")

    scale_to_mm = 10.0 if coord_unit == "cm" else 1.0
    dz_mm = (ze[:, None] - zr[None, :]) * scale_to_mm
    dd_abs = de[:, None] - dr[None, :]

    if normalization == "global":
        dd_norm = (dd_pct / 100.0) * dmax_ref
        gamma_mat = np.sqrt((dz_mm / dta_mm) ** 2 + (dd_abs / dd_norm) ** 2)
    else:
        pos_ref = np.where(dr > 0.0, dr, np.nan)
        dd_norm_local = (dd_pct / 100.0) * pos_ref[None, :]
        gamma_mat = np.sqrt((dz_mm / dta_mm) ** 2 + (dd_abs / dd_norm_local) ** 2)

    gamma_all = np.nanmin(gamma_mat, axis=1)
    cutoff = (dose_threshold_pct / 100.0) * dmax_ref
    mask = de >= cutoff
    gamma_out = np.where(mask, gamma_all, np.nan)

    valid = gamma_out[mask]
    if valid.size == 0:
        raise ValueError("No evaluated points exceed dose_threshold_pct")

    pass_rate = float(np.mean(valid <= 1.0) * 100.0)
    return Gamma1DResult(
        mode="low1998_tg218",
        positions=ze,
        gamma=gamma_out,
        evaluated_mask=mask,
        pass_rate_pct=pass_rate,
        mean_gamma=float(np.mean(valid)),
        max_gamma=float(np.max(valid)),
        dta_mm=float(dta_mm),
        dd_pct=float(dd_pct),
        dose_threshold_pct=float(dose_threshold_pct),
        normalization=normalization,
    )


def compute_gamma_1d_legacy_jksus2023(
    z_measure: np.ndarray,
    dose_measure: np.ndarray,
    z_simulation: np.ndarray,
    dose_simulation: np.ndarray,
    *,
    dta_mm: float = 3.0,
    dd_pct: float = 3.0,
) -> Gamma1DResult:
    """Exact reproduction of the archival 2023 MATLAB ``func_gamma_index.m``.

    Preserves the published 5-point fixed-step window (``±0, ±1, ±2`` mm index offsets),
    independent 100%-of-maximum normalization of both curves, exclusion of 2 boundary
    indices at each end, and strict ``gamma < 1.0`` pass test.
    """
    if dta_mm <= 0.0 or dd_pct <= 0.0:
        raise ValueError("dta_mm and dd_pct must be strictly positive")

    zm = np.asarray(z_measure, dtype=np.float64)
    dm = np.asarray(dose_measure, dtype=np.float64)
    zs = np.asarray(z_simulation, dtype=np.float64)
    ds = np.asarray(dose_simulation, dtype=np.float64)
    if zm.size != zs.size or dm.size != ds.size or zm.size != dm.size:
        raise ValueError("Legacy mode requires pre-aligned 1D arrays of identical length")
    if zs.size < 5:
        raise ValueError("Legacy 5-point window requires at least 5 points")

    n_mes = dm * 100.0 / float(np.max(dm))
    n_cal = ds * 100.0 / float(np.max(ds))

    n = zs.size
    g = np.zeros(n, dtype=np.float64)
    mask = np.zeros(n, dtype=bool)
    passed = 0
    total = 0

    for i in range(2, n - 2):
        total += 1
        mask[i] = True
        vals = (
            np.hypot(1.0 / dta_mm, (n_cal[i] - n_mes[i + 1]) / dd_pct),
            np.hypot(1.0 / dta_mm, (n_cal[i] - n_mes[i - 1]) / dd_pct),
            np.hypot(0.0 / dta_mm, (n_cal[i] - n_mes[i]) / dd_pct),
            np.hypot(2.0 / dta_mm, (n_cal[i] - n_mes[i - 2]) / dd_pct),
            np.hypot(2.0 / dta_mm, (n_cal[i] - n_mes[i + 2]) / dd_pct),
        )
        g[i] = min(vals)
        if g[i] < 1.0:
            passed += 1

    valid = g[mask]
    return Gamma1DResult(
        mode="legacy_jksus2023",
        positions=zs,
        gamma=g,
        evaluated_mask=mask,
        pass_rate_pct=float(passed / total * 100.0),
        mean_gamma=float(np.mean(valid)),
        max_gamma=float(np.max(valid)),
        dta_mm=float(dta_mm),
        dd_pct=float(dd_pct),
        dose_threshold_pct=0.0,
        normalization="legacy_self_max",
    )
