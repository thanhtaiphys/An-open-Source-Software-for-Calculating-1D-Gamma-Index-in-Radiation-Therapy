"""Readers for 1D measured profiles and EGSnrc/DOSXYZnrc .3ddose central-axis PDDs."""

from __future__ import annotations

from pathlib import Path

import numpy as np


def load_measured_profile(path: str | Path) -> tuple[np.ndarray, np.ndarray]:
    """Load a 2-column whitespace-separated (position_cm, dose) measured profile."""
    arr = np.loadtxt(Path(path), dtype=np.float64)
    if arr.ndim != 2 or arr.shape[1] < 2:
        raise ValueError(f"Expected 2-column numeric profile in {path}, got shape {arr.shape}")
    pos = np.asarray(arr[:, 0], dtype=np.float64)
    dose = np.asarray(arr[:, 1], dtype=np.float64)
    if not (np.all(np.isfinite(pos)) and np.all(np.isfinite(dose))):
        raise ValueError(f"Non-finite values detected in {path}")
    return pos, dose


def load_pdd_from_3ddose(path: str | Path) -> tuple[np.ndarray, np.ndarray]:
    """Extract the central-axis percentage depth-dose (PDD) from an EGSnrc .3ddose file.

    Matches the coordinate center convention and Fortran-order voxel layout used in
    ``gamma_analysis.m`` (``reshape(Dose_Val, nx, ny, nz)``, central indices ``nx//2, ny//2``,
    negative doses clipped to zero, PDD normalized to 100% of maximum).
    """
    tokens = Path(path).read_text(encoding="latin-1").split()
    if len(tokens) < 6:
        raise ValueError(f"Malformed .3ddose file: {path}")

    nx, ny, nz = int(float(tokens[0])), int(float(tokens[1])), int(float(tokens[2]))
    if nx <= 0 or ny <= 0 or nz <= 0:
        raise ValueError(f"Invalid .3ddose dimensions: {(nx, ny, nz)}")

    idx = 3
    x_edges = np.asarray(tokens[idx : idx + nx + 1], dtype=np.float64)
    idx += nx + 1
    y_edges = np.asarray(tokens[idx : idx + ny + 1], dtype=np.float64)
    idx += ny + 1
    z_edges = np.asarray(tokens[idx : idx + nz + 1], dtype=np.float64)
    idx += nz + 1

    n_vox = nx * ny * nz
    if idx + n_vox > len(tokens):
        raise ValueError(f"Truncated .3ddose dose block in {path}")

    dose_flat = np.asarray(tokens[idx : idx + n_vox], dtype=np.float64)
    if not (
        np.all(np.isfinite(x_edges))
        and np.all(np.isfinite(y_edges))
        and np.all(np.isfinite(z_edges))
        and np.all(np.isfinite(dose_flat))
    ):
        raise ValueError(f"Non-finite values detected in {path}")

    dose_3d = dose_flat.reshape((nx, ny, nz), order="F")
    dose_3d = np.where(dose_3d < 0.0, 0.0, dose_3d)

    # MATLAB round(n/2) for 1-based indexing equals n//2 in 0-based indexing for odd n
    ix_c = int(np.floor(nx / 2.0 + 0.5)) - 1
    iy_c = int(np.floor(ny / 2.0 + 0.5)) - 1
    pdd_raw = dose_3d[ix_c, iy_c, :]
    dmax = float(np.max(pdd_raw))
    if dmax <= 0.0:
        raise ValueError(f"Central-axis PDD maximum is non-positive in {path}")

    z_centers = 0.5 * (z_edges[:-1] + z_edges[1:])
    pdd_pct = 100.0 * pdd_raw / dmax
    return z_centers, pdd_pct
