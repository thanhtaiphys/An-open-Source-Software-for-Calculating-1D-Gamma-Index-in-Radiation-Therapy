"""Open-source 1D Gamma Index toolkit for radiotherapy dose verification."""

from gamma1d.gamma import (
    Gamma1DResult,
    compute_gamma_1d_legacy_jksus2023,
    compute_gamma_1d_low1998,
    interpolate_profile,
)
from gamma1d.io import load_measured_profile, load_pdd_from_3ddose

__all__ = [
    "Gamma1DResult",
    "compute_gamma_1d_legacy_jksus2023",
    "compute_gamma_1d_low1998",
    "interpolate_profile",
    "load_measured_profile",
    "load_pdd_from_3ddose",
]
__version__ = "2.0.0"
