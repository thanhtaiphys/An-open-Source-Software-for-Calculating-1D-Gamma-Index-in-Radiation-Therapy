# Scientific Audit & Archival Parity Report (`gamma1d-rt` v2.0.0)

## 1. Archival Preservation of Published 2023 MATLAB Code

All original files accompanying Duong (2023), *Journal of King Saud University - Science* 35(10), 102937 (DOI: `10.1016/j.jksus.2023.102937`) are preserved **100% byte-identical** to baseline commit `9d7a6e8`:

- `gamma_analysis.m` and `gamma_analysis.fig` (MATLAB GUIDE GUI)
- `func_gamma_index.m` and `fit_data.m`
- Sample datasets: `15-tn.txt` (measured depth-dose profile, 299 points) and `125MV_02cm.3ddose` (EGSnrc/DOSXYZnrc 3D dose file, `3 × 31 × 97` voxels)

## 2. Scientific Comparison: Archival MATLAB (`legacy_jksus2023`) vs. Rigorous Full-Search (`low1998_tg218`)

Inspecting `func_gamma_index.m` identified four well-defined methodological differences between the published 2023 fixed-window MATLAB implementation and the standard Low et al. (1998) / AAPM TG-218 formalism:

| Aspect | Archival `legacy_jksus2023` (`func_gamma_index.m`) | Recommended `low1998_tg218` (`compute_gamma_1d_low1998`) |
| --- | --- | --- |
| **Search neighborhood** | 5-point fixed index window (`i-2 .. i+2`) assuming `1 mm` grid step (`0, 1, 2 mm`) | Exhaustive physical-coordinate search across all reference points in mm (`coord_unit="cm"` or `"mm"`) |
| **Pass criterion** | Strict `gamma < 1.0` | Standard `gamma <= 1.0` (Low et al. 1998; AAPM TG-218) |
| **Low-dose cutoff** | None (excludes 2 boundary indices at each end) | Configurable `dose_threshold_pct` (default `10%` of reference $D_{\max}$) |
| **Normalization** | Both curves independently normalized to `100%` of own max | Explicit `global` (AAPM TG-218 default) or `local` normalization |

Both modes are exposed transparently in `gamma1d` so users can reproduce exact 2023 MATLAB outputs (`--mode legacy_jksus2023`) or run modern AAPM TG-218–aligned 1D gamma evaluations (`--mode low1998_tg218`, default).

## 3. References

1. Duong TT. *An open-source software for calculating 1D gamma index in radiation therapy*. *Journal of King Saud University - Science*. 2023;35(10):102937. DOI: `10.1016/j.jksus.2023.102937`.
2. Low DA, Harms WB, Mutic S, Purdy JA. *A technique for the quantitative evaluation of dose distributions*. *Medical Physics*. 1998;25(5):656–661.
3. Miften M, et al. *Tolerance limits and methodologies for IMRT measurement-based verification QA: Recommendations of AAPM Task Group No. 218*. *Medical Physics*. 2018;45(4):e53–e83.
