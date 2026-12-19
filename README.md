# Open-Source Software for Calculating 1D Gamma Index in Radiation Therapy

[![PyPI](https://img.shields.io/pypi/v/gamma1d-rt.svg)](https://pypi.org/project/gamma1d-rt/)
[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/thanhtaiphys/An-open-Source-Software-for-Calculating-1D-Gamma-Index-in-Radiation-Therapy/blob/main/notebooks/quickstart_colab.ipynb)
[![CI](https://github.com/thanhtaiphys/An-open-Source-Software-for-Calculating-1D-Gamma-Index-in-Radiation-Therapy/actions/workflows/ci.yml/badge.svg)](https://github.com/thanhtaiphys/An-open-Source-Software-for-Calculating-1D-Gamma-Index-in-Radiation-Therapy/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Zenodo](https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.25294541-1682D4)](https://doi.org/10.5281/zenodo.25294541)
[![DOI](https://img.shields.io/badge/DOI-10.1016%2Fj.jksus.2023.102937-0f766e)](https://doi.org/10.1016/j.jksus.2023.102937)

Open-source **MATLAB archival GUI** and **modern vectorized Python companion package (`gamma1d-rt`)** for 1D Gamma Index verification between measured beam profiles and Monte Carlo (`EGSnrc`/`DOSXYZnrc` `.3ddose`) or TPS calculations in external-beam radiation therapy.

---

## Key Capabilities

1. **Archival MATLAB GUIDE Application (100% Preserved from 2023 Publication):**
   - `gamma_analysis.m` & `gamma_analysis.fig`: Interactive MATLAB GUI for PDD and off-axis profile (OCR) 1D gamma verification.
   - `func_gamma_index.m` & `fit_data.m`: Original 1D gamma index and piecewise linear interpolation routines.
   - Bundled sample datasets: `15-tn.txt` (measured depth-dose profile) and `125MV_02cm.3ddose` (EGSnrc `.3ddose` file).
2. **Modern Python Companion Package (`gamma1d-rt` v2.0.0):**
   - **`low1998_tg218` (default):** Vectorized full-search 1D Gamma Index (Low et al., *Med Phys* 1998; AAPM TG-218) using true physical coordinate distances in millimeters, configurable low-dose threshold (`10%` of $D_{\max}$), `global` or `local` normalization, and `gamma <= 1.0` pass criterion.
   - **`legacy_jksus2023`:** Exact numerical reproduction of the archival 2023 MATLAB `func_gamma_index.m` (5-point fixed-step window, strict `gamma < 1.0`).
   - Built-in multi-line `.3ddose` central-axis PDD reader and 300 DPI colorblind-safe Matplotlib plotting.

See [`docs/SCIENTIFIC_AUDIT_AND_BENCHMARK.md`](docs/SCIENTIFIC_AUDIT_AND_BENCHMARK.md) for the full methodological comparison.

---

## Quick Start (Python 3.10+)

Install directly from [PyPI](https://pypi.org/project/gamma1d-rt/):

```bash
pip install gamma1d-rt
```

Or install from source for development:

```bash
pip install -e ".[dev]"

# Standard AAPM TG-218 / Low (1998) 1D Gamma evaluation (3%/3mm, 10% cutoff)
gamma1d-eval --measured 15-tn.txt --threeddose 125MV_02cm.3ddose --dta 3.0 --dd 3.0 --plot gamma1d_pdd.png

# Archival 2023 MATLAB parity mode
gamma1d-eval --measured 15-tn.txt --threeddose 125MV_02cm.3ddose --mode legacy_jksus2023 --json

# Run lint & analytical/regression test suite
ruff check src tests
pytest -W error -v
```

---

## Citation

If you use this software in research or teaching, please cite [`CITATION.cff`](CITATION.cff) or the published paper:

> Duong TT. *An open-source software for calculating 1D gamma index in radiation therapy*. *Journal of King Saud University - Science*. 2023;35(10):102937. DOI: [`10.1016/j.jksus.2023.102937`](https://doi.org/10.1016/j.jksus.2023.102937).

## Disclaimer & License

Provided strictly for research and educational verification. Not cleared as a clinical medical device. Released under the [MIT License](LICENSE).

<!-- canonical-academic-profile-start -->
---

### Author & Canonical Academic Reference

Accompanying software for *An open-source software for calculating 1D gamma index in radiation therapy*, **J. King Saud Univ. - Science** 35(10), 102937 (2023), DOI: [`10.1016/j.jksus.2023.102937`](https://doi.org/10.1016/j.jksus.2023.102937) · [Interactive Gamma Lab](https://thanhtaiduong.com/research/#lab-gamma).

- **Author:** Thanh-Tai Duong, Ph.D. (Thanh Tai Duong · TS. Dương Thanh Tài)
- **Official Website:** [https://thanhtaiduong.com/](https://thanhtaiduong.com/)
- **Publications (69 Records):** [https://thanhtaiduong.com/publications/](https://thanhtaiduong.com/publications/)
- **ORCID:** [0000-0001-7276-8105](https://orcid.org/0000-0001-7276-8105) · **Google Scholar:** [Profile](https://scholar.google.com/citations?hl=en&user=D_fwrx4AAAAJ) · **Web of Science:** [U-9445-2018](https://www.webofscience.com/wos/author/record/U-9445-2018)
<!-- canonical-academic-profile-end -->
