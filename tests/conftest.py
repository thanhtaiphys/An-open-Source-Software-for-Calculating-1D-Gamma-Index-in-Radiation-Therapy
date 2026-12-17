"""Headless Matplotlib backend configuration for CI and local pytest runs."""

import matplotlib

matplotlib.use("Agg")
