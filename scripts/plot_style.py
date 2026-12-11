"""Plot style shared by make_figures.py and make_phase_diagrams.py (the single source of colours and fonts).

RC                    rcParams applied by both scripts
REGION, HATCHES,      phase-diagram categories: fill colour, hatch drawn over the fill, legend name
HATCH_COLOR,
REGION_LABELS
LINE, SOLVER, REF,    one colour per entity in every figure; checked to stay distinguishable for red-green
NEUTRAL               colour-blind readers (do not swap in pure red and green)
STAR                  reference points: blue star with a black edge
ERROR_CMAP, MASKED    error maps: YlGnBu without its near-white end; masked cells grey
GRID, LEGEND, NOTE    keyword arguments for ax.grid, ax.legend and provenance notes (as the phase-diagram subtitle)
"""
from __future__ import annotations

from typing import TYPE_CHECKING, Any

import numpy as np
from matplotlib import colormaps
from matplotlib.colors import ListedColormap

if TYPE_CHECKING:
    from matplotlib.typing import RcKeyType

# figure.dpi is the value make_figures.py set for both scripts before this module existed (savefig.dpi sets the
# output resolution; figure.dpi only affects pixel-based layout such as inline contour labels).
RC: dict[RcKeyType, Any] = {
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 11, "axes.labelsize": 13, "axes.titlesize": 13,
    "legend.fontsize": 9, "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "figure.dpi": 150, "savefig.dpi": 200, "savefig.bbox": "tight", "hatch.linewidth": 0.7}

REGION = {"stable": "#78f078", "metastable": "#ffff66", "metastable-bound": "#ffff66", "unstable": "#ff7878",
          "non-perturbative": "#3c3c3c", "no-bounce": "#c8c8c8", "solver-failure": "#b000b0", "invalid-input": "#ffffff"}
HATCHES = {"metastable-bound": "////"}    # drawn over the category colour
HATCH_COLOR = "0.3"
REGION_LABELS = {"stable": "Stability", "metastable": "Meta-stability",
                 "metastable-bound": r"Meta-stability from the action bound $S\geq8\pi^2/(3|\lambda_{\min}|)$ (bounce "
                                     r"not resolved)",
                 "unstable": "Instability", "non-perturbative": "Non-perturbative",
                 "no-bounce": r"Planck-scale dominated (no finite bounce, $\lambda_{\min}$ at $M_{\rm Pl}$)",
                 "solver-failure": "Unresolved (solver failure)", "invalid-input": r"Invalid input ($y_t(M_t)\leq0$)"}

# Numerical reference (S_num, M4, numerical bounce) in black; analytical estimates in their own colours.
LINE = {"S_num": "k", "S_FL": "#0b2a9e", "S_E1": "#b07a00", "S_curv": "#008a5e", "S_CGM": "#b8322a",
        "S_CGM2": "#c020a0"}
SOLVER = {"M0": "#7f7f7f", "M1": "#c020a0", "M2": "#008a5e", "M3": "#b07a00", "M4": "k"}
REF = "#1f3cff"           # SM lines and reference points
NEUTRAL = "#7f7f7f"
NEGATIVE_LAMBDA = "#ff7878"   # shading where lambda < 0
ACTION_CONTOUR = "#0b2a9e"    # contours of constant bounce action in the phase diagrams
STAR: dict[str, Any] = dict(marker="*", mfc=REF, mec="k", mew=0.8, ls="none")
SIGMA_FILL: dict[int, tuple[str, float]] = {1: ("0.20", 0.60), 2: ("0.45", 0.40)}   # measured-mass regions

MASKED = "#c8c8c8"
ERROR_CMAP = ListedColormap(colormaps["YlGnBu"](np.linspace(0.15, 1.0, 256)), name="YlGnBu_from_0.15").with_extremes(
    bad=MASKED)

GRID: dict[str, Any] = dict(visible=True, which="major", linestyle="--", alpha=0.45, lw=0.6)
LEGEND: dict[str, Any] = dict(framealpha=0.95, edgecolor="k")
NOTE: dict[str, Any] = dict(fontsize=8.5, color="0.25")
