"""Phase diagrams of the (M_h, M_t) plane from the numerical bounce.

Every figure shows the measured (M_h, M_t) with its 1 sigma and 2 sigma regions, drawn as the joint confidence
ellipses of two independent Gaussian measurements (grey areas, as in Buttazzo et al. 2013, fig. 3).

Figures (figures/):
  phase_diagram_full_contours.png     [0,250]^2 GeV: stability regions, boundaries and contours of constant bounce
                                      action S; inset: magnified view around the measured point
  phase_diagram_closeup.png           [110,140]x[160,185] GeV: stability regions and boundaries
  phase_diagram_closeup_contours.png  the close-up with contours of constant S
Inputs (CSV, optionally .gz): results/full_plane_cw1.csv, results/closeup_cw1.csv and, where present, the
shooting-fallback results <scan>_fallback.csv (scripts/fallback_shooting.py).

Points that neither solver resolves are classified by the action bound where it decides alone (hatched; see
apply_action_bound): S >= 8 pi^2/(3|lambda_min|) and the decay probability needs S < S_CRIT_PLANCK even for a bounce
at the Planck scale. Points the bound cannot decide remain 'unresolved'.
Numbers (results/phase_diagrams_summary.json, quoted in docs/RESULTS.md, section 6): status counts, fallback and
action-bound counts, agreement of the analytical classification, S_FL errors, the measured point and its sigma
regions, and the boundaries at M_h = 125.2 GeV.
Usage:  python scripts/make_phase_diagrams.py [--full CSV] [--closeup CSV] [--outdir DIR] [--summary JSON]
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "scripts"))
import fallback_shooting as FS  # noqa: E402  (H0 and M_Pl conventions of the decay probability)
import make_figures as MF  # noqa: E402  (read, grid, apply_fallback; sets the Agg backend)
from plot_style import (ACTION_CONTOUR, GRID, HATCH_COLOR, HATCHES, LEGEND, NOTE, RC, REGION,  # noqa: E402
                        REGION_LABELS, SIGMA_FILL, STAR)

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.collections import PatchCollection  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap, to_rgba  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Ellipse, Patch, Rectangle  # noqa: E402

plt.rcParams.update(RC)

# Measured masses: Review of Particle Physics, 2026 edition, summary tables (M_t from direct measurements).
MEASURED = {"Mh": 125.13, "dMh": 0.11, "Mt": 172.60, "dMt": 0.27, "source": "PDG 2026"}
# n-sigma joint region of two independent Gaussian measurements: chi^2 <= -2 ln(1 - erf(n/sqrt 2)), i.e.
# Delta chi^2 = 2.30 (68.3%) and 6.18 (95.4%).
SIGMA = {n: -2.0 * math.log(1.0 - math.erf(n / math.sqrt(2.0))) for n in (1, 2)}

STATUS = ["stable", "metastable", "metastable-bound", "unstable", "non-perturbative", "no-bounce", "solver-failure",
          "invalid-input"]
BOUNCE = ["metastable", "unstable"]
LAMBDA_VALID = ["stable"] + BOUNCE + ["metastable-bound", "no-bounce", "solver-failure"]   # lambda(mu) computed
# Action at which p = 1 for a bounce at the Planck scale (conventions of scripts/fallback_shooting.py): a larger
# action gives p < 1 for every bounce scale up to M_Pl.
S_CRIT_PLANCK = 4.0 * (FS.LN_M_PLANCK - math.log(FS.H0_GEV)) + math.log(0.15)
XLABEL, YLABEL = r"Higgs pole mass $M_h$ in GeV", r"Top pole mass $M_t$ in GeV"


def load(path):
    """Scan output with the accepted shooting-fallback results applied (if <stem>_fallback.csv exists)."""
    df, meta = MF.read(path)
    if df is None:
        return None, {}
    stem = path[:-3] if path.endswith(".gz") else path
    stem = stem[:-4] if stem.endswith(".csv") else stem
    fb, _ = MF.read(stem + "_fallback.csv")
    df = apply_action_bound(MF.apply_fallback(df, fb), fb)
    meta["fallback_points"] = int(df.fallback.sum())
    meta["bound_points"] = int(df.bound.sum())
    meta["step"] = float(np.round(np.diff(np.sort(df.Mh.unique())).min(), 6))
    return df, meta


def apply_action_bound(df, fb):
    """Solver failures that are metastable by the action bound alone.

    V(h) >= lambda_min h^4/4 for every h and the bounce action grows with the potential, so S >= S_FL =
    8 pi^2/(3|lambda_min|) (Fubini-Lipatov at lambda_min; every computed bounce in our scans satisfies it). Where
    S_FL > S_CRIT_PLANCK, p < 1 for every bounce scale up to M_Pl. Applied only to an interior lambda minimum (the
    fallback found the Coleman-Glaser-Martin optimum at finite field), so the Planck-plateau case keeps its category."""
    df = df.copy()
    df["bound"] = 0
    if fb is None or "CGM_interior" not in fb:
        return df
    interior = {(round(r.Mh, 6), round(r.Mt, 6)) for r in fb.itertuples() if r.CGM_interior == 1}
    cand = df.index[(df.status == "solver-failure") & (df.lambda_min < 0) & (df.S_FL > S_CRIT_PLANCK)]
    hit = [j for j in cand if (round(df.at[j, "Mh"], 6), round(df.at[j, "Mt"], 6)) in interior]
    df.loc[hit, ["status", "bound"]] = ["metastable-bound", 1]
    return df


def masked(df, col, keep):
    """Grid of `col`, masked outside the statuses in `keep` (fields such as lambda_min are set to 0 there)."""
    mh, mt, z = MF.grid(df.assign(_v=df[col].where(df.status.isin(keep))), "_v")
    return mh, mt, np.ma.masked_invalid(z)


def draw_categories(ax, df, column, order):
    codes = {s: i for i, s in enumerate(order)}
    mh, mt, z = MF.grid(df.assign(_c=df[column].map(codes)), "_c")
    cmap = ListedColormap([REGION[s] for s in order])
    ax.pcolormesh(mh, mt, z, cmap=cmap, norm=BoundaryNorm(np.arange(-0.5, len(order) + 0.5), cmap.N),
                  shading="nearest", rasterized=True)
    dx, dy = np.diff(mh).min(), np.diff(mt).min()
    for s, hatch in HATCHES.items():        # hatching over the cells of these categories (aligned across cells)
        sel = df[df[column] == s]
        if s in codes and len(sel):
            cells = [Rectangle((x - dx / 2, y - dy / 2), dx, dy) for x, y in zip(sel.Mh, sel.Mt)]
            ax.add_collection(PatchCollection(cells, facecolor="none", edgecolor=HATCH_COLOR, linewidth=0,
                                              hatch=hatch))


def draw_boundaries(ax, df, lw=1.1):
    """lambda_min = 0 (absolute stability) and p = 1 (numerical tunnelling probability over the past light cone)."""
    mh, mt, lam = masked(df, "lambda_min", LAMBDA_VALID)
    ax.contour(mh, mt, lam, levels=[0.0], colors="k", linewidths=lw)
    mh, mt, p = masked(df, "log10_p_num", BOUNCE)
    ax.contour(mh, mt, p, levels=[0.0], colors="k", linewidths=lw)


def draw_measured(ax, star_size=13, lw=1.0):
    m = MEASURED
    for n in (2, 1):
        a = math.sqrt(SIGMA[n])
        ax.add_patch(Ellipse((m["Mh"], m["Mt"]), 2 * a * m["dMh"], 2 * a * m["dMt"], fc=to_rgba(*SIGMA_FILL[n]),
                             ec="k", lw=lw, zorder=5))
    ax.plot(m["Mh"], m["Mt"], ms=star_size, zorder=6, **STAR)


def measured_handles(star_size=13):
    m = MEASURED
    return ([Line2D([], [], ms=star_size, **STAR),
             Patch(fc=to_rgba(*SIGMA_FILL[1]), ec="k", lw=1.0), Patch(fc=to_rgba(*SIGMA_FILL[2]), ec="k", lw=1.0)],
            [rf"{m['source']}: $M_h={m['Mh']:.2f}\pm{m['dMh']:.2f}$, $M_t={m['Mt']:.2f}\pm{m['dMt']:.2f}$ GeV",
             rf"$1\sigma$ region (68.3% CL, $\Delta\chi^2={SIGMA[1]:.2f}$)",
             rf"$2\sigma$ region (95.4% CL, $\Delta\chi^2={SIGMA[2]:.2f}$)"])


def region_handles(df, column="status", order=STATUS, labels=REGION_LABELS):
    present = [s for s in order if (df[column] == s).any()]
    return ([Patch(fc=REGION[s], ec="k", lw=0.4, hatch=HATCHES.get(s)) for s in present],
            [labels[s] for s in present])


def finish(ax, xlim, ylim, title, subtitle):
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_xlabel(XLABEL)
    ax.set_ylabel(YLABEL)
    ax.set_title(title, pad=8 + 11 * (subtitle.count("\n") + 1))
    ax.text(0.0, 1.008, subtitle, transform=ax.transAxes, ha="left", va="bottom", linespacing=1.3, **NOTE)
    ax.grid(**GRID)


def subtitle(meta, extra="", split=False):
    """Provenance line(s) above a panel; split=True puts each clause on its own line (narrow panels)."""
    parts = [f"numerical bounce (Chebyshev collocation) on a {meta['step']:g} GeV grid",
             f"prescription {meta.get('prescription', '?')}, matching {meta.get('matching', '?')}"]
    counts = []
    if meta.get("fallback_points"):
        counts.append(f"{meta['fallback_points']} points from the shooting fallback")
    if meta.get("bound_points"):
        counts.append(f"{meta['bound_points']} {'' if counts else 'points '}from the action bound")
    if counts:
        parts.append(", ".join(counts))
    return ("\n" if split else "; ").join(parts) + ("\n" + extra if extra else "")


INSET = [0.73, 0.44, 0.25, 0.26]     # axes fraction, over the non-perturbative region, clear of the legend


def add_inset(ax, fine, window, bounds=INSET, column="status", order=STATUS, boundaries=True):
    """Magnified view of `window` (Mh0, Mh1, Mt0, Mt1) drawn from `fine`, placed at `bounds` (axes fraction) on a
    white card that also holds the tick labels."""
    x, y, w, h = bounds
    ax.add_patch(plt.Rectangle((x - 0.052, y - 0.058), w + 0.062, h + 0.068, transform=ax.transAxes, fc="w", ec="k",
                               lw=0.6, zorder=4))
    ins = ax.inset_axes(bounds)
    draw_categories(ins, fine, column, order)
    if boundaries:
        draw_boundaries(ins, fine, lw=0.9)
    draw_measured(ins, star_size=9)
    ins.set_xlim(window[0], window[1])
    ins.set_ylim(window[2], window[3])
    ins.tick_params(labelsize=8)
    ins.set_facecolor("w")
    ins.grid(**dict(GRID, lw=0.5))
    ins.text(0.02, 0.98, f"magnified ({fine.attrs.get('step', '?'):g} GeV grid)", transform=ins.transAxes, ha="left",
             va="top", fontsize=7.5, bbox=dict(fc="w", ec="none", alpha=0.8, pad=1))
    ax.indicate_inset_zoom(ins, edgecolor="k", lw=0.8, alpha=0.9)
    return ins


def labelled_contours(ax, draw, **kw):
    """Contours from draw() with inline labels at matplotlib's automatic positions, except that a label overlapping
    the measured point or its sigma regions moves along its contour to the nearest position clear of them."""
    cs = draw()
    trial = ax.clabel(cs, inline=False, **kw)
    renderer = ax.figure.canvas.get_renderer()
    to_data = ax.transData.inverted()
    a = math.sqrt(SIGMA[2])
    ex, ey = a * MEASURED["dMh"], a * MEASURED["dMt"]           # half-widths of the 2 sigma region
    (xlo, xhi), (ylo, yhi) = ax.get_xlim(), ax.get_ylim()
    paths = [p.vertices for p in cs.get_paths()]
    positions = []
    for t in trial:
        x, y = t.get_position()
        (x0, y0), (x1, y1) = to_data.transform(t.get_window_extent(renderer).get_points())
        hw, hh = abs(x1 - x0) / 2, abs(y1 - y0) / 2            # half-size of the label
        clear = lambda px, py: ((np.abs(px - MEASURED["Mh"]) > ex + 3 * hw)   # a label width of space beside
                                | (np.abs(py - MEASURED["Mt"]) > ey + 3 * hh))  # or a label height above/below
        if not clear(x, y):
            dist = lambda v: np.hypot((v[:, 0] - x) / (xhi - xlo), (v[:, 1] - y) / (yhi - ylo))
            v = min((v for v in paths if len(v)), key=lambda v: dist(v).min())   # this label's contour
            ok = v[clear(v[:, 0], v[:, 1]) & (v[:, 0] > xlo + hw) & (v[:, 0] < xhi - hw)
                   & (v[:, 1] > ylo + hh) & (v[:, 1] < yhi - hh)]
            if len(ok):
                x, y = ok[np.argmin(dist(ok))]
        positions.append((x, y))
    cs.remove()                                                 # with the trial labels
    cs = draw()
    ax.clabel(cs, manual=positions, inline=True, **kw)
    return cs


def action_contours(ax, df, levels, color=ACTION_CONTOUR, fontsize=8):
    """Contours of constant S; drawn on 1/S (proportional to |lambda_min| at leading order, so it interpolates
    smoothly between grid points)."""
    mh, mt, s = masked(df, "S_num", BOUNCE)
    inv = np.ma.masked_where(~(s > 0), 1.0 / s)
    return labelled_contours(
        ax, lambda: ax.contour(mh, mt, inv, levels=sorted(1.0 / np.asarray(levels)), colors=color, linewidths=0.9),
        fmt=lambda v: f"S={1.0 / v:,.0f}", fontsize=fontsize, inline_spacing=3)


def legend(ax, handles, labels, loc, ncol=1, fontsize=9):
    if loc == "below":
        leg = ax.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=2, fontsize=fontsize,
                        **LEGEND)
        leg.set_zorder(20)
        return leg
    leg = ax.legend(handles, labels, loc=loc, ncol=ncol, fontsize=fontsize, **LEGEND)
    leg.set_zorder(20)
    return leg


BOUNDARY_HANDLE = (Line2D([], [], color="k", lw=1.1), r"Boundaries: $\lambda_{\min}=0$ and $\wp=1$")
EXTRAPOLATION = "matching extrapolated away from the measured masses (controlled region 120-130 x 166-182 GeV)"


def inset_window():
    m = MEASURED
    return (m["Mh"] - 2.6, m["Mh"] + 2.6, m["Mt"] - 3.4, m["Mt"] + 3.0)


def fig_full(df, meta, fine, out, contours=None):
    fig, ax = plt.subplots(figsize=(10, 8.2))
    draw_categories(ax, df, "status", STATUS)
    draw_boundaries(ax, df)
    draw_measured(ax)
    handles, labels = region_handles(df)
    title = "SM vacuum phase diagram"
    if contours == "action":
        action_contours(ax, df, [75, 100, 150, 200, 300, 450, 1000, 3000, 10000, 100000])
        handles.append(Line2D([], [], color=ACTION_CONTOUR, lw=0.9))
        labels.append("Contours of constant bounce action $S$")
        title += " with contours of constant action"
    handles.append(BOUNDARY_HANDLE[0])
    labels.append(BOUNDARY_HANDLE[1])
    h2, l2 = measured_handles()
    legend(ax, handles + h2, labels + l2, "lower right", fontsize=8)
    add_inset(ax, fine, inset_window())
    finish(ax, (0, 250), (0, 250), title, subtitle(meta, EXTRAPOLATION))
    fig.savefig(out)
    plt.close(fig)


def fig_window(df, meta, window, out, title, contours=None, levels=None, star_size=11, loc="lower right"):
    # only the window, so that contour labels are placed where they are visible and the counts refer to it
    df = df[(df.Mh >= window[0]) & (df.Mh <= window[1]) & (df.Mt >= window[2]) & (df.Mt <= window[3])]
    meta = dict(meta, fallback_points=int(df.fallback.sum()), bound_points=int(df.bound.sum()))
    fig, ax = plt.subplots(figsize=(10, 8.2))
    draw_categories(ax, df, "status", STATUS)
    draw_boundaries(ax, df, lw=1.3)
    handles, labels = region_handles(df)
    if contours == "action":
        action_contours(ax, df, levels, fontsize=8.5)
        handles.append(Line2D([], [], color=ACTION_CONTOUR, lw=0.9))
        labels.append("Contours of constant bounce action $S$")
    draw_measured(ax, star_size=star_size)
    handles.append(BOUNDARY_HANDLE[0])
    labels.append(BOUNDARY_HANDLE[1])
    h2, l2 = measured_handles(star_size)
    legend(ax, handles + h2, labels + l2, loc)
    finish(ax, window[:2], window[2:], title, subtitle(meta))
    fig.savefig(out)
    plt.close(fig)


def counts(s):
    return {k: int(v) for k, v in s.value_counts().items()}


def crossings(line, col):
    """M_t at which `col` changes sign along a line of constant M_h (linear interpolation between grid points)."""
    l = line[line[col].notna()].sort_values("Mt")
    x, y = l.Mt.values, l[col].values
    i = np.nonzero(np.sign(y[:-1]) != np.sign(y[1:]))[0]
    return [round(float(x[j] - y[j] * (x[j + 1] - x[j]) / (y[j + 1] - y[j])), 4) for j in i]


def phase_summary(full, close, path):
    """The numbers quoted in docs/RESULTS.md, section 6, written to `path` (JSON)."""
    from scipy.interpolate import griddata
    out = {}
    for name, d in (("full_plane_cw1", full), ("closeup_cw1", close)):
        if d is None:
            continue
        b = d[d.status.isin(BOUNCE)]
        err = (b.S_FL / b.S_num - 1).abs()
        num = b.log10_p_num < 0
        unresolved = d[d.status == "solver-failure"]
        out[name] = {
            "points": len(d), "step_GeV": d.attrs["step"], "status": counts(d.status),
            "solver_failures": int(d.fallback.sum() + d.bound.sum() + len(unresolved)),
            "decided_by_shooting_fallback": int(d.fallback.sum()), "decided_by_action_bound": int(d.bound.sum()),
            "unresolved_Mh_Mt": [[round(float(x), 4), round(float(y), 4)] for x, y in unresolved[["Mh", "Mt"]].values],
            "bounce_points": len(b),
            "class_differs_S_FL_literature_scale": int(((b.log10_p_FL_lit < 0) != num).sum()),
            "class_differs_S_FL_bounce_scale": int(((b.log10_p_FL_bscale < 0) != num).sum()),
            "S_FL_error_above_1pct_only_for_S_from": float(b.S_num[err > 0.01].min()),
            "S_FL_error_above_10pct_only_for_S_from": float(b.S_num[err > 0.1].min()),
            "log10_p_max_where_S_FL_error_above_1pct": float(b.log10_p_num[err > 0.01].max()),
            "S_FL_error_max_for_450_S_650": float(err[(b.S_num > 450) & (b.S_num < 650)].max()),
        }
    d = close if close is not None else full
    if d is not None:
        m, win = MEASURED, 2 * d.attrs["step"]
        near = d[((d.Mh - m["Mh"]).abs() <= win) & ((d.Mt - m["Mt"]).abs() <= win)]
        at = lambda col: float(griddata((near.Mh, near.Mt), near[col], (m["Mh"], m["Mt"]), method="linear"))
        meas = {"scan": d.attrs["label"], "Mh": m["Mh"], "Mt": m["Mt"], "S_num": at("S_num"),
                "log10_p_num": at("log10_p_num"), "log10_Lambda_I_GeV": at("log10_mu_inst")}
        for n in (1, 2):
            a = math.sqrt(SIGMA[n])
            ins = d[((d.Mh - m["Mh"]) / (a * m["dMh"])) ** 2 + ((d.Mt - m["Mt"]) / (a * m["dMt"])) ** 2 <= 1]
            meas[f"{n}sigma_region"] = {"grid_points": len(ins), "status": counts(ins.status),
                                        "S_num_range": [float(ins.S_num.min()), float(ins.S_num.max())],
                                        "log10_p_num_range": [float(ins.log10_p_num.min()),
                                                              float(ins.log10_p_num.max())]}
        out["measured"] = meas
        line = d[(d.Mh - 125.2).abs() < 1e-6]
        out["boundaries_at_Mh_125.2"] = {"scan": d.attrs["label"], "lambda_min_zero_Mt": crossings(line, "lambda_min"),
                                         "p_one_Mt": crossings(line, "log10_p_num")}
    with open(path, "w", newline="\n") as fh:
        json.dump(out, fh, indent=1)
        fh.write("\n")
    print("summary written to", path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--full", default="results/full_plane_cw1.csv")
    ap.add_argument("--closeup", default="results/closeup_cw1.csv")
    ap.add_argument("--outdir", default="figures")
    ap.add_argument("--summary", default="results/phase_diagrams_summary.json")
    args = ap.parse_args()
    out = os.path.join(ROOT, args.outdir)
    os.makedirs(out, exist_ok=True)
    full, mfull = load(args.full)
    close, mclose = load(args.closeup)
    for d, m, lab in ((full, mfull, "full-plane scan"), (close, mclose, "close-up scan")):
        if d is not None:
            d.attrs["step"] = m["step"]
            d.attrs["label"] = lab
    if full is not None or close is not None:
        phase_summary(full, close, os.path.join(ROOT, args.summary))
    fine = close if close is not None else full      # finest scan around the measured point, for the inset
    if full is not None:
        fig_full(full, mfull, fine, os.path.join(out, "phase_diagram_full_contours.png"), contours="action")
    if close is not None:
        w = (110, 140, 160, 185)
        fig_window(close, mclose, w, os.path.join(out, "phase_diagram_closeup.png"),
                   "SM vacuum phase diagram: close-up")
        fig_window(close, mclose, w, os.path.join(out, "phase_diagram_closeup_contours.png"),
                   "Close-up with contours of constant action", contours="action",
                   levels=[150, 200, 300, 400, 500, 700, 1000, 2000, 5000, 20000])
    print("phase diagrams written to", out)


if __name__ == "__main__":
    main()
