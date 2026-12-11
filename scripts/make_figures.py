"""Figures of the controlled scans, the solver comparison and the near-critical study, from the stored CSV outputs
(no data are modified before plotting).

Inputs: results/controlled_cw1.csv, results/controlled_cw1_fallback.csv, results/controlled_tree.csv,
        results/method_comparison.csv, results/near_critical_model.csv, results/near_critical_sm.csv
        (CSV files may be gzip-compressed, *.csv.gz).
Two figures also solve bounces with the Python reference (bounce_profiles.png, variational_failure.png).
The phase diagrams of the (M_h, M_t) plane are made by make_phase_diagrams.py.
Captions: figures/README.md.
Usage:  python scripts/make_figures.py
"""
from __future__ import annotations

import math
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import BoundaryNorm, ListedColormap, LogNorm  # noqa: E402
from plot_style import (ERROR_CMAP, GRID, LEGEND, LINE, NEGATIVE_LAMBDA, NEUTRAL, NOTE, RC, REF, REGION,  # noqa: E402
                        REGION_LABELS, SOLVER, STAR)

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
FIG = os.path.join(ROOT, "figures")
os.makedirs(FIG, exist_ok=True)
plt.rcParams.update(RC)

STATUS = ["stable", "metastable", "unstable", "non-perturbative", "no-bounce", "solver-failure", "invalid-input"]
STATUS_COLORS = [REGION[s] for s in STATUS]
STATUS_LABELS = {s: REGION_LABELS[s] for s in STATUS}   # the category names of the phase diagrams
REF_POINT = (125.15, 173.34)   # central inputs of Buttazzo et al. (2013)


def read(path):
    p = os.path.join(ROOT, path)
    if not os.path.exists(p) and os.path.exists(p + ".gz"):
        p += ".gz"                     # committed scan outputs are gzip-compressed
    if not os.path.exists(p):
        return None, {}
    meta = {}
    import gzip
    with (gzip.open(p, "rt") if p.endswith(".gz") else open(p)) as fh:
        for line in fh:
            if not line.startswith("#"):
                break
            k, _, v = line[1:].partition("=")
            meta[k.strip()] = v.strip()
    return pd.read_csv(p, comment="#"), meta


def grid(df, col):
    mh = np.sort(df.Mh.unique())
    mt = np.sort(df.Mt.unique())
    Z = df.pivot_table(index="Mt", columns="Mh", values=col, aggfunc="first").reindex(index=mt, columns=mh).values
    return mh, mt, Z


def status_map(ax, df, title, legend=True):
    code = df.status.map({s: i for i, s in enumerate(STATUS)})
    d = df.assign(code=code)
    mh, mt, Z = grid(d, "code")
    cmap = ListedColormap(STATUS_COLORS)
    norm = BoundaryNorm(np.arange(-0.5, len(STATUS) + 0.5), cmap.N)
    ax.pcolormesh(mh, mt, Z, cmap=cmap, norm=norm, shading="nearest", rasterized=True)
    if legend:
        present = [s for s in STATUS if (df.status == s).any()]
        handles = [plt.Rectangle((0, 0), 1, 1, fc=STATUS_COLORS[STATUS.index(s)], ec="k", lw=0.4) for s in present]
        ax.legend(handles, [STATUS_LABELS[p] for p in present], loc="upper center", bbox_to_anchor=(0.5, -0.12),
                  ncol=2, frameon=True, fontsize=7.5, title="numerical reference", **LEGEND)
    ax.set_xlabel(r"$M_h$ [GeV]")
    ax.set_ylabel(r"$M_t$ [GeV]")
    ax.set_title(title)


def apply_fallback(df, fb):
    """Replace solver-failure rows by the accepted shooting-fallback results (flagged in column 'fallback')."""
    df = df.copy()
    df["fallback"] = 0
    if fb is None:
        return df
    for r in fb.itertuples():
        i = np.nonzero((np.isclose(df.Mh, r.Mh)) & (np.isclose(df.Mt, r.Mt)))[0]
        if not len(i):
            continue
        j = i[0]
        if r.fallback_status in ("metastable", "unstable"):
            df.loc[j, ["status", "S_num", "log10_p_num", "planck_sensitive", "fallback"]] = [
                r.fallback_status, r.S_fallback, r.log10_p, int(r.planck_sensitive), 1]
        elif r.fallback_status == "no-finite-bounce":   # Planck plateau: same physics as the no-bounce points
            df.loc[j, ["status", "planck_sensitive", "fallback"]] = ["no-bounce", 1, 1]
    return df


def fig_phase_diagram(df, meta):
    fig, ax = plt.subplots(figsize=(6.4, 5.6))
    status_map(ax, df, "SM vacuum stability (controlled region)", legend=False)
    mh, mt, Lm = grid(df, "lambda_min")
    _, _, Pn = grid(df, "log10_p_num")
    _, _, Pl = grid(df, "log10_p_FL_lit")
    _, _, Pb = grid(df, "log10_p_FL_bscale")
    c1 = ax.contour(mh, mt, Lm, levels=[0.0], colors="k", linewidths=1.6)
    c2 = ax.contour(mh, mt, Pn, levels=[0.0], colors="k", linewidths=1.6, linestyles="-")
    c3 = ax.contour(mh, mt, Pl, levels=[0.0], colors=LINE["S_FL"], linewidths=1.3, linestyles="--")
    c4 = ax.contour(mh, mt, Pb, levels=[0.0], colors=LINE["S_FL"], linewidths=1.0, linestyles=":")
    ps = df[df.planck_sensitive == 1]
    if len(ps):
        ax.scatter(ps.Mh, ps.Mt, s=2, c="k", marker=".", label="Planck-sensitive", rasterized=True)
    ax.plot(*REF_POINT, ms=12, zorder=6, **STAR)
    ax.annotate("Buttazzo et al. (2013)\ncentral inputs", REF_POINT, xytext=(-8, -14), textcoords="offset points",
                ha="right", fontsize=8, bbox=dict(fc="w", ec="none", pad=1.5))   # left of the star, clear of the dots
    from matplotlib.lines import Line2D
    shown = [i for i, s in enumerate(STATUS) if (df.status == s).any()]
    handles = [plt.Rectangle((0, 0), 1, 1, fc=STATUS_COLORS[i], ec="k", lw=0.4) for i in shown]
    labels = [STATUS_LABELS[STATUS[i]] for i in shown]
    if len(ps):
        handles.append(Line2D([], [], color="k", marker=".", ls="none"))
        labels.append(r"Planck-sensitive ($\phi(0)>M_{\rm Pl}$ or $\lambda_{\min}$ at/near $M_{\rm Pl}$)")
    handles += [Line2D([], [], color="k", lw=1.6), Line2D([], [], color=LINE["S_FL"], ls="--"),
                Line2D([], [], color=LINE["S_FL"], ls=":")]
    labels += [r"boundaries: $\lambda_{\min}=0$ and $\wp=1$ (numerical bounce)",
               r"$\wp=1$: $S_{\rm FL}$, $\Lambda_B=\arg\min\lambda$ (literature)", r"$\wp=1$: $S_{\rm FL}$, $\Lambda_B=1/R$"]
    ax.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, fontsize=7.5, frameon=True,
              **LEGEND)
    note = (f"prescription {meta.get('prescription','?')}, matching {meta.get('matching','?')},\n"
            rf"$\alpha_s(M_Z)$={meta.get('alpha3','?')}, $H_0$={meta.get('H0_km_s_Mpc','?')} km/s/Mpc")
    ax.set_title(ax.get_title(), pad=8 + 11 * (note.count("\n") + 1))   # room for the note, as in the phase diagrams
    ax.text(0.0, 1.008, note, transform=ax.transAxes, ha="left", va="bottom", linespacing=1.3, **NOTE)
    ax.grid(**GRID)
    fig.savefig(os.path.join(FIG, "phase_diagram_controlled.png"))
    plt.close(fig)


def fig_discrepancy_maps(df):
    d = df[df.S_num.notna()].copy()
    d["S_E1"] = d.S_FL * (1 + (13 / 72) * d.lambda2 / d.lambda_min.abs())   # Espinosa (2020) eq. (3.21)
    fig, axs = plt.subplots(1, 4, figsize=(18, 4.3), sharey=True)
    fig.subplots_adjust(wspace=0.3)    # room between the end and start tick labels of neighbouring panels
    specs = [("S_FL", r"$(S_{\rm num}-S_{\rm FL})/S_{\rm num}$ (FL; rigorous lower bound)"),
             ("S_E1", r"$|S_{\rm E1}-S_{\rm num}|/S_{\rm num}$ (first order, Espinosa 2020)"),
             ("S_curv", r"$|S_{\rm curv}-S_{\rm num}|/S_{\rm num}$ (resummed first order)"),
             ("S_CGM", r"$(S_{\rm CGM}-S_{\rm num})/S_{\rm num}$ (variational, FL trial)")]
    norm = LogNorm(1e-9, 1e0)
    for ax, (col, title) in zip(axs, specs):
        d["err"] = (d[col] - d.S_num).abs() / d.S_num
        mh, mt, Z = grid(df.merge(d[["Mh", "Mt", "err"]], on=["Mh", "Mt"], how="left"), "err")
        m = ax.pcolormesh(mh, mt, np.clip(Z, 1e-9, 1), norm=norm, cmap=ERROR_CMAP, shading="nearest", rasterized=True)
        cs = ax.contour(mh, mt, Z, levels=[1e-6, 1e-4, 1e-3, 1e-2, 1e-1], colors="k", linewidths=0.7)
        for t in ax.clabel(cs, fmt=lambda v: f"{v:.0e}", fontsize=7.5):
            t.set_bbox(dict(fc="w", ec="none", pad=1))
        _, _, Lm = grid(df, "lambda_min")
        ax.contour(mh, mt, Lm, levels=[0.0], colors="k", linewidths=1.2)
        ax.set_title(title, fontsize=9)
        ax.set_xlabel(r"$M_h$ [GeV]")
        ax.grid(**GRID)
    axs[0].set_ylabel(r"$M_t$ [GeV]")
    fig.colorbar(m, ax=axs, shrink=0.9, label="relative deviation from\nthe numerical reference")
    fig.text(0.01, -0.02, r"Thick black line: absolute-stability boundary $\lambda_{\min}=0$. Grey: no finite bounce "
             r"(absolutely stable, or Planck plateau at $M_h\gtrsim127.5$ GeV). Prescription cw1; the 78 Planck-sensitive "
             "shooting-fallback points are included.", **NOTE)
    fig.savefig(os.path.join(FIG, "analytic_vs_numerical_maps.png"))
    plt.close(fig)


def fig_error_scaling(dfs, comp):
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    styles = {"cw1": ("o", 0.25), "tree": ("s", 0.25)}
    for name, df in dfs.items():
        d = df[(df.S_num.notna()) & (df.lambda2 > 0) & (df.planck_sensitive == 0) & (df.reduced_accuracy == 0)]
        q = d.lambda_min.abs() / d.lambda2
        mk, al = styles.get(name, ("o", 0.3))
        ax.loglog(q, (d.S_num - d.S_FL) / d.S_num, mk, ms=2, alpha=al, color=LINE["S_FL"], rasterized=True)
        ax.loglog(q, (d.S_FL * (1 + (13 / 72) / q) - d.S_num).abs() / d.S_num, mk, ms=2, alpha=al, color=LINE["S_E1"],
                  rasterized=True)
        ax.loglog(q, (d.S_curv - d.S_num).abs() / d.S_num, mk, ms=2, alpha=al, color=LINE["S_curv"], rasterized=True)
        ax.loglog(q, (d.S_CGM - d.S_num).abs() / d.S_num, mk, ms=2, alpha=al, color=LINE["S_CGM"], rasterized=True)
    if comp is not None:
        c = comp[comp.case.str.startswith("B2/3")]
        ref = c[c.method == "M4"].set_index("case")
        for case, row in ref.iterrows():
            ax.loglog(row.q, (row.S - row.S_FL) / row.S, "k*", ms=9, zorder=5)
    qq = np.logspace(-1, 3.5, 200)
    ax.loglog(qq, (13 / 72) / qq, "k--", lw=1, label=r"thick-wall law $\frac{13}{72}q^{-1}$ (Espinosa 2020)")
    ax.plot([], [], "o", color=LINE["S_FL"], label=r"$S_{\rm FL}$ (literature; lower bound)")
    ax.plot([], [], "o", color=LINE["S_E1"], label=r"$S_{\rm E1}=S_{\rm FL}(1+\frac{13}{72q})$ (first order)")
    ax.plot([], [], "o", color=LINE["S_curv"], label=r"$S_{\rm curv}=S_{\rm FL}/(1-\frac{13}{72q})$")
    ax.plot([], [], "o", color=LINE["S_CGM"], label=r"$S_{\rm CGM}$ (variational, FL trial)")
    ax.plot([], [], "k*", ms=8, label="parabolic model (benchmark)")
    ax.set_xlabel(r"$q=|\lambda_{\min}|/\lambda''_{\min}$  (thin wall $\leftarrow$ $\rightarrow$ thick wall)")
    ax.set_ylabel("relative deviation from\nnumerical reference")
    ax.set_ylim(1e-8, 3)
    ax.legend(loc="lower left", **LEGEND)
    ax.set_title("Accuracy of analytical approximations\nvs. conformal-breaking parameter")
    ax.grid(**GRID)
    fig.savefig(os.path.join(FIG, "analytic_error_scaling.png"))
    plt.close(fig)


def fig_method_comparison(comp):
    cases = [c for c in comp.case.unique() if not c.startswith("B1")]
    methods = ["M0", "M1", "M2", "M3", "M4"]
    colors = SOLVER
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(11, 7), sharex=True)
    x = np.arange(len(cases))
    for j, m in enumerate(methods):
        dev, tim = [], []
        for c in cases:
            sub = comp[comp.case == c]
            good = sub[(sub.method.isin(["M1", "M2", "M4"])) & (sub.ok == True)]  # noqa: E712
            ref = np.median(good.S) if len(good) else np.nan
            r = sub[sub.method == m]
            if not len(r):          # not run for this case (e.g. shooting on the degenerate constant case)
                dev.append(np.nan)
                tim.append(np.nan)
                continue
            S = r.S.iloc[0]
            ok = bool(r.ok.iloc[0]) and np.isfinite(S) and 0 < S < 1e99
            dev.append(abs(S - ref) / ref if ok else np.nan)
            tim.append(r.seconds.iloc[0])
            if not ok:   # failure, sentinel or negative "action"
                a1.plot(x[len(dev) - 1] + (j - 2) * 0.15, 3e0, "x", color=colors[m], ms=7, mew=2)
        a1.semilogy(x + (j - 2) * 0.15, np.maximum(dev, 1e-16), "o", color=colors[m], label=m)
        a2.semilogy(x + (j - 2) * 0.15, tim, "s", color=colors[m])
    a1.axhline(1e-10, color="k", lw=0.5, ls=":")
    a1.set_ylabel("|S - consensus| / consensus\n(x = failure / sentinel / negative)")
    a1.set_ylim(1e-16, 1e1)
    a1.legend(ncol=5, loc="center left", fontsize=8, **LEGEND)
    a1.text(0.995, 0.06, "points on the lower edge coincide with the consensus (median member)", transform=a1.transAxes,
            ha="right", **NOTE)
    a1.grid(**GRID)
    a2.grid(**GRID)
    a2.set_ylabel("wall time [s]\n(Python, machine under load)")
    a2.set_xticks(x)
    a2.set_xticklabels([c.replace("B2/3 ", "").replace("B4 SM ", "SM ").replace("B5 SM ", "SM* ") for c in cases],
                       rotation=55, ha="right", fontsize=7.5)
    a1.set_title("Candidate bounce solvers on the benchmark set (consensus of M1, M2, M4)")
    fig.savefig(os.path.join(FIG, "method_comparison.png"))
    plt.close(fig)


def fig_profiles():
    sys.path.insert(0, os.path.join(ROOT, "python"))
    from smvac.reference import analytic as A, bounce as B, potential as P, sm
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    cases = [(173.34, r"$M_t=173.34$ GeV (central inputs)"), (171.119296 + 0.01, r"$M_t=M_t^{\rm crit}+0.01$ GeV")]
    for ax, (Mt, label) in zip(axs, cases):
        pot = P.sm_potential(sm.Inputs(125.15, Mt), "cw1")
        an = A.estimates(pot)
        label += rf": $q={abs(an.lambda_min) / an.lambda2:.3g}$"
        r = None
        for N in (256, 512, 1024):
            r = B.solve_m4(pot, an.lambda_min, an.lnh_CGM, N=N)
            if r.ok and abs(r.derrick) < 1e-9 and abs(r.dilatation) < 1e-9:
                break
        tau, f = r.profile
        rr, phi = np.exp(tau), f * np.exp(-tau)
        phi0 = math.exp(r.lnphi0)
        Rfl = math.sqrt(8.0 / abs(an.lambda_min)) / phi0      # FL profile with lambda_min and the same phi(0)
        ax.loglog(rr, phi, "-", color=LINE["S_num"], lw=2, label="numerical bounce (M4)")
        ax.loglog(rr, phi0 * Rfl ** 2 / (rr ** 2 + Rfl ** 2), "--", color=LINE["S_FL"],
                  label=r"Fubini-Lipatov, $\lambda_{\min}$, same $\phi(0)$")
        ax.axhline(math.exp(an.x_min), color=NEUTRAL, lw=0.8, ls=":", label=r"field at $\lambda_{\min}$")
        ax.set_title(label)
        ax.set_xlabel(r"$r$ [GeV$^{-1}$]")
        ax.set_ylabel(r"$\phi(r)$ [GeV]")
        ax.set_ylim(phi0 * 1e-6, phi0 * 3)
        ax.set_xlim(math.exp(r.lnR) * 10 ** -3, math.exp(r.lnR) * 10 ** 3)
        ax.text(0.03, 0.30, rf"$S_{{\rm num}}$ = {r.S:.7g}" + "\n" + rf"$S_{{\rm FL}}$ = {an.S_FL:.7g}",
                transform=ax.transAxes, fontsize=8, bbox=dict(fc="w", ec="0.7", lw=0.5))
        ax.legend(fontsize=7.5, loc="lower left", **LEGEND)
        ax.grid(**GRID)
    fig.suptitle(r"Bounce profiles at $M_h=125.15$ GeV (prescription cw1)", fontsize=11)
    fig.savefig(os.path.join(FIG, "bounce_profiles.png"))
    plt.close(fig)


def fig_near_critical(model, smlines, scans):
    """Approach to the absolute-stability boundary: (a) S/S_FL vs q, (b) errors of the estimates vs q,
    (c) actions along fixed-M_h lines vs delta = M_t - M_t^crit."""
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.8))
    fig.subplots_adjust(wspace=0.3)    # room for the y labels of (b) and (c)
    a1, a2, a3 = axs
    qq = np.logspace(-1.4, 3.2, 300)
    # (a) universality of S/S_FL as a function of q
    for name, df in scans.items():
        d = df[df.S_num.notna() & (df.lambda2 > 0) & (df.planck_sensitive == 0)]
        a1.loglog(d.lambda_min.abs() / d.lambda2, d.S_num / d.S_FL - 1, ".", ms=1.5, alpha=0.25,
                  color="0.55" if name == "cw1" else "0.75", rasterized=True)
    m = model.sort_values("q")
    a1.loglog(m.q, m.S_num / m.S_FL - 1, "k-o", ms=4, lw=1.4, label="parabolic model (numerical)")
    a1.loglog(qq, (13 / 72) / qq, "k--", lw=0.9, label=r"thick-wall law $\frac{13}{72}q^{-1}$")
    qt = np.logspace(math.log10(0.02), math.log10(0.2), 60)       # leading-order Coleman thin-wall action
    tw = (27 * 64 / (2 * 18 ** 4)) * 3 / 8 / qt ** 2 - 1            # S_TW/S_FL - 1 for the parabolic model
    a1.loglog(qt[tw > 0], tw[tw > 0], "k:", lw=1.1, label=r"leading thin-wall $S_{\rm TW}/S_{\rm FL}-1$")
    styles = {("cw1", 120.0): (REF, "s"), ("cw1", 125.15): (REF, "o"), ("cw1", 128.0): (REF, "^"),
              ("tree", 125.15): (REF, "D")}    # SM lines: one colour, told apart by the marker
    for (presc, Mh), sub in smlines.groupby(["prescription", "Mh"]):
        c, mk = styles.get((presc, Mh), ("k", "x"))
        s = sub[sub.S_num.notna() & (sub.lambda2 > 0)]
        q = s.lambda_min.abs() / s.lambda2
        ps = s.planck_sensitive.astype(bool)
        a1.loglog(q[~ps], (s.S_num / s.S_FL - 1)[~ps], mk, color=c, ms=5, label=f"SM {presc}, $M_h$={Mh:g}")
        a1.loglog(q[ps], (s.S_num / s.S_FL - 1)[ps], mk, mfc="none", color=c, ms=5)
    a1.set_xlabel(r"$q=|\lambda_{\min}|/\lambda''_{\min}$")
    a1.set_ylabel(r"$S_{\rm num}/S_{\rm FL}-1$")
    a1.set_title("(a) excess of the true action\nover the FL bound")
    a1.legend(fontsize=7.5, loc="upper right", **LEGEND)
    a1.grid(**GRID)
    # (b) errors of the estimates
    m = m.assign(S_E1=m.S_FL * (1 + (13 / 72) / m.q))                       # Espinosa (2020) eq. (3.21)
    smlines = smlines.assign(S_E1=smlines.S_FL * (1 + (13 / 72) * smlines.lambda2 / smlines.lambda_min.abs()))
    for col, mk, lab in (("S_FL", "o", r"$S_{\rm FL}$ (lower bound)"),
                         ("S_E1", "s", r"$S_{\rm E1}$ (first order, Espinosa 2020)"),
                         ("S_curv", "^", r"$S_{\rm curv}$ (resummed)"),
                         ("S_CGM", "D", r"$S_{\rm CGM}$ (FL trial)"), ("S_CGM2", "v", r"$S_{\rm CGM2}$ (two-parameter trial)")):
        c = LINE[col]
        err = (m[col] - m.S_num).abs() / m.S_num
        a2.loglog(m.q, err.where(np.isfinite(m[col])), "-" + mk, color=c, ms=3, lw=1.3, label=lab + " (model)")
        s = smlines[smlines.S_num.notna() & (smlines.lambda2 > 0)]
        q = s.lambda_min.abs() / s.lambda2
        a2.loglog(q, ((s[col] - s.S_num).abs() / s.S_num).where(np.isfinite(s[col])), ".", color=c, ms=4, alpha=0.7)
    a2.axvline(13 / 72, color=LINE["S_CGM"], ls=":", lw=1)
    a2.text(13 / 72 * 1.06, 2e-9, r"$q=13/72$: $S_{\rm CGM}=\infty$ below", rotation=90, fontsize=7.5,
            color=LINE["S_CGM"])
    a2.axvline(3 / 32, color=LINE["S_CGM2"], ls=":", lw=1)
    a2.text(3 / 32 * 1.06, 2e-9, r"$q=3/32$: $S_{\rm CGM2}=\infty$ below", rotation=90, fontsize=7.5,
            color=LINE["S_CGM2"])
    a2.set_xlabel(r"$q=|\lambda_{\min}|/\lambda''_{\min}$")
    a2.set_ylabel("|estimate - numerical| / numerical")
    a2.set_title("(b) accuracy of the estimates\n(lines: model; dots: SM lines)")
    a2.set_ylim(1e-10, 300)
    a2.plot([], [], " ", label=r"(model: $S_{\rm curv}=S_{\rm CGM}$ exactly; lines coincide)")
    a2.legend(fontsize=7.5, loc="upper right", **LEGEND)
    a2.grid(**GRID)
    # (c) along the SM lines
    for (presc, Mh), sub in smlines.groupby(["prescription", "Mh"]):
        c, mk = styles.get((presc, Mh), ("k", "x"))
        s = sub.sort_values("delta")
        good = s.S_num.notna()
        a3.loglog(s.delta[good], s.S_num[good], mk + "-", color=c, ms=4, lw=1, label=f"{presc}, $M_h$={Mh:g}: numerical")
        a3.loglog(s.delta, s.S_FL, "--", color=LINE["S_FL"], lw=0.8)
        ps = s.planck_sensitive.astype(bool) & good
        a3.loglog(s.delta[ps], s.S_num[ps], "o", mfc="none", mec="k", ms=8)
        nfb = s.status == "no-finite-bounce"
        a3.loglog(s.delta[nfb], s.S_FL[nfb], "x", color=c, ms=6, mew=1.2)
        fail = ~good & ~nfb
        a3.loglog(s.delta[fail], s.S_FL[fail], "+", color=c, ms=8, mew=1.2)
    a3.plot([], [], "--", color=LINE["S_FL"], lw=0.8, label=r"$S_{\rm FL}$ (rigorous lower bound)")
    a3.plot([], [], "o", mfc="none", mec="k", label="Planck-sensitive")
    a3.plot([], [], "x", color=REF, label="no finite bounce\n" r"(Planck plateau), at $S_{\rm FL}$")
    a3.plot([], [], "+", color=REF, ms=8, label=r"unresolved ($q\lesssim0.05$), at $S_{\rm FL}$")
    a3.set_xlabel(r"$\delta=M_t-M_t^{\rm crit}$ [GeV]")
    a3.set_ylabel("bounce action S")
    a3.set_title("(c) approach to the\nstability boundary")
    a3.legend(fontsize=7.5, loc="upper right", **LEGEND)
    a3.grid(**GRID)
    fig.savefig(os.path.join(FIG, "near_critical.png"))
    plt.close(fig)


def fig_variational_failure(ncs):
    """Mechanism of the variational failure at a near-critical SM point: (a) numerical bounce vs the optimal
    one-parameter (FL) and two-parameter trial profiles; (b) distribution of ln phi under the weight phi^4 r^3 dr,
    which decides the sign of V (the estimate is finite only if this weight sits mostly where lambda < 0)."""
    sys.path.insert(0, os.path.join(ROOT, "python"))
    from smvac.reference import analytic as A, bounce as B, potential as P, sm
    row = ncs[(ncs.prescription == "cw1") & np.isclose(ncs.Mh, 125.15) & ncs.S_num.notna()]
    row = row.iloc[(row.lambda_min.abs() / row.lambda2 - 0.35).abs().argmin()]
    pot = P.sm_potential(sm.Inputs(125.15, float(row.Mt)), "cw1")
    an = A.estimates(pot)
    q = abs(an.lambda_min) / an.lambda2
    r = None
    for N in (256, 512, 1024):
        r = B.solve_m4(pot, an.lambda_min, an.lnh_CGM, N=N)
        if r.ok and abs(r.derrick) < 1e-9 and abs(r.dilatation) < 1e-9:
            break
    from scipy.interpolate import BarycentricInterpolator
    tn, fn = r.profile
    tau = np.linspace(tn.min(), tn.max(), 40001)
    curves = {"numerical bounce (M4)": (tau, BarycentricInterpolator(tn, fn, rng=0)(tau), r.S, LINE["S_num"], "-")}
    S2, lnh2, n2 = A.cgm2_estimate(pot, an.lnh_CGM)
    for lab, lnh, n, S, c in ((r"optimal FL trial ($S_{\rm CGM}$)", an.lnh_CGM, 1.0, an.S_CGM, LINE["S_CGM"]),
                              (rf"optimal two-parameter trial, $n={n2:.2f}$ ($S_{{\rm CGM2}}$)", lnh2, n2, S2,
                               LINE["S_CGM2"])):
        T, V = A.cgm2_trial(pot, lnh, n)
        lnR = 0.5 * math.log(T / (2.0 * abs(V)))
        t = np.linspace(lnR - 15, lnR + 15, 40001)
        lw = np.array([A._log_w(u, n) for u in t - lnR])
        curves[lab] = (t, np.exp(t + lnh + lw), S, c, "--")
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.6))
    x_axis = np.linspace(an.x_min - 4, an.x_min + 1.5, 400)
    bins = np.linspace(x_axis[0], x_axis[-1], 111)
    for lab, (t, f, S, c, ls) in curves.items():
        rr, phi = np.exp(t), f * np.exp(-t)
        err = "" if lab.startswith("numerical") else f", {100 * (S / r.S - 1):+.1f}%"
        a1.loglog(rr, phi, ls, color=c, lw=1.6, label=f"{lab}: S = {S:.5g}{err}")
        x = np.log(np.abs(f)) - t
        wgt = f ** 4 * (t[1] - t[0])
        hist, _ = np.histogram(x, bins=bins, weights=wgt)
        hist = hist / hist.sum() / (bins[1] - bins[0])
        mean = np.sum(wgt * x) / np.sum(wgt)
        hv = 0.5 * np.sum(wgt * (x - mean) ** 2) / np.sum(wgt)
        a2.step(0.5 * (bins[1:] + bins[:-1]) / math.log(10), hist, where="mid", color=c, ls=ls, lw=1.4,
                label=rf"{lab.split(' (')[0]}: $\frac{{1}}{{2}}{{\rm Var}}(\ln\phi)={hv:.3f}$")
    a1.axhline(math.exp(an.x_min), color=NEUTRAL, lw=0.8, ls=":", label=r"field at $\lambda_{\min}$")
    a1.set_xlabel(r"$r$ [GeV$^{-1}$]")
    a1.set_ylabel(r"$\phi(r)$ [GeV]")
    phi0 = math.exp(r.lnphi0)
    a1.set_ylim(phi0 * 1e-4, phi0 * 3)
    a1.set_xlim(math.exp(r.lnR) * 10 ** -2.5, math.exp(r.lnR) * 10 ** 2.0)
    a1.set_title(rf"(a) profiles at $M_h=125.15$," "\n" rf"$M_t=M_t^{{\rm crit}}+{row.delta:.4f}$ GeV ($q={q:.3f}$)")
    a1.legend(fontsize=7.5, loc="upper center", bbox_to_anchor=(0.5, -0.14), **LEGEND)
    a1.grid(**GRID)
    a2.set_xlabel(r"$\log_{10}(\phi/{\rm GeV})$")
    a2.set_ylabel(r"weight $\phi^4r^3\,dr$ per unit $\ln\phi$" "\n" "(normalised)")
    a2.set_title("(b) where each profile puts its\npotential-energy weight")
    ax2 = a2.twinx()
    a2.set_zorder(ax2.get_zorder() + 1)   # histograms, legend and note above the lambda_eff curve of the twin
    a2.patch.set_visible(False)
    lam = np.array([pot.ev(x)[0] for x in x_axis])
    ax2.plot(x_axis / math.log(10), lam, color=NEUTRAL, lw=1.0)
    ax2.axhline(0, color=NEUTRAL, lw=0.5, ls=":")
    ax2.fill_between(x_axis / math.log(10), lam, 0, where=lam < 0, color=NEGATIVE_LAMBDA, alpha=0.35)
    ax2.set_ylabel(r"$\lambda_{\rm eff}(\phi)$ (grey; shaded: $\lambda<0$)", color=NEUTRAL)
    ax2.set_ylim(-4 * abs(an.lambda_min), 12 * abs(an.lambda_min))
    a2.legend(fontsize=7.5, loc="upper left", **LEGEND)
    a2.text(0.02, 0.30, rf"$V<0$ requires the weight to sit mostly where $\lambda<0$;" "\n"
            rf"for quadratic $\lambda$: $\frac{{1}}{{2}}\langle(\ln\phi-x_{{\min}})^2\rangle<q={q:.3f}$",
            transform=a2.transAxes, ha="left", va="bottom", fontsize=7.5, bbox=dict(fc="w", ec="0.7", lw=0.5))
    a2.grid(**GRID)
    fig.savefig(os.path.join(FIG, "variational_failure.png"))
    plt.close(fig)


def main():
    cw1, meta = read("results/controlled_cw1.csv")
    tree, _ = read("results/controlled_tree.csv")
    comp, _ = read("results/method_comparison.csv")
    fb, _ = read("results/controlled_cw1_fallback.csv")
    if cw1 is not None:
        cw1 = apply_fallback(cw1, fb)
        fig_phase_diagram(cw1, meta)
        fig_discrepancy_maps(cw1)
        fig_error_scaling({k: v for k, v in (("cw1", cw1), ("tree", tree)) if v is not None}, comp)
    if comp is not None:
        fig_method_comparison(comp)
    fig_profiles()
    ncm, _ = read("results/near_critical_model.csv")
    ncs, _ = read("results/near_critical_sm.csv")
    if ncm is not None and ncs is not None and cw1 is not None:
        fig_near_critical(ncm, ncs, {k: v for k, v in (("cw1", cw1), ("tree", tree)) if v is not None})
    if ncs is not None:
        fig_variational_failure(ncs)
    print("figures written to", FIG)


if __name__ == "__main__":
    main()
