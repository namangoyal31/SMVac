# Figures

The figures of the first table are made by `python scripts/make_figures.py`, the phase diagrams of the second table
by `python scripts/make_phase_diagrams.py`, from the results listed with each figure. No data are edited before
plotting. Units: masses and field values in GeV, radii in GeV$^{-1}$; actions are dimensionless.

Terms used in the captions:

* $q=|\lambda_{\min}|/\lambda''_{\min}$, with $\lambda''=d^2\lambda/d(\ln\phi)^2$ at the minimum;
* $\delta=M_t-M_t^{\rm crit}$;
* a point is Planck-sensitive if its bounce has $\phi(0)>M_{\rm Pl}$ or the minimum of $\lambda$ lies on the frozen
  boundary at $M_{\rm Pl}$, so the result depends on freezing the couplings above $M_{\rm Pl}$.

| file | caption | data |
|---|---|---|
| `phase_diagram_controlled.png` | Phase structure of the controlled region (`cw1`, Buttazzo et al. 2013 matching). Colours give the status from the numerical bounce after the shooting fallback. Solid lines: absolute-stability boundary $\lambda_{\min}=0$ and metastability boundary $\wp=1$ from the numerical bounce with $\Lambda_B=1/R$. Dashed and dotted: $\wp=1$ from $S_{\rm FL}$ with the literature scale $\Lambda_B=\arg\min\lambda$ and with $\Lambda_B=1/R$. Black dots: Planck-sensitive points. Grey: no finite bounce (Planck plateau; metastable by $S\ge S_{\rm FL}$). Star: central inputs of Buttazzo et al. (2013). | `results/controlled_cw1.csv.gz`, `results/controlled_cw1_fallback.csv` |
| `analytic_vs_numerical_maps.png` | Relative error of four analytical expressions over the controlled region (`cw1`). Panels: $S_{\rm FL}$ (lower bound); $S_{\rm E1}=S_{\rm FL}(1+\frac{13}{72q})$ (first order, Espinosa 2020, eq. 3.21); $S_{\rm curv}=S_{\rm FL}/(1-\frac{13}{72q})$ (resummed first order); $S_{\rm CGM}$ (variational, Fubini trial). Errors grow toward the absolute-stability boundary (thick black line), least for $S_{\rm E1}$ (at most 1.5%). Grey: no finite bounce (stable, or Planck plateau). The kink in the contours near $M_h\approx127.5$ GeV marks the onset of Planck sensitivity. | `results/controlled_cw1.csv.gz`, `results/controlled_cw1_fallback.csv` |
| `analytic_error_scaling.png` | Error versus $q$ for the standard-tier points of both controlled scans (circles `cw1`, squares `tree`; Planck-sensitive and reduced-accuracy points excluded). Shown: $S_{\rm FL}$, $S_{\rm E1}$ (first order, Espinosa 2020), $S_{\rm curv}$ and $S_{\rm CGM}$. Dashed: the thick-wall law $\frac{13}{72}q^{-1}$ for $S_{\rm FL}$ (Espinosa 2020). Stars: parabolic-model benchmarks. The dips in the $S_{\rm E1}$ error (near $q\approx3$) and in the $S_{\rm curv}$ error (near $q\approx10$) are sign changes of $S_{\rm est}-S_{\rm num}$: neither is a bound. | `results/controlled_*.csv.gz`, `results/method_comparison.csv` |
| `near_critical.png` | Approach to the absolute-stability boundary. (a) $S_{\rm num}/S_{\rm FL}-1$ versus $q$: parabolic model (black), the four SM lines (symbols), and all controlled-scan points (grey). The SM follows the one-parameter model curve to 2–3%. Also shown: the thick-wall law (dashed) and the leading-order Coleman thin-wall action (dotted), which is not reached for $q\ge0.05$. (b) Relative errors of $S_{\rm FL}$, $S_{\rm E1}$ (first order, Espinosa 2020), $S_{\rm curv}$, $S_{\rm CGM}$ and $S_{\rm CGM2}$ (lines: model; dots: SM lines). Only $S_{\rm E1}$ stays finite and within a few per cent down to $q\approx0.1$; its accuracy there has no theoretical error control. Vertical lines mark the exact finiteness thresholds $q=13/72$ ($S_{\rm CGM}$) and $q=3/32$ ($S_{\rm CGM2}$). (c) Action along the SM lines versus $\delta$, with $S_{\rm FL}$ (dashed). Crosses: no finite bounce. Plus signs: unresolved deep thin-wall points ($q\lesssim0.05$), plotted at $S_{\rm FL}$. Circle: Planck-sensitive. | `results/near_critical_model.csv`, `results/near_critical_sm.csv`, controlled scans |
| `variational_failure.png` | Why the variational estimates fail near criticality (SM, `cw1`, $M_h=125.15$ GeV, $q=0.355$). (a) Numerical bounce compared with the optimal FL-shaped trial ($S_{\rm CGM}$, +40%) and the optimal two-parameter trial ($S_{\rm CGM2}$, +7.6%). The trials' tails $h(R/r)^2$ are tied to their core value; the bounce falls off faster. (b) Distribution of $\ln\phi$ under the weight $\phi^4r^3dr$, which determines the sign of the potential term, against $\lambda_{\rm eff}$ (grey; shaded where $\lambda<0$). The estimate is finite only if this weight lies mostly where $\lambda<0$. For quadratic $\lambda$ the condition is $\frac12\langle(\ln\phi-x_{\min})^2\rangle<q$. The bounce satisfies it with a narrow distribution ($\frac12{\rm Var}=0.086$). The trial shapes have a fixed minimum spread (0.181 for FL), which fails as $q\to13/72$ (FL) or $3/32$ (two-parameter). | Python reference (recomputed), point from `results/near_critical_sm.csv` |
| `bounce_profiles.png` | Numerical bounce profiles at $M_h=125.15$ GeV (`cw1`). Left: central inputs ($q=258$), indistinguishable from the FL profile with the same $\phi(0)$. Right: near-critical point $\delta=0.01$ GeV ($q=1.41$), where a flat core starts to form and $S$ exceeds $S_{\rm FL}$ by 12.6%. | Python reference (recomputed) |
| `method_comparison.png` | Candidate bounce solvers M0 to M4 on the benchmark set. Top: deviation from the consensus of M1, M2 and M4; crosses mark failure, sentinel or negative "action". Bottom: Python wall time on a loaded machine, useful for relative comparison only. "SM*" marks points outside the controlled region. | `results/method_comparison.csv` |

## Phase diagrams

Common to all panels: colours give the status after the shooting fallback (green stability, yellow metastability, red
instability, dark grey non-perturbative, light grey Planck-scale dominated with no finite bounce, purple unresolved,
white invalid input $y_t(M_t)\le0$). Hatched yellow: no converged bounce, but metastable by the bound
$S\ge8\pi^2/(3|\lambda_{\min}|)$, which alone gives $\wp<1$ for every bounce scale up to $M_{\rm Pl}$ (interior
$\lambda$ minimum only). Black lines: $\lambda_{\min}=0$ and $\wp=1$ from the numerical bounce with $\Lambda_B=1/R$.
Star and grey ellipses: PDG 2026 masses with their joint $1\sigma$ and $2\sigma$ regions ($\Delta\chi^2=2.30$, $6.18$).
Prescription `cw1`, extended matching; away from the controlled region $[120,130]\times[166,182]$ GeV the matching is
extrapolated, so those areas are not physical predictions. The two scans are not stored in the repository (36 and
55 MB as CSV). They are regenerated with `python python/smvac/run_scan.py configs/full_plane.toml` (or
`configs/closeup.toml`) followed by `python scripts/fallback_shooting.py <scan> --matching extended`. Numbers quoted
below are in `results/phase_diagrams_summary.json`.

| file | caption | data |
|---|---|---|
| `phase_diagram_full_contours.png` | Phase diagram over $[0,250]^2$ GeV on a 0.5 GeV grid, with contours of constant numerical action $S$ (blue; interpolated in $1/S$). Inset: the measured point magnified, from the 0.05 GeV close-up. Of the 754 solver failures, the shooting fallback decides 730 and the action bound 23; one remains unresolved ($M_h=154$, $M_t=213$ GeV). | full-plane scan and `results/full_plane_cw1_fallback.csv`; close-up for the inset |
| `phase_diagram_closeup.png` | Close-up $[110,140]\times[160,185]$ GeV on a 0.05 GeV grid, with the same physics as the full plane. Of the 4,433 solver failures, the shooting fallback decides 4,417 and the action bound 7. Nine isolated cells on the edge of the Planck-scale dominated region remain unresolved: there the minimum of $\lambda$ lies at $10^{18.9}$ GeV, just below $M_{\rm Pl}$, and neither the solvers nor the action bound decide them. | close-up scan and `results/closeup_cw1_fallback.csv` |
| `phase_diagram_closeup_contours.png` | The close-up with contours of constant $S$. | as above |
