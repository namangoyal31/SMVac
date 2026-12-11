# Results

The controlled region is $M_h\in[120,130]$ GeV, $M_t\in[166,182]$ GeV, scanned on a 0.1 GeV grid (16,261 points
per prescription). The two controlled scans and the exploratory scan were made with uncommitted changes on top of
development commit `bb4b5b7`, which is not in the published history (their `git_commit` ends in `-dirty`);
rerunning 50 random points of each controlled scan with the released code on Windows reproduces all 100 rows
exactly, so the largest difference in $S_{\rm num}$ is zero at the 15 significant digits stored. The numbers below
come from the stored outputs in `results/`, mainly through four scripts. The methods are in [METHODS.md](METHODS.md)
and the figure captions in [figures/README.md](../figures/README.md).

* `scripts/analyze_scans.py` → `results/summary.json`;
* `scripts/analyze_near_critical.py` → `results/near_critical_summary.json`;
* `scripts/compare_approximations.py` → `results/approximation_comparison.json`;
* `scripts/make_phase_diagrams.py` → `results/phase_diagrams_summary.json` (section 6).

![Phase diagram of the controlled region](../figures/phase_diagram_controlled.png)

The table counts points by status for prescription `cw1`, after the shooting fallback. No unresolved points remain.

| status | points |
|---|---|
| stable | 5117 |
| metastable | 7130 (7052 by collocation; 78 by shooting, all Planck-sensitive) |
| unstable | 3555 |
| no finite bounce (Planck plateau; metastable by $S\ge S_{\rm FL}$, section 5) | 459 |

For `tree` the counts are 5067 stable, 7519 metastable and 3675 unstable, with no failures and no Planck-sensitive
points. The boundaries at $M_h=125.2$ GeV are:

| boundary | `cw1` | `tree` |
|---|---|---|
| absolute stability, $\lambda_{\min}=0$ | $M_t=171.144$ GeV | 171.094 GeV |
| metastability, $\wp=1$, numerical bounce | $M_t=178.604$ GeV | 178.484 GeV |

## 1. How accurate is the literature approximation $S_{\rm FL}=8\pi^2/(3|\lambda_{\min}|)$?

![Error scaling](../figures/analytic_error_scaling.png)

* It is a lower bound, and it holds at every scan point.
* In the bulk of the metastable and unstable region it underestimates the action by $3.1\times10^{-4}$ to
  $1.7\times10^{-3}$ relative. The bulk means $S<5000$, which is 9,971 points.
  - The error follows the first-order law of Espinosa (2020),
    $(S-S_{\rm FL})/S_{\rm FL}\to\frac{13}{72}\lambda''_{\min}/|\lambda_{\min}|$, as the wall thickens.
  - On the parabolic model the ratio of the two is 0.99992 at $q=1000$, 0.99925 at $q=100$ and 0.993 at $q=10$
    (`results/near_critical_summary.json`). The remainder matches Espinosa's second-order coefficient
    ([METHODS.md](METHODS.md), section 6.3).
* It degrades toward the absolute-stability boundary. For $S>10^4$ the median error is $6.6\times10^{-3}$. The
  maximum is 34% (`cw1`) and 50% (`tree`). There $|\lambda_{\min}|\to0$, the second minimum becomes nearly
  degenerate, and the bounce becomes thin-walled (section 4).
* Near the metastability boundary, where it matters for the classification ($450<S<650$), the absolute error is
  0.14–0.25 units of action. This moves the metastability boundary by only 0.0025 GeV in $M_t$.

## 2. All approximations on identical selections

All approximations are evaluated on the same points, the 21,626 standard-tier points of both controlled scans:
not Planck-sensitive, not reduced-accuracy, $\lambda''>0$. The error is $e=(S_{\rm est}-S_{\rm num})/S_{\rm num}$; an
infinite estimate counts as $|e|=\infty$. Entries are median $|e|$ / max $|e|$, from
`results/approximation_comparison.md`.

| estimate | bulk, $q\ge10$ (21,481 points) | $1\le q<10$ (118) | near-critical, $0.1\le q<1$ (27) | all (21,626) |
|---|---|---|---|---|
| $S_{\rm FL}$ (lower bound) | $3.8\times10^{-4}$ / 0.018 | 0.025 / 0.144 | 0.226 / 0.504 | $3.9\times10^{-4}$ / 0.504 |
| $S_{\rm E1}$ (first order) | $9.2\times10^{-6}$ / $2.9\times10^{-4}$ | $3.0\times10^{-4}$ / $3.4\times10^{-3}$ | $8.5\times10^{-3}$ / **0.0154** | $9.2\times10^{-6}$ / **0.0154** |
| $S_{\rm E2}$ (second order) | $9.3\times10^{-6}$ / $4.2\times10^{-4}$ | $5.7\times10^{-4}$ / $7.3\times10^{-3}$ | 0.021 / 0.212 | $9.3\times10^{-6}$ / 0.212 |
| $S_{\rm curv}$ (resummed) | $9.1\times10^{-6}$ / $1.0\times10^{-4}$ | $3.4\times10^{-4}$ / 0.034 | 0.110 / $\infty$ (1 point) | $9.1\times10^{-6}$ / $\infty$ |
| $S_{\rm CGM}$ (variational) | $2.1\times10^{-7}$ / $4.7\times10^{-4}$ | $9.2\times10^{-4}$ / 0.039 | 0.121 / $\infty$ (1 point) | $2.1\times10^{-7}$ / $\infty$ |

* The $S_{\rm E1}$ maximum (+1.54%) lies at $(M_h,M_t)=(124.1,170.6)$ GeV (`cw1`, $q=0.338$). The single infinite
  case of $S_{\rm curv}$ and $S_{\rm CGM}$ is at $(120.1,168.5)$ GeV (`tree`, $q=0.173$); the largest finite errors are
  42% and 46%.
* In the bulk, $S_{\rm CGM}$ is the most accurate typical estimate. Formulas that use only $\lambda''$ are limited to
  about $10^{-5}$ by the cubic and higher terms of $\lambda(\ln\phi)$.
* Near criticality, $S_{\rm E1}$ is the most accurate.
* No estimate is uniformly best.
* $S_{\rm CGM2}$ exists only on the near-critical study (section 4).
* On the exploratory scan (1,699 standard-tier points, $q\ge2.9$, uncontrolled inputs), the maximum errors are 6.0%
  ($S_{\rm FL}$), 0.23% ($S_{\rm E1}$), 0.37% ($S_{\rm E2}$), 0.28% ($S_{\rm curv}$) and 0.57% ($S_{\rm CGM}$).

![Maps of the approximation errors over the controlled region](../figures/analytic_vs_numerical_maps.png)

## 3. What dominates the uncertainty of the decay criterion?

| effect | kind | size | shift of the $\wp=1$ boundary at $M_h=125.2$ GeV |
|---|---|---|---|
| FL approximation of the bounce action | approximation | 0.14–0.25 units of $S$ near the metastability boundary ($450<S<650$) | −0.0025 GeV |
| identification of the bounce scale ($\Lambda_B=\arg\min\lambda$ vs $1/R$) | theoretical (RG improvement) | median 7.3 units in the threshold | −0.094 GeV |
| prescription `cw1` vs `tree` | theoretical (RG improvement) | 2.6–5% of $S$ (minimum and 90th percentile over the 10,607 common bounce points; median 2.7%, maximum 97%) | −0.12 GeV |
| numerical uncertainty of the reference | numerical | $\lesssim10^{-9}$ relative | negligible |

For the tree-level decay criterion, then, the approximation error of the standard analytical formula is
negligible compared with the scale-identification and prescription ambiguities of RG improvement. Those
ambiguities are, in turn, formally of the order of the omitted one-loop determinant.

## 4. Near criticality: which closed forms survive, and why the resummed and variational ones fail

![Approach to the absolute-stability boundary](../figures/near_critical.png)

The approach to the absolute-stability boundary was studied on two families:

* a parabolic model $\lambda=\lambda''[\frac12(x-x_0)^2-q]$ with $q$ from 1000 down to 0.05;
* four SM lines at fixed $M_h$, with $M_t=M_t^{\rm crit}+\delta$ and $\delta=10^{-4}$–$3$ GeV: `cw1` at
  $M_h=120$, 125.15 and 128 GeV, and `tree` at 125.15 GeV.

The finiteness criterion and the study design are in [METHODS.md](METHODS.md), sections 6.4 and 6.5.

| estimate | $\lvert e\rvert$ first reaches 1% at | … 10% at | finite for | thick-wall error |
|---|---|---|---|---|
| $S_{\rm FL}$ (bound) | $q=17.8$ ($\delta=0.13$ GeV) | $q=1.55$ (0.011 GeV) | all $q$ (error < 100%) | $\frac{13}{72}q^{-1}$ (Espinosa 2020) |
| $S_{\rm E1}$ (first order, Espinosa 2020) | $q=0.72$ (model) | $q=0.05$ (model) | all $q$ | $0.0136\,q^{-2}$ (Espinosa eq. 6.5) |
| $S_{\rm CGM}$ (FL trial) | $q=2.06$ (0.015 GeV) | $q=0.64$ (0.0046 GeV) | $q>13/72$ | $0.046\,q^{-2}$ $=(13/72)^2-c_2$ |
| $S_{\rm CGM2}$ (two-parameter trial) | $q=0.93$ (0.0069 GeV) | $q=0.30$ (0.0022 GeV) | $q>3/32$ | $0.010\,q^{-2}$ (fit) |

* The $q$ values are from the idealised parabolic model.
* The $\delta$ values are from the SM `cw1` line at $M_h=125.15$ GeV, where $q\approx141\,\delta/{\rm GeV}$; the
  other lines agree after rescaling by $q/\delta$.
* On the SM lines, $S_{\rm E1}$ stays within 1.7% for $q\ge0.097$ ($\delta\ge0.7$ MeV).
* For quadratic $\lambda$, $S_{\rm curv}=S_{\rm CGM}$; in the SM the thresholds of $S_{\rm curv}$ are within 15% of
  those of $S_{\rm CGM}$.

* One parameter, $q$, controls the regime. Away from the Planck plateau, $S/S_{\rm FL}-1$ in the SM equals the model
  value at the same $q$ to 2–3%. This holds along the lines and over all 21,626 standard-tier points of both
  controlled scans. The model thresholds therefore transfer directly to the SM.
* $S_{\rm CGM}$ is less accurate than the bound $S_{\rm FL}$ for $q<0.39$ ($\delta<0.003$ GeV), and $S_{\rm CGM2}$
  for $q<0.16$ ($\delta<0.0013$ GeV). The bound's error is capped at 100%, while the upper estimates diverge.
  $S_{\rm E1}$ is more accurate than every other estimate at all model points with $q\le0.5$.
* The divergence has a simple mechanism. A trial of fixed shape $g$ samples field values with a fixed spread. With
  the weight $g^4r^3dr$, its estimate is finite only if $\frac12{\rm Var}(\ln g)<q$ (exact for quadratic $\lambda$).
  - For the FL shape this gives $13/72$. For the two-parameter family the minimum over $n$ is $3/32$, reached as
    $n\to\infty$.
  - Every member of both families has a tail $h(R/r)^2$ tied to its core value $h$. That tail always samples
    fields below the window where $\lambda<0$.
  - The exact bounce has $\frac12{\rm Var}_b(\ln\phi)<q$ at every $q$: as $q\to0$ it forms a flat core and a
    thin wall with a much weaker tail ([figure](../figures/variational_failure.png)).
  - Curing the divergence would need a trial family with at least a third, tail-decoupling parameter. None is
    implemented.
* In the crossover window $0.05\lesssim q\lesssim1$:
  * The resummed and variational estimates fail there, and so does the second-order truncation (an asymptotic
    series).
  * The unresummed first-order formula $S_{\rm E1}$ does not fail: $\le2.7\%$ on the model for $q\ge0.1$, and
    $\le1.7\%$ on the SM lines for $q\ge0.097$. This accuracy is empirical, with no theoretical error control.
    $S_{\rm E1}$ degrades to −10% at $q=0.05$ (model) and −15% at $q=0.044$ (SM).
  * The leading-order Coleman thin-wall action is too small by a factor 15.7 at $q=0.15$ and 4.2 at $q=0.05$, and
    it lies even below the lower bound for $q>0.056$.
  * Where a controlled answer is needed in this window, the numerical solution is the reference.
* $S\propto\delta^{-1.01}$ for $\delta=1$–$3$ GeV (thick wall). The local exponent steepens to $-1.43$ (`cw1` and
  `tree`, 125.15) and $-1.69$ (`cw1`, 120) at the smallest solved $\delta$.
* The practical relevance is small. The estimates err by more than 1% only where $S>3\times10^4$, far from the
  metastability boundary ($S\approx560$). At the central inputs of Buttazzo et al. ($\delta=2.2$ GeV, $q=258$)
  $S_{\rm FL}$ is low by $7\times10^{-4}$.

![Why the variational estimates fail near criticality](../figures/variational_failure.png)

## 5. Planck plateau, solver failures and Planck sensitivity

* For `cw1` and $M_h\gtrsim127$ GeV, the minimum of $\lambda_{\rm eff}$ lies at, or within 0.22 decades below,
  $M_{\rm Pl}$.
  - With couplings frozen above $M_{\rm Pl}$, $\lambda$ rises by at most $7\times10^{-6}$ before the plateau.
  - At 459 controlled points (177 with the minimum on the boundary, 282 just below it), no finite-action bounce
    exists. The infimum $8\pi^2/(3|\lambda(M_{\rm Pl})|)\le1.024\,S_{\rm FL}$ is approached only by bubbles
    escaping into the plateau.
  - All have $S_{\rm FL}\ge1301$. The bound applies to bounces, and to the mountain-pass barrier of any escape path,
    not to arbitrary configurations ([METHODS.md](METHODS.md), section 5). Hence the barrier exceeds the $\wp=1$
    threshold $S=559.3$, under three assumptions: the frozen-coupling potential, $\Lambda_B\le M_{\rm Pl}$, and the
    semiclassical tree-level treatment. On those assumptions the points are metastable.
  - This conclusion, and the existence or absence of a bounce itself, depend entirely on freezing the couplings
    above $M_{\rm Pl}$. Their lifetime is not an SM prediction.
  - Along `cw1`, $M_h=128$ GeV, this covers the entire near-critical region ($\delta\le0.83$ GeV). The analytical
    estimates cannot be assessed there.
* Another 78 points have finite bounces centred above $M_{\rm Pl}$ ($\phi(0)=10^{19.15}$–$10^{20.74}$ GeV).
  Collocation fails on the kink there. Shooting (M1 and M2 agreeing to $5\times10^{-10}$) solves them. They are
  accurate numerically, but they too depend on the freezing.
* Genuine numerical failures remain only in the deep thin-wall regime $q\lesssim0.05$ ($S\gtrsim5\times10^7$) of the
  near-critical lines. There neither collocation nor shooting converges. These points are not Planck-sensitive. By
  the same barrier bound and assumptions they are metastable ($S_{\rm FL}>1.1\times10^7$).

## 6. Phase diagrams of the $(M_h,M_t)$ plane

Two scans map the plane beyond the controlled region (`configs/full_plane.toml`, `configs/closeup.toml`, both
`cw1`): the full $[0,250]^2$ GeV plane on a 0.5 GeV grid (250,500 points), and the close-up
$[110,140]\times[160,185]$ GeV on a 0.05 GeV grid (301,101 points). The full plane is the main figure of the
[README](../README.md); the captions are in [figures/README.md](../figures/README.md). The numbers below are in
`results/phase_diagrams_summary.json`.

![Close-up of the phase diagram](../figures/phase_diagram_closeup.png)

Both scans use the `extended` matching. $\lambda(M_t)$ follows the tree-level shape $M_h^2/(2v^2)$, normalised to the
fit of Buttazzo et al. at $M_h=125.15$ GeV, and the other couplings use their linear fits. Inside the controlled
region the two matchings agree: at $M_h=125.2$ GeV the close-up gives $\lambda_{\min}=0$ at $M_t=171.144$ GeV and
$\wp=1$ at 178.604 GeV, as the controlled scan does. Outside that region the inputs are extrapolated, so the full
plane illustrates the model and is not a physical prediction.

Counts after the shooting fallback and the action bound:

| status | full plane | close-up |
|---|---|---|
| stable | 94,283 | 132,697 |
| metastable (numerical bounce) | 13,726 | 68,674 |
| metastable by the action bound (hatched) | 23 | 7 |
| unstable | 31,414 | 75,345 |
| no finite bounce (Planck-scale dominated) | 20,361 | 24,369 |
| non-perturbative | 86,183 | 0 |
| invalid input, $y_t(M_t)\le0$ | 4,509 | 0 |
| unresolved | 1 | 9 |

* Of the 754 (full plane) and 4,433 (close-up) collocation failures, the shooting fallback decides 730 and 4,417.
* Where neither solver converges, a point with $\lambda_{\min}<0$ whose variational optimum lies at finite field is
  metastable if $S_{\rm FL}>559.3$: the bound $S\ge S_{\rm FL}$ then gives $\wp<1$ for every bounce scale up to
  $M_{\rm Pl}$ (section 5). This decides 23 and 7 points.
* The 10 unresolved points lie on the edge of the Planck-dominated region, with the minimum of $\lambda$ at
  $10^{18.8}$–$10^{18.9}$ GeV, just below $M_{\rm Pl}$.

The PDG 2026 values $M_h=125.13\pm0.11$ GeV and $M_t=172.60\pm0.27$ GeV are drawn with the joint $1\sigma$ and
$2\sigma$ regions of two independent Gaussian measurements ($\Delta\chi^2=2.30$ and 6.18).

* All 229 close-up grid points inside the $2\sigma$ region are metastable, with $S=1915$–$5003$
  ($\wp=10^{-1938}$–$10^{-597}$).
* At the central values $S=2778$, $\wp=10^{-971}$ and $\Lambda_I=10^{11.5}$ GeV.
* These are statements of the tree-level scheme ([METHODS.md](METHODS.md), section 7). The uncertainty of
  $\alpha_s$ is not included.

The analytical approximations across the plane:

* Over the full plane the error of $S_{\rm FL}$ exceeds 1% only where $S\ge5574$ ($\wp<10^{-2240}$), and 10% only
  where $S\ge54007$. Around $\wp=1$ ($450<S<650$) it is below $10^{-3}$.
* With the bounce scale $\Lambda_B=1/R$, classifying by $S_{\rm FL}$ instead of the numerical action changes the
  class of 4 of the 45,140 full-plane bounce points (21 of 144,019 in the close-up), all next to $\wp=1$.
* With the literature scale $\Lambda_B=\arg\min\lambda$, 122 (close-up: 1,004) points change class. The difference
  comes from the scale identification (section 3), not from the action.
