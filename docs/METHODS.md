# Methods

This document defines the problem SMVac solves, the numerical method and its per-point uncertainty, the decay
criterion, and the analytical approximations compared with the numerical solution. The results are in
[RESULTS.md](RESULTS.md). Units are $\hbar=c=1$, with masses and field values in GeV.

## 1. Problem definition

For SM inputs $(M_h,M_t,\alpha_3(M_Z))$, problem P is:

1. Compute the MS-bar couplings at $\bar\mu=M_t$ from the NNLO fits of Buttazzo et al. (2013), eqs. (55)–(60).
2. Evolve them with the three-loop SM RGEs (their App. B; four-loop QCD) to $M_{\rm Pl}=1.22\times10^{19}$ GeV, the
   non-reduced Planck mass, and freeze them above.
3. Build the RG-improved quartic $\lambda_P(\phi)$ at $\bar\mu=\phi$ in one of two prescriptions: `cw1`, the
   one-loop Coleman–Weinberg $\lambda_{\rm eff}$ of section 2, or `tree`, the MS-bar $\lambda(\bar\mu=\phi)$.
4. If $\min_\phi\lambda_P\ge0$, the vacuum is absolutely stable. Otherwise, compute the O(4) bounce action $S$ of
   $V=\lambda_P(\phi)\phi^4/4$ in flat space, its scale $\Lambda_B=1/R$, and the decay probability $\wp$ in our past
   light cone (section 5). The vacuum is metastable if $\wp<1$ and unstable otherwise.

Conventions follow Buttazzo et al. (2013): $V=-\tfrac12m^2|H|^2+\lambda|H|^4$, so $M_h^2=2\lambda v^2$ at tree level,
with $v=246.22$ GeV, and $V(h)\simeq\lambda_{\rm eff}(h)\,h^4/4$ for $h\gg v$. The RG time is $t=\ln\bar\mu^2$, starting
at $t_0=2\ln M_t$. Gauge and Yukawa beta functions are $\beta_{x^2}=dx^2/d\ln\bar\mu^2$ with loop factors
$(16\pi^2)^n$, and $x$ evolves through $dx/dt=\beta_{x^2}/(2x)$. $g_1$ is GUT-normalised, $g_1^2=\tfrac53g_Y^2$. The
scheme is MS-bar, with six active quark flavours from $\bar\mu=M_t$. The false vacuum is at $\phi=0$: the electroweak
mass term is dropped.

Each point gets one status:

| status | condition |
|---|---|
| stable | $\lambda_P\ge0$ up to $M_{\rm Pl}$ |
| metastable, unstable | a bounce exists, with $\wp<1$ or $\wp\ge1$ |
| no finite bounce | $\lambda_P<0$, but no finite-action bounce exists: the minimum of $\lambda_P$ lies on the frozen boundary at $M_{\rm Pl}$, or the shooting fallback finds only undershoots (section 3) |
| non-perturbative | $\lvert\lambda\rvert$ or $y_t$ exceeds $4\pi$ below $M_{\rm Pl}$ |
| invalid input | $M_t\le0$, $M_h<0$, or the matching gives $y_t(M_t)\le0$ |
| solver failure | no accepted numerical solution (section 3) |

A point is Planck-sensitive if its bounce has $\phi(0)>M_{\rm Pl}$ or the minimum of $\lambda_P$ lies on the frozen
boundary; such results depend on freezing the couplings. It has reduced accuracy if its solution meets only the
relaxed identity tolerance of section 3.

The controlled region is $M_h\in[120,130]$ GeV and $M_t\in[166,182]$ GeV, with $\alpha_3(M_Z)=0.1184$. The matching
formulas are first-order expansions about (125.15, 173.34) GeV. Quadratic terms, estimated from tree-level
relations, stay below the quoted theory uncertainty ($\sim3\times10^{-4}$ on $\lambda$) inside this window. The
exploratory and phase-diagram scans extend beyond it with the `extended` matching. There the inputs are
extrapolated, so those results illustrate the model and are not physical predictions.

Non-SM operators are not part of P. A deformation $c_6\phi^6/(6\Lambda^2)$ exists only as an opt-in option
(`bsm.phi6`); it is recorded in the metadata of every output and is not used in any result.

## 2. Potential and RG running

### Matching

The default matching, `buttazzo2013`, uses the linear NNLO fits of Buttazzo et al. (2013), eqs. (55)–(60), with
$\delta\alpha_3=(\alpha_3(M_Z)-0.1184)/0.0007$. For example, $\lambda(M_t)=0.12604+0.00206(M_h-125.15)-0.00004(M_t-173.34)$
(eq. 55) and $y_t(M_t)=0.93690+0.00556(M_t-173.34)-0.00042\,\delta\alpha_3$ (eq. 57). $y_b$ and $y_\tau$ are tree
level, $\sqrt2\,m/v$ with $m_b=4.0$ GeV and $m_\tau=1.777$ GeV; their impact is negligible ($y_b^2\sim5\times10^{-4}$).
The `extended` matching, used for scans far from the measured masses, gives $\lambda(M_t)$ the tree-level shape
$M_h^2/(2v^2)$, normalised to the fit at $M_h=125.15$ GeV; the other couplings keep their linear fits.

### RG evolution

The RGEs are those of Buttazzo et al. (2013), App. B, eqs. (96)–(103): three-loop gauge, $y_t$ and $\lambda$ beta
functions, two-loop $y_b$ and $y_\tau$, and the four-loop pure-QCD term in $\beta_{g_3^2}$, with coefficient
$-\beta_3(n_f=6)=-2472.28$ (van Ritbergen, Vermaseren and Larin 1997). Classical RK4 in $t$ at step 0.025 stores
values and exact derivatives at every node, so all couplings are interpolated with cubic Hermite polynomials
($C^1$, $O(\Delta t^4)$). `tests/test_rge.cpp` checks that the couplings at $M_{\rm Pl}$ reproduce Buttazzo et al.
eq. (61) to its quoted precision and that RK4 converges at fourth order. `tests/test_beta_functions.cpp` checks
loop-order power counting: with $g^2$, $y^2$ and $\lambda$ counted as degree one, every $n$-loop term has degree $n+1$.

### Effective quartic

For `cw1`, $\lambda_P$ is the one-loop Coleman–Weinberg correction in the large-field limit, evaluated at
$\bar\mu=h$:
$$\lambda_{\rm eff}(h)=\lambda+\frac{1}{16\pi^2}\Big[-3y_t^4\big(\ln\tfrac{y_t^2}{2}-\tfrac32\big)
+\tfrac38g_2^4\big(\ln\tfrac{g_2^2}{4}-\tfrac56\big)+\tfrac{3}{16}(g_2^2+g_Y^2)^2\big(\ln\tfrac{g_2^2+g_Y^2}{4}-\tfrac56\big)\Big]_{\bar\mu=h}.$$
This follows from $V_1=\sum_in_iM_i^4(\ln M_i^2/\bar\mu^2-c_i)/(64\pi^2)$ with $n_t=-12$, $n_W=6$, $n_Z=3$,
$c_t=3/2$ and $c_{W,Z}=5/6$ (Landau gauge, MS-bar), and with $M_Z^2=(g_2^2+g_Y^2)h^2/4$ as in eq. (106) of
Buttazzo et al. Relative to their eqs. (104)–(107), $\lambda_{\rm eff}$ omits:

* the field-renormalisation factor $e^{4\Gamma(h)}$ and the $2\Gamma$ shifts inside the logarithms;
* the Higgs and Goldstone term $3\lambda^2(4\ln\lambda-6+3\ln3)$, which is negligible near the instability;
* the two-loop correction $\lambda_{\rm eff}^{(2)}$;
* the quadratic term $-\tfrac12m^2h^2$, which is irrelevant for $h\gg v$.

The couplings are frozen outside $[\max(M_t,v),M_{\rm Pl}]$. As a function of $x=\ln(\phi/{\rm GeV})$, $\lambda_P$ is
represented by a Chebyshev series whose degree is raised until its tail falls below $10^{-14}$. Brent minimisation
and root finding give $\lambda_{\min}$, its position $x_{\min}$, and the instability scale where $\lambda_P$ turns
negative. An independent Python implementation (`python/smvac/reference/`: DOP853 RG integration, Chebyshev
potential, shooting and collocation solvers, analytical estimates) is the cross-check. `tests/test_rge.cpp` and
`tests/test_analytic.cpp` check $\lambda(M_{\rm Pl})$, $S_{\rm FL}$ and $S_{\rm CGM}$ of the C++ code against it to
$10^{-10}$.

## 3. Bounce equation and numerics

### Equation and identities

With $\tau=\ln r$, $f=r\phi$ and $x=\ln\phi$, the bounce equation $\phi''+3\phi'/r=V'(\phi)$ becomes
$$f''=f+f^3\,G(x),\qquad G=\lambda+\tfrac14\,\frac{d\lambda}{dx},\qquad x=\ln f-\tau,$$
with $f\sim e^{\pm\tau}$ at the two ends. The action is
$S=2\pi^2\int d\tau\,[\tfrac12(f'-f)^2+\tfrac14\lambda f^4]=T+V$. A solution satisfies two exact identities:
Derrick's $T+2V=0$, and the dilatation identity $\int(d\lambda/dx)\,f^4d\tau=0$. The mechanical energy
$E=\tfrac12f'^2-\tfrac12f^2-\tfrac14\lambda f^4$ obeys $dE/d\tau=\tfrac14\beta f^4$, with $\beta=d\lambda/d\ln\phi$;
the bounce is a homoclinic orbit of the $f$ equation.

For constant $\lambda<0$ the solutions form the Fubini–Lipatov family $\phi_R(r)=\sqrt{8/|\lambda|}\,R/(r^2+R^2)$, or
$f=\sqrt{2/|\lambda|}\,{\rm sech}(\tau-\tau_0)$, with $T=16\pi^2/(3|\lambda|)$ and $S_0=8\pi^2/(3|\lambda|)$ for every
$R$ (Fubini 1976; Lipatov 1977). The translation $\tau_0$ is the dilatation zero mode; running breaks the degeneracy,
and the dilatation identity selects $\tau_0$.

### Chebyshev collocation

The C++ solver (`src/bounce.cpp`) uses Chebyshev–Gauss–Lobatto collocation on $[\tau_c-L,\tau_c+L]$ with $L=15$,
centred on the initial guess, which is the Fubini–Lipatov profile placed by the variational estimate of section 6.2.
The Robin conditions $f'=+f$ (left) and $f'=-f$ (right) are the exact linear asymptotics; the neglected term $f^3G$ is
suppressed by $e^{-2|\tau-\tau_c|}$ relative to the linear one. The differentiation matrix and the Clenshaw–Curtis
weights follow Trefethen (2000). A damped Newton iteration solves the collocation equations (tolerance $10^{-14}$, at
most 60 steps).

Each point is solved at two resolutions, $N=256$ and 384 nodes. If the Derrick and dilatation residuals do not both
fall below $10^{-9}$, both resolutions are doubled (512 and 768). A solution that meets this tolerance is in the
standard tier. Otherwise the best pair is accepted with reduced accuracy if the residuals are below $10^{-5}$. This
happens when the bounce crosses the frozen-coupling kink at $M_{\rm Pl}$, where spectral convergence becomes
algebraic.

### Shooting fallback

Points where collocation fails are re-solved by `scripts/fallback_shooting.py` with the two shooting solvers of the
Python reference (`python/smvac/reference/bounce.py`). Both integrate with adaptive DOP853 and bisect on
$\ln\phi(0)$, separating overshoot from undershoot. M1 works in physical variables; M2 works in $(\tau,f)$, where
the end points are hyperbolic. A result is accepted if both solvers converge, $|S_{\rm M2}-S_{\rm M1}|<10^{-8}S$, and
$|{\rm Derrick}|<10^{-8}$ for both. A point has no finite bounce if every shot of both solvers undershoots and the
variational optimum runs to the edge of field space. Any other non-convergence or disagreement is a solver failure.

In the phase-diagram scans a remaining solver failure is decided by the action bound where possible. A point with
$\lambda_{\min}<0$ whose variational optimum lies at finite field is metastable if $S_{\rm FL}>559.3$, since then
$\wp<1$ for every bounce scale up to $M_{\rm Pl}$ (sections 5 and 6.1). Points this bound cannot decide stay
unresolved.

### Cross-checks

Five methods were run on the same benchmarks with the same representation of $\lambda(x)$
(`results/method_comparison.csv`, made by `scripts/method_comparison.py`; tables in
`results/method_comparison_tables.md`, made by `scripts/summarize_comparison.py`). The benchmarks are constant
$\lambda$ (exact answer known), the parabolic model $\lambda=\lambda_0+\tfrac12\lambda_2(x-x_0)^2$ with
$q=|\lambda_0|/\lambda_2$ from 250 down to 0.1, SM points in the controlled region, an approach to
$M_t^{\rm crit}=171.1193$ GeV at $M_h=125.15$ GeV, and two exploratory points.

| | method | formulation |
|---|---|---|
| M0 | construction of the original implementation: FL profile, first-order action, minimised over $R$ | not a solution of the bounce equation |
| M1 | overshoot/undershoot shooting, adaptive DOP853, bisection on $\ln\phi(0)$ | physical variables $s=r\phi_0$, $u=\phi/\phi_0$; tail correction $u\simeq C/s^2$ |
| M2 | the same, in scale-covariant variables | $\tau=\ln r$, $f=r\phi$; hyperbolic end points $e^{\pm\tau}$ |
| M3 | global collocation BVP (`scipy.solve_bvp`, 4th order, adaptive mesh) | $(\tau,f)$, Robin end conditions, FL initial guess |
| M4 | Chebyshev spectral collocation with damped Newton, adaptive $N$ | $(\tau,f)$, Robin end conditions, FL initial guess |

* M1, M2 and M4 agree to $\lesssim10^{-11}$ relative wherever all three converge; at the closest near-critical point
  ($M_t=M_t^{\rm crit}+0.003$ GeV, $S\approx2\times10^6$) the spread is $2\times10^{-10}$. On the parabolic model of
  section 6.5, M4 with adaptive $N$ and M2 agree to $1.1\times10^{-11}$ wherever M2 converges
  (`results/near_critical_summary.json`).
* M3 fails for every parabolic model with $q\le2.5$, for the two nearest near-critical SM points and for the
  exploratory point (60, 150) GeV. M0 is unbounded below: at $q=25$ it returns $-3.0\times10^{17}$.
* `tests/test_bounce.cpp` pins the C++ solver to the consensus of M1, M2 and M4, and checks that it reproduces
  $8\pi^2/(3|\lambda|)$ for constant $\lambda$ to $10^{-10}$.

![Bounce solvers M0 to M4 on the benchmark set](../figures/method_comparison.png)

![Numerical bounce profiles at the central inputs and near criticality](../figures/bounce_profiles.png)

## 4. Per-point uncertainty

Every accepted collocation solution carries the estimate
$$\delta S=|S_{N_2}-S_{N_1}|+\big(|D|+|\Delta|\big)\,|S|,$$
the change between the two resolutions plus the identity residuals times $S$. Here $D=(T+2V)/T$ is the Derrick
residual and $\Delta=\int\beta f^4d\tau\big/\int|\lambda|f^4d\tau$ the dilatation residual. The identities are
monitored, not imposed by the discretisation, so they test the solution. A shooting-fallback point carries
$|S_{\rm M2}-S_{\rm M1}|+|D_{\rm M2}|\,|S|$. Every scan output records $\delta S$. Over the controlled scans
(`results/summary.json`, made by `scripts/analyze_scans.py`):

| | `cw1` | `tree` |
|---|---|---|
| bounces from collocation | 10,607 | 11,194 |
| max $\delta S/S$, standard tier, not Planck-sensitive | $6.7\times10^{-10}$ | $1.1\times10^{-9}$ |
| max identity residual, same points | $5.0\times10^{-10}$ | $8.3\times10^{-10}$ |
| reduced-accuracy points | 164 | 0 |
| Planck-sensitive points | 351 | 0 |
| violations of $S_{\rm FL}\le S_{\rm num}\le S_{\rm CGM}$ | 0 | 0 |

The 78 bounces of the controlled `cw1` scan accepted by the shooting fallback, all Planck-sensitive, have
$|S_{\rm M2}-S_{\rm M1}|/S\le5.3\times10^{-10}$ and $|{\rm Derrick}|\le5.0\times10^{-10}$. $\delta S$ measures the
discretisation only. It does not cover the problem formulation, such as the potential and its inputs, which the tests
of section 2 check. Nor does it cover the scheme dependence of the decay criterion ([RESULTS.md](RESULTS.md),
section 3).

## 5. Decay criterion

Buttazzo et al. (2013), eqs. (80)–(82), give the decay probability in our past light cone:
$$d\wp=dt\,dV\,\Lambda_B^4e^{-S},\qquad\wp\simeq\frac{0.15}{H_0^4}\,\Lambda_B^4e^{-S},\qquad
H_0=67.4\ {\rm km\,s^{-1}Mpc^{-1}}.$$
The boundary $\wp=1$ is therefore $S=4\ln(\Lambda_B/H_0)+\ln0.15$. The classification uses the numerical action and
$\Lambda_B=1/R$, with $\ln R$ the value of $\tau$ at the maximum of $f$. For comparison, the decay probability is
also computed from $S_{\rm FL}$ with the literature scale $\Lambda_B=\arg\min\lambda$ (Buttazzo et al. eq. 81) and
with $\Lambda_B=1/R$ of the optimal Fubini–Lipatov trial of section 6.2.

For $\Lambda_B\le M_{\rm Pl}$, $\wp<1$ whenever $S>S_{\rm crit}=\ln0.15+4\ln(M_{\rm Pl}/H_0)=559.3$. This decides the
points without a finite bounce:

* The lower bound of section 6.1 holds for critical points; on arbitrary configurations the action is unbounded
  below. For any configuration with $V_{\rm int}<0$, the scale-maximised action satisfies
  $\max_aS(\phi_a)=T^2/(4|V_{\rm int}|)\ge S_{\rm FL}$, by the sharp Sobolev inequality.
* Every path from the false vacuum to a configuration with negative action crosses the Pohozaev manifold
  $T+2V_{\rm int}=0$, where $S=T^2/(4|V_{\rm int}|)$. The mountain-pass barrier therefore satisfies
  $S_{\rm barrier}\ge S_{\rm FL}$.
* With the semiclassical formula, the frozen-coupling potential and $\Lambda_B\le M_{\rm Pl}$, a point with
  $S_{\rm FL}>S_{\rm crit}$ is metastable.

At such a point the infimum of the action, $8\pi^2/(3|\lambda(M_{\rm Pl})|)$, is approached only by bubbles that
escape into the frozen plateau. The conclusion depends on freezing the couplings above $M_{\rm Pl}$ and on the
semiclassical, tree-level, non-gravitational treatment, so no SM prediction of the lifetime is made for these points.

## 6. Analytical approximations

Here $q=|\lambda_{\min}|/\lambda''_{\min}$, with $\lambda''=d^2\lambda/d(\ln\phi)^2$ at the minimum. Large $q$ means a
thick wall; $q\to0$ is the approach to the absolute-stability boundary.

| quantity | formula | source | nature |
|---|---|---|---|
| $S_{\rm FL}$ | $8\pi^2/(3\lvert\lambda_{\min}\rvert)$ | Fubini; Lipatov; Buttazzo et al. eq. (81) | lower bound on every finite-action bounce (section 6.1; method of Wipf 1985) |
| $S_{\rm E1}$ | $S_{\rm FL}\,(1+\frac{13}{72q})$ | Espinosa (2020), eq. (3.21) | first order in $1/q$; not a bound |
| $S_{\rm E2}$ | $S_{\rm FL}\,(1+\frac{13}{72q}+\frac{c_2}{q^2})$, $c_2=-0.013644$ | Espinosa (2020), eq. (6.5) | second order; exact coefficients only for $\lambda$ quadratic in $\ln\phi$ |
| $S_{\rm curv}$ | $S_{\rm FL}/(1-\frac{13}{72q})=8\pi^2/[3(\lvert\lambda_{\min}\rvert-\tfrac{13}{72}\lambda''_{\min})]$ | resummation of $S_{\rm E1}$ | not a bound; diverges at $q=13/72$ |
| $S_{\rm CGM}$ | $8\pi^2/(3\lvert\min_h\bar\lambda(h)\rvert)$, $\bar\lambda(h)=6\int_0^1w(1-w)\lambda(hw)dw$ | Fubini-weighted average of Espinosa (2020) eqs. (3.25)–(3.27), resummed; variational method of Wipf (1985) | upper estimate, a bound only if the Coleman–Glaser–Martin infimum is attained (section 6.2) |
| $S_{\rm CGM2}$ | $\min_{h,n}T^2/(4\lvert V\rvert)$ over $\phi=h(1+(r/R)^{2n})^{-1/n}$, $T=\frac{2\pi^2h^2}{n}B(2+\frac1n,\frac1n)$ | two-parameter trial family | as for $S_{\rm CGM}$ |

### 6.1 Lower bound

$S_{\rm FL}$ is a lower bound on the action of every finite-action O(4) bounce of $V=\lambda(\phi)\phi^4/4$:

* Any solution with finite kinetic energy satisfies the Pohozaev (Derrick) identity $T=-2V_{\rm int}$ in $d=4$, hence
  $S=T/2=T^2/(4|V_{\rm int}|)$.
* Pointwise $V\ge\lambda_{\min}\phi^4/4$ with $\lambda_{\min}<0$, so $|V_{\rm int}|\le\tfrac{|\lambda_{\min}|}{4}\int\phi^4$.
* The sharp Sobolev inequality in $\mathbb R^4$ (Aubin 1976; Talenti 1976) gives
  $\int\phi^4\le\frac{3}{32\pi^2}\big(\int|\nabla\phi|^2\big)^2=\frac{3}{8\pi^2}T^2$, with equality exactly for
  Fubini–Lipatov profiles. Combining these, $S\ge8\pi^2/(3|\lambda_{\min}|)$.

The assumptions are: (i) the bounce is a finite-action critical point, $\phi\in D^{1,2}(\mathbb R^4)$, with $\phi\to0$
at infinity, decaying like $r^{-2}$ with $|\nabla\phi|=O(r^{-3})$ (massless false vacuum), so that the boundary
terms of the Pohozaev argument vanish; (ii) $V(\phi)$ is continuous with a piecewise-continuous derivative, so the
kink at $M_{\rm Pl}$ is allowed; (iii) $\lambda_{\min}$ is the minimum of $\lambda(\phi)$ over the field range of the
bounce (the global minimum, including any frozen region, gives a weaker but valid bound); (iv) the false vacuum is
at $\phi=0$. No existence or uniqueness assumption is needed, and O(4) symmetry is not required. For the Higgs doublet the same
bound holds with $|\Phi|$, by Kato's inequality. Equality requires both the Fubini–Lipatov profile and
$\lambda\equiv\lambda_{\min}$ on $(0,\phi(0)]$, so the inequality is strict for any running $\lambda$.

The method is that of Wipf (1985), who combined the Coleman–Glaser–Martin characterisation with Hölder–Young and
Sobolev inequalities with the sharpest constants. Sato and Takimoto (2018) give the general bound
$S\ge24/\lambda_{\rm cr}$, with $\lambda_{\rm cr}=\max[-4V/|\phi|^4]$, for multi-field potentials; for the class
considered here the sharp Sobolev constant gives the stronger $8\pi^2/3\simeq26.3$. Di Luzio, Isidori and Ridolfi
(2016) note that $8\pi^2/(3|\lambda(1/R)|)$ acts as a lower bound for the SM bounce with running $\lambda$, and solve
the same tree-level bounce numerically at the central SM point.

### 6.2 Variational upper estimate

Coleman, Glaser and Martin (1978) characterise the least-action bounce in $d\ge3$ as the minimiser of
$T^2/(4|V_{\rm int}|)$ over configurations with $V_{\rm int}<0$. The resulting upper estimate is a bound only if this
infimum is attained by the least-action bounce. Coleman, Glaser and Martin establish attainment under conditions on
$V$ that were not checked for the RG-improved potential, and attainment fails in the scale-invariant degenerate
case. Inserting the Fubini–Lipatov shape $\phi=h\,R^2/(r^2+R^2)$ and changing variables to $w=R^2/(r^2+R^2)$ gives
$$\frac{8\pi^2}{3\,|\min_\phi\lambda(\phi)|}\;\le\;S_b\;\le\;\frac{8\pi^2}{3\,|\min_h\bar\lambda(h)|},\qquad
\bar\lambda(h)=6\int_0^1w(1-w)\,\lambda(hw)\,dw.$$
The left inequality is the bound of section 6.1; the right one requires attainment. Both sides are one-dimensional
minimisations of smooth functions, with no ODE solve and no assumption of slow running. For constant $\lambda$ they
coincide with $S_0$. The variational use of the Coleman–Glaser–Martin characterisation is due to Wipf (1985).
$\bar\lambda(h)$ is the first-order average over the Fubini bounce of Espinosa (2020), eq. (3.25), and $S_{\rm CGM}$
is the resummed form of his first-order action, eq. (3.27). Every scan point is checked against both bounds.

### 6.3 Thick-wall expansion (Espinosa 2020)

The perturbative treatment of the running-coupling bounce about the Fubini instanton is due to Espinosa (2020). It
contains the scale identification $\phi_0=\mu_0e^{5/6}$, the Fubini-weighted first-order average, the coefficient
equivalent to $13/72$ and the second-order correction. Notation map (flat space, $\kappa=0$):

| Espinosa (2020) | SMVac | statement |
|---|---|---|
| $V=\frac14\lambda(\phi)\phi^4$ (3.1) | $V=\lambda_P(\phi)\phi^4/4$ | same problem: tree-level bounce of the RG-improved quartic |
| $\lambda(\phi)=-\lambda_0+\frac12\beta'_\lambda\ln^2(\phi/\mu_0)$ (3.3) | $\lambda=\lambda''[\frac12(x-x_0)^2-q]$, $x=\ln\phi$ | $\lambda_0=\lvert\lambda_{\min}\rvert$, $\beta'_\lambda=\lambda''_{\min}$, $\mu_0=e^{x_0}$, $q=\lambda_0/\beta'_\lambda$ |
| $\int\phi_B^4\beta_\lambda(\phi_B)r^3dr=0$ (3.23) | $\int(d\lambda/dx)f^4d\tau=0$ | dilatation (Affleck) identity |
| $\phi_0=\mu_0e^{5/6}$ (3.17) | optimal $\ln h=x_{\min}+\frac56$ of the FL trial | first-order scale identification |
| $\langle f\rangle_{\phi_0}=6\int_0^1x(1-x)f(x\phi_0)dx$ (3.25) | $\bar\lambda(h)=6\int_0^1w(1-w)\lambda(hw)dw$ | Fubini-weighted average |
| $S\simeq\langle8\pi^2/(3\lvert\lambda(\phi)\rvert)\rangle_{\phi_0}$, expanded (3.27)–(3.29) | $S_{\rm CGM}=8\pi^2/(3\lvert\min_h\bar\lambda\rvert)$; for quadratic $\lambda$, $S_{\rm curv}$ | resummed forms of the first-order result |
| $S=\frac{8\pi^2}{3\lambda_0}+\frac{13\pi^2}{27\lambda_0^2}\beta'_\lambda$ (3.21) | $S_{\rm E1}\equiv S_{\rm FL}\,(1+\frac{13}{72q})$ | identical, since $\frac{13\pi^2/27}{8\pi^2/3}=\frac{13}{72}$ |
| $O(\beta'^2)$ term of (6.5) with $L_0=\frac56$, $K_0=0.118718$ | $S_{\rm E2}\equiv S_{\rm FL}(1+\frac{13}{72q}+\frac{c_2}{q^2})$, $c_2=-0.013644$ | second order; the $O(\beta')$ shift of $L_0$ enters only at third order |

`scripts/compare_approximations.py` evaluates $c_2$ from eq. (6.5). On the parabolic-model data
(`results/near_critical_model.csv`), the residual after the first-order term, $[(S/S_{\rm FL}-1)-\frac{13}{72q}]\,q^2$,
is −0.01363, −0.01361, −0.01355 and −0.01333 at $q=1000$, 300, 100 and 30: it approaches $c_2$ with an $O(1/q)$
trend. This tests the numerical solution against an independent analytic result through second order;
`python/tests/test_approximation_comparison.py` tests the scaling. The implied coefficient of the resummed and
variational forms is $(S_{\rm CGM}-S)/S\to[(13/72)^2-c_2]/q^2=0.0462/q^2$.

### 6.4 Finiteness of fixed-shape estimates, and the thin wall

Take a trial $\phi=h\,g(r/R)$ of fixed shape $g$. Maximising $S=TR^2+VR^4$ over the size $R$ gives $T^2/(4|V|)$, with
$V=\tfrac{\pi^2}{2}h^4R^4\int\lambda(\ln h+\ln g)\,g^4s^3ds$. The estimate is finite only if $V<0$ for some $h$. For a
quadratic minimum, $\lambda=\lambda''\,[\tfrac12(x-x_{\min})^2-q]$, write $\langle\cdot\rangle$ for the average over
the weight $g^4s^3ds$. Then $V\propto\tfrac12\langle(\ln h+\ln g-x_{\min})^2\rangle-q$, which is minimised at
$\ln h=x_{\min}-\langle\ln g\rangle$. Hence
$$\min_hV<0\iff q>q_c[g]\equiv\tfrac12\,{\rm Var}_g(\ln g).$$
Every fixed-shape estimate becomes infinite at a finite $q_c$, which depends only on the spread of the field values
the shape samples. This elementary lemma holds exactly for $\lambda$ quadratic in $\ln\phi$; in the SM the cubic
terms shift the poles slightly.

* FL shape ($S_{\rm CGM}$): the weight is $6w(1-w)\,dw$, with $\langle\ln w\rangle=-\tfrac56$ and
  $\tfrac12{\rm Var}=\tfrac{13}{72}\approx0.181$. Exactly, $S_{\rm CGM}=8\pi^2/[3\lambda''(q-13/72)]$, and $S_{\rm curv}$
  is the same expression for quadratic $\lambda$.
* Two-parameter family ($S_{\rm CGM2}$, $w_n=(1+s^{2n})^{-1/n}$): under the weight $w^4s^3ds$, $t=s^{2n}$ follows a
  beta-prime distribution $\beta'(\frac2n,\frac2n)$, so $1/(1+t)\sim{\rm Beta}(\frac2n,\frac2n)$ and
  $\ln w=\frac1n\ln\frac1{1+t}$. This gives $q_c(n)=[\psi'(2/n)-\psi'(4/n)]/(2n^2)$, with $\psi'$ the trigamma
  function. $q_c(n)$ decreases strictly: $13/72$ at $n=1$, $1/8$ at $n=2$, and $3/32=0.09375$ as $n\to\infty$. The
  limit member $w=\min(1,s^{-2})$, a flat core joined to the FL tail $h(R/r)^2$, puts half its weight at $\ln w=0$ and
  half in the tail, where $\ln w$ is distributed as $-{\rm Exp}(2)$, so ${\rm Var}=\tfrac3{16}$ and
  $S_\infty=4\pi^2/[\lambda''(q-3/32)]$ at $\ln h=x_{\min}+\tfrac14$. So $S_{\rm CGM2}=\infty$ for $q\le3/32$: the
  shape parameter moves the pole from $13/72$ to $3/32$ but does not remove it.
* The exact bounce has no such threshold. Derrick's identity gives $V=-T/2<0$. The dilatation identity
  $\int\lambda'f^4d\tau=0$ gives $\langle\ln\phi\rangle_b=x_{\min}$ exactly for quadratic $\lambda$, with
  $\phi^4r^3dr=f^4d\tau$. Together,
  $$S_b=\tfrac{\pi^2}{2}\,\lambda''\,M\,\big(q-\tfrac12{\rm Var}_b(\ln\phi)\big),\qquad M=\int f^4d\tau,$$
  so the bounce always has $\tfrac12{\rm Var}_b<q$. As $q\to0$ it concentrates its $\phi^4r^3$ weight at one field
  value, with a flat core and a thin wall.
* Every member of both trial families has the tail $h(R/r)^2$, whose amplitude is fixed by the core value $h$. That
  tail always carries a finite fraction of the weight (one half as $n\to\infty$) at field values below the window
  where $\lambda<0$. The near-critical bounce drops across its wall to a tail of much smaller amplitude
  (`figures/variational_failure.png`). Following it would need a family with at least a third shape parameter that
  decouples the tail amplitude from the core. None is implemented.

For the parabolic model the leading-order Coleman (1977) thin-wall action is
$S_{\rm TW}=27\pi^2\sigma^4/(2\varepsilon^3)=0.0812/(\lambda''q^3)$, with $\sigma=\sqrt{\lambda''}\phi_-^3/18$ and
$\varepsilon=q\lambda''\phi_-^4/4$. The massless false vacuum gives the wall a power-law tail, which slows the
approach to the thin-wall limit.

### 6.5 How the comparison is evaluated

`scripts/compare_approximations.py` post-processes the stored datasets only; no solver is run. The error is
$e=(S_{\rm est}-S_{\rm num})/S_{\rm num}$. Medians and percentiles are empirical, without interpolation, and an
infinite or undefined estimate at a solved point counts as $|e|=\infty$. Within each dataset every approximation is
evaluated on the same points: for the scans, the standard tier (points with a numerical action, $\lambda''>0$, not
Planck-sensitive and not reduced accuracy); for the near-critical SM lines, all solved points; for the parabolic
model, all 17 points.

The near-critical study (`scripts/near_critical.py`, `scripts/analyze_near_critical.py`) uses two families:

* the parabolic model $\lambda=\lambda''[\tfrac12(x-x_0)^2-q]$ with 17 values of $q$ from 1000 down to 0.05; the
  reference is the Python M4 with adaptive $N$ (256 for $q\ge1$, up to 1024 for $q\le0.1$), cross-checked by M2
  wherever M2 converges ($q\ge0.085$);
* four SM lines at fixed $M_h$, with $M_t=M_t^{\rm crit}+\delta$ and $\delta=10^{-4}$–$3$ GeV (17 points per line):
  `cw1` at $M_h=120$, 125.15 and 128 GeV, and `tree` at 125.15 GeV. $M_t^{\rm crit}$, where $\min\lambda_P=0$, is
  168.5030, 171.1193, 172.5079 and 171.0689 GeV respectively. On these lines the numerical solution comes from
  `build/smvac_point`, with the shooting fallback where collocation fails.

## 7. Limitations

* The action is tree level; the one-loop fluctuation determinant is not computed. Its effect on the decay exponent,
  and the prescription dependence it would cancel (`cw1` versus `tree`, and the identification of $\Lambda_B$), are
  larger than the approximation errors quantified here.
* The linear NNLO matching fits restrict controlled statements to the controlled region. The exploratory scan and the
  phase diagrams outside that region are extrapolations.
* $\lambda_{\rm eff}$ has no two-loop terms and no $e^{4\Gamma}$, so absolute-stability boundaries differ slightly
  from Buttazzo et al. eq. (64).
* Points whose bounce reaches $\phi\gtrsim M_{\rm Pl}$, and the points without a finite bounce, depend on the
  arbitrary freezing of the couplings above $M_{\rm Pl}$; they are flagged. Gravitational corrections, of order
  $\delta S_G=256\pi^3\Lambda_B^2/(45|\lambda|M_{\rm Pl}^2)$ (Buttazzo et al. §6.3), are not included.
* For $q\lesssim0.05$ ($S\gtrsim5\times10^7$) neither the collocation solver nor the shooting fallback converges on
  the SM lines. Only the lower bound is available there.
* The finiteness criterion and the exact-bounce identity hold for the idealised potential quadratic in $\ln\phi$.
  Statements about the SM rest on the numerical data.
* SMVac does not compute the one-loop decay rate of Buttazzo et al. (2013), Isidori, Ridolfi and Strumia (2001) or
  later work (Chigusa, Moroi and Shoji 2017; Andreassen, Frost and Schwartz 2018). Its statements about the errors of
  the literature formula hold within the tree-level RG-improved scheme; they do not correct published lifetimes.
* Agreement between solvers, the identities and the tests cannot exclude an error common to the problem
  formulation, such as a wrong potential. Only the input checks of section 2 address that.

## References

1. D. Buttazzo, G. Degrassi, P.P. Giardino, G.F. Giudice, F. Sala, A. Salvio, A. Strumia, *Investigating the
   near-criticality of the Higgs boson*, JHEP 12 (2013) 089, arXiv:1307.3536.
2. S. Fubini, Nuovo Cim. A 34 (1976) 521; L.N. Lipatov, Sov. Phys. JETP 45 (1977) 216.
3. S. Coleman, Phys. Rev. D 15 (1977) 2929; C.G. Callan, S. Coleman, Phys. Rev. D 16 (1977) 1762.
4. S. Coleman, V. Glaser, A. Martin, Commun. Math. Phys. 58 (1978) 211.
5. T. Aubin, J. Differential Geom. 11 (1976) 573; G. Talenti, Ann. Mat. Pura Appl. 110 (1976) 353.
6. T. van Ritbergen, J.A.M. Vermaseren, S.A. Larin, Phys. Lett. B 400 (1997) 379.
7. L.N. Trefethen, *Spectral Methods in MATLAB*, SIAM (2000).
8. J. R. Espinosa, *Vacuum decay in the Standard Model: analytical results with running and gravity*, JCAP 06 (2020)
   052, [doi:10.1088/1475-7516/2020/06/052](https://doi.org/10.1088/1475-7516/2020/06/052),
   [arXiv:2003.06219](https://arxiv.org/abs/2003.06219).
9. A. Wipf, *Upper and lower bounds for the bounce action*, J. Phys. A: Math. Gen. 18 (1985) 2521–2529.
10. R. Sato, M. Takimoto, *Absolute lower bound on the bounce action*, Phys. Rev. Lett. 120 (2018) 091802,
    [arXiv:1707.01099](https://arxiv.org/abs/1707.01099).
11. L. Di Luzio, G. Isidori, G. Ridolfi, *Stability of the electroweak ground state in the Standard Model and its
    extensions*, Phys. Lett. B 753 (2016) 150, [arXiv:1509.05028](https://arxiv.org/abs/1509.05028).
12. G. Isidori, G. Ridolfi, A. Strumia, *On the metastability of the Standard Model vacuum*, Nucl. Phys. B 609 (2001)
    387, [hep-ph/0104016](https://arxiv.org/abs/hep-ph/0104016).
13. A. Andreassen, W. Frost, M. D. Schwartz, *Scale invariant instantons and the complete lifetime of the Standard
    Model*, Phys. Rev. D 97 (2018) 056006, [arXiv:1707.08124](https://arxiv.org/abs/1707.08124).
14. S. Chigusa, T. Moroi, Y. Shoji, *State-of-the-art calculation of the decay rate of electroweak vacuum in the
    Standard Model*, Phys. Rev. Lett. 119 (2017) 211801, [arXiv:1707.09301](https://arxiv.org/abs/1707.09301).
