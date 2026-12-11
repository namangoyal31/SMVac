# SMVac

[![CI](https://github.com/namangoyal31/SMVac/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/namangoyal31/SMVac/actions/workflows/ci.yml) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25093740.svg)](https://doi.org/10.5281/zenodo.25093740)

Analytical approximations versus a numerical reference for electroweak vacuum decay.

SMVac computes the tree-level O(4) bounce action of the RG-improved Standard Model potential
$V=\lambda_P(\phi)\phi^4/4$ by solving the bounce equation numerically, with an uncertainty for every point. It scans
the $(M_h,M_t)$ plane, classifies the electroweak vacuum as stable, metastable or unstable, and uses the numerical
action to test the closed-form approximations of the literature.

![Phase diagram of the electroweak vacuum with contours of constant bounce action](figures/phase_diagram_full_contours.png)

*The electroweak vacuum over the $(M_h,M_t)$ plane from the numerical bounce (prescription `cw1`, 0.5 GeV grid):
contours of constant action $S$, the boundaries $\lambda_{\min}=0$ and $\wp=1$, and the PDG 2026 masses with their
joint $1\sigma$ and $2\sigma$ regions (inset: 0.05 GeV grid). Outside $M_h\in[120,130]$ GeV, $M_t\in[166,182]$ GeV
the matching is extrapolated, so those areas illustrate the model and are not physical predictions.*

SMVac computes only the tree-level action. It does not include the one-loop action of Isidori, Ridolfi and Strumia
(2001), the two-loop effective quartic or the field anomalous dimension used by Buttazzo et al. (2013), so it does
not reproduce their lifetime. Its statements about the errors of analytical formulas hold within this tree-level
scheme.

## Results

The controlled region is $M_h\in[120,130]$ GeV, $M_t\in[166,182]$ GeV on a 0.1 GeV grid, computed in two
prescriptions for the quartic (`cw1` and `tree`, see Method). The parameter $q=|\lambda_{\min}|/\lambda''_{\min}$,
with $\lambda''=d^2\lambda/d(\ln\phi)^2$ at the minimum, goes to zero at the absolute-stability boundary. The numbers
below come from `results/*.json`; [docs/RESULTS.md](docs/RESULTS.md) has the tables and figures.

1. The leading formula $S_{\rm FL}=8\pi^2/(3|\lambda_{\min}|)$ is a lower bound on the bounce action (method of
   Wipf 1985), and no scan point violates it. Where $S<5000$ it is low by $3.1\times10^{-4}$ to $1.7\times10^{-3}$.
   Toward the absolute-stability boundary the error grows to 34% (`cw1`) and 50% (`tree`).
2. The first-order running correction of Espinosa (2020), $S_{\rm E1}=S_{\rm FL}(1+\frac{13}{72q})$, is the most
   accurate closed form near criticality. Over the 21,626 standard-tier points ($S$ finite and positive,
   $\lambda''>0$, not Planck-sensitive, not reduced accuracy) of both controlled scans its median error is
   $9.2\times10^{-6}$ and its largest 1.54%.
3. The resummed and variational estimates diverge as $q\to13/72$. A two-parameter trial family moves the divergence
   to $q=3/32$ but does not remove it. In the controlled scans the largest finite errors are 42% for the resummed
   estimate and 46% for the variational one.
4. The approximation error hardly affects the decay criterion. At $M_h=125.2$ GeV, replacing the numerical action by
   $S_{\rm FL}$ lowers the metastability boundary by 0.0025 GeV in $M_t$. The literature formula, which also takes the
   bounce scale where $\lambda$ is minimal instead of the inverse bounce radius, lowers it by 0.094 GeV. The `tree`
   prescription lowers it by 0.12 GeV.
5. Over the full $[0,250]^2$ GeV plane the error of $S_{\rm FL}$ exceeds 1% only where $S\ge5574$. Around $\wp=1$
   ($450<S<650$) it stays below $10^{-3}$.
6. At the PDG 2026 central masses, $M_h=125.13$ GeV and $M_t=172.60$ GeV, the vacuum is metastable with $S=2778$ and
   $\wp=10^{-971}$. All 229 grid points of the close-up inside the joint $2\sigma$ region are metastable, with $S$
   between 1915 and 5003.

![Close-up of the phase diagram around the measured masses](figures/phase_diagram_closeup_contours.png)

*Close-up $[110,140]\times[160,185]$ GeV on a 0.05 GeV grid, with contours of constant $S$. Same physics and
conventions as the main figure.*

## Installation

SMVac needs a C++14 compiler, CMake 3.10 or later (3.20 for `ctest --test-dir`) with Ninja or Make, and Python 3.11
or later with the packages in `requirements.txt` (numpy, scipy, pandas, matplotlib).
Tested on Windows (MinGW GCC 6.3); CI builds and tests on Ubuntu.

```bash
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure
python -m pip install -r requirements.txt
python -m unittest discover -s python/tests
```

## Quick start

```bash
./build/smvac_point 125.13 172.60
```

This prints a JSON report for $M_h=125.13$ GeV and $M_t=172.60$ GeV: the settings used, the status, the minimum of
$\lambda_P$ and its scale, the analytical estimates, the numerical action with its uncertainty, and $\log_{10}\wp$.
An excerpt:

```text
"status": "metastable",
"lambda_min": -0.00948328973543047,
"S_FL_lower_bound": 2775.29694903674,
"S_numerical": 2778.06247242077,
"dS_numerical": 1.01724933468656e-010,
"log10_p_numerical": -971.366787974212,
```

The excerpt is from the Windows build; the trailing digits of `dS_numerical` and `log10_p_numerical` depend on the
compiler and platform.

Options select the prescription (`--prescription cw1|tree`), the matching (`--matching`), $\alpha_s(M_Z)$
(`--alpha3`) and the solver resolution (`--nodes`, `--nodes-check`). The full list is at the top of
[apps/smvac_point.cpp](apps/smvac_point.cpp).

## Running scans and making figures

A scan is defined by a file in `configs/`. `python/smvac/run_scan.py` splits it into chunks, runs `build/smvac_scan`
on them in parallel and writes one CSV. Its header records the git commit, physics options, solver settings, grid
and timestamps. The scripts in `scripts/` read `results/` and write the summaries and figures. Times are for a
12-thread laptop.

```bash
python python/smvac/run_scan.py configs/controlled.toml --workers 10        # results/controlled_cw1.csv (20 min)
python python/smvac/run_scan.py configs/controlled_tree.toml --workers 10   # results/controlled_tree.csv (10 min)
python python/smvac/run_scan.py configs/exploratory.toml --workers 10       # results/exploratory_cw1.csv (3 min)
python scripts/fallback_shooting.py results/controlled_cw1.csv --workers 5  # results/controlled_cw1_fallback.csv (20 min)
python scripts/analyze_scans.py                    # results/summary.json
SMVAC_WORKERS=10 python scripts/near_critical.py   # results/near_critical_{model,sm}.csv (12 min)
python scripts/analyze_near_critical.py            # results/near_critical_summary.json
python scripts/compare_approximations.py           # results/approximation_comparison.{json,md}
python scripts/method_comparison.py                # results/method_comparison.csv (9 min)
python scripts/summarize_comparison.py             # results/method_comparison_tables.md
python scripts/make_figures.py                     # the figures of docs/RESULTS.md and docs/METHODS.md
python scripts/make_phase_diagrams.py              # the phase diagrams and results/phase_diagrams_summary.json
```

`scripts/fallback_shooting.py` re-solves the collocation failures of a scan by shooting. The stored scans are
gzip-compressed (`results/*.csv.gz`). The scripts read either form, and a fresh plain `.csv` takes precedence.

The full-plane and close-up scans behind the phase diagrams (`configs/full_plane.toml` and `configs/closeup.toml`,
36 and 55 MB as CSV) are not stored. Their shooting-fallback results and `results/phase_diagrams_summary.json` are.
To remake the phase diagrams, rerun the two scans first, which takes about 45 min and 3.5 h with 10 workers.
Recomputing their fallbacks takes about 2.2 h and 3 h more.

```bash
python python/smvac/run_scan.py configs/full_plane.toml --workers 10
python python/smvac/run_scan.py configs/closeup.toml --workers 10
python scripts/fallback_shooting.py results/full_plane_cw1.csv --matching extended --workers 4
python scripts/fallback_shooting.py results/closeup_cw1.csv --matching extended --workers 11
```

## Repository layout

```text
include/smvac/, src/   C++14 library: matching, RG running, effective potential, bounce solver, analytical
                       estimates, decay criterion
apps/                  smvac_point (one point, JSON report) and smvac_scan (a grid chunk, CSV)
tests/                 C++ unit tests (CTest)
python/smvac/          run_scan.py (parallel scans) and reference/, an independent Python implementation
python/tests/          Python unit tests
configs/               scan configurations
results/               stored scan outputs and the JSON summaries quoted in the docs
scripts/               analysis and figure scripts that read results/
figures/               figures, with captions in figures/README.md
docs/                  METHODS.md and RESULTS.md
```

## Method

The couplings at $\mu=M_t$ come from the NNLO fits of Buttazzo et al. (2013). They run with the three-loop SM RGEs,
with the four-loop QCD term, up to $M_{\rm Pl}=1.22\times10^{19}$ GeV and are frozen above it. $\lambda_P$ is the
one-loop effective quartic (`cw1`) or the MS-bar quartic (`tree`), evaluated at $\mu=\phi$. The bounce equation for
$f=r\phi$ in $\tau=\ln r$ is solved by Chebyshev collocation at two resolutions, with a shooting fallback where
collocation fails. The uncertainty of each point is the change between the two resolutions plus the residuals of
the Derrick and dilatation identities times $S$. Over the controlled-scan bounces that are neither Planck-sensitive
nor of reduced accuracy, it is at most $6.7\times10^{-10}$ relative for `cw1` and $1.1\times10^{-9}$ for `tree`
(`results/summary.json`). The vacuum is stable if $\lambda_P\ge0$ everywhere. Otherwise it is metastable if
$\wp=0.15\,\Lambda_B^4e^{-S}/H_0^4<1$, with $\Lambda_B=1/R$ for a bounce of radius $R$, and unstable if not.
[docs/METHODS.md](docs/METHODS.md) gives the equations, the numerics, the analytical approximations with their
sources, and the limitations.

## Limitations

* The action is tree level. The one-loop fluctuation determinant is not computed. Its effect on the decay exponent,
  and the prescription dependence it would cancel (`cw1` versus `tree`, and the choice of $\Lambda_B$), are larger
  than the approximation errors quantified here.
* The linear matching fits restrict controlled statements to the controlled region. The exploratory scan and the
  phase diagrams outside that region are extrapolations.
* $\lambda_{\rm eff}$ has no two-loop terms and no field anomalous dimension, so the absolute-stability boundary
  differs slightly from Buttazzo et al. (2013).
* The couplings are frozen above $M_{\rm Pl}$. Points whose bounce reaches $\phi\gtrsim M_{\rm Pl}$, and the 459
  controlled `cw1` points without a finite bounce, depend on that choice; they are flagged. Gravitational
  corrections are not included.
* For $q\lesssim0.05$ ($S\gtrsim5\times10^7$) neither solver converges, and only the lower bound is available.

## History

- The first implementation (the repository's first commit, `a7c070a`) reported a first-order estimate around the
  Fubini–Lipatov instanton instead of the bounce action and is withdrawn.
- The current code solves the bounce equation directly.

## Citation

```bibtex
@software{goyal_smvac,
  author  = {Goyal, Naman},
  title   = {SMVac: analytical approximations versus a numerical reference for electroweak vacuum decay},
  year    = {2026},
  url     = {https://namangoyal31.github.io/smvac/},
  doi     = {10.5281/zenodo.25093740},
}
```

The same metadata is in [CITATION.cff](CITATION.cff).

## Licence

MIT; see [LICENSE](LICENSE).

## Acknowledgements

I thank Prof. Rick Sandeepan Gupta (TIFR) for his guidance on this project.
