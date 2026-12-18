# Zhou–Dendukuri bivariate I² in `mada`: reproducibility files

This repository accompanies a methodological audit of the Zhou–Dendukuri bivariate I² reported by `summary.reitsma()` in R package `mada` 0.5.12.

**Archived release v1.0.0:** https://doi.org/10.5281/zenodo.22887677

The repository has four aims:

1. reproduce the I² currently returned by `mada`;
2. reconstruct the statistic using the between-study covariance matrix and reference-status denominators specified in the Zhou–Dendukuri formulation;
3. reproduce and recalculate published applications for which study-level 2×2 tables could be recovered; and
4. reproduce the Monte Carlo experiment evaluating the behaviour of the statistic as the number of studies increases while population heterogeneity remains fixed.

## Complete reproduction

The manuscript audit targets **`mada` 0.5.12**. Install that version if necessary:

```r
install.packages("remotes")
remotes::install_version("mada", version = "0.5.12", repos = "https://cloud.r-project.org")
```

From the repository root:

```bash
Rscript run_all.R
```

The workflow records `sessionInfo()` and the installed `summary.reitsma()` source, validates AuditC6/AuditC and the published `metadta` example, reproduces published applications, applies the reconstructed Zhou–Dendukuri calculation, runs 500 Monte Carlo replicates for each K = 6, 10, 20, 40, 80, and 160, and generates the simulation figure.

## Key files

- `AUDITED_CODE_SNIPPET.md` — minimal source fragment underlying the audit.
- `data/published_reanalyses_2x2.csv` — aggregate 2×2 data used in the published reanalyses.
- `data/data_provenance.csv` — provenance of each dataset.
- `scripts/zhou_i2_utils.R` — exact/native and reconstructed I² calculations with numerical boundary safeguards.
- `scripts/03_reanalyse_published.R` — reanalysis of published applications.
- `scripts/04_simulation.R` — Monte Carlo experiment and Figure 1.
- `expected/` — validated reference results.
- `results/` — selected final outputs from the validated R run.

The full replicate-level simulation table and figure files are generated deterministically by `scripts/04_simulation.R` from seed `20260918`; they need not be stored to reproduce the analysis.

## Published reanalyses

The analyses are:

- Dragota 2026: six studies of the systemic immune-inflammation index for thyroid cancer;
- Manetas-Stavrakakis 2023: 18 PPG arms and 32 single-lead ECG arms for atrial fibrillation detection;
- Pinto-Villalba 2026: 14 transcranial ultrasonography arms, including TCCS ischaemic and haemorrhagic subgroup analyses.

The script first reproduces the reported `mada` I². Reproduction is considered successful when the difference from the published one-decimal value is no greater than 0.15 percentage points. The reconstructed I² is then calculated from the same fitted Reitsma object.

## Continuity corrections

For analyses containing zero cells, the model is fitted with:

```r
correction = 0.5
correction.control = "all"
```

The native `mada` I² calculation uses `fit$freqdata`, which retains the original 2×2 counts; the audit script follows this behaviour when reproducing `summary.reitsma()`.

## Monte Carlo experiment

The simulation seed is fixed at:

```r
set.seed(20260918)
```

The population Zhou–Dendukuri I² is 90.56%. Only K changes across scenarios; the generating means, between-study covariance matrix, and diseased/non-diseased sample sizes remain fixed.

## Near-zero I² example

The Pinto-Villalba TCCS ischaemic analysis illustrates a separate property of the original Zhou–Dendukuri statistic. Its random-effects variances are non-zero, but the estimated correlation is close to −1, making the determinant of the between-study covariance matrix almost zero. This is not evidence of the `mada` implementation discrepancy itself.

## Data status

No individual participant data are included. All reanalyses use aggregate 2×2 counts available in the cited publications or reconstructed directly from published event/total information.

## Repository and archived release

GitHub: https://github.com/alejandrocuevas-ufro/mada-zhou-i2-reproducibility

Archived release v1.0.0: https://doi.org/10.5281/zenodo.22887677

## GitHub Actions: run R without a local installation

The new automated [determinant/rho boundary check](.github/workflows/r-boundary-check.yml) verifies limiting behaviour and the archived TCCS ischaemic reanalysis whenever a pull request is opened. The [full archived mada 0.5.12 audit](.github/workflows/r-full-reproduction.yml), including 3,000 REML simulations, is available on demand from the **Actions** tab after merging the workflow to `main`. Both workflows upload their outputs as downloadable artifacts. See [the step-by-step instructions](docs/GITHUB_ACTIONS.md) for execution and limitations.

## Phase A: determinant and extreme-correlation analysis

The formal mathematical characterisation is described in [Phase A mathematical report](docs/PHASE_A_DETERMINANT_AND_RHO.md). Run `Rscript scripts/06_test_phase_a.R` to check the zero-set theorem, the rank-one counterexample, invariance under congruence transformations, extreme-correlation behaviour and the existing Pinto-Villalba TCCS illustration. This base-R workflow generates CSV tables, PNG/PDF curves, and `sessionInfo.txt` in `phase_A_outputs/`. Its regression test runs automatically in the GitHub Actions lightweight check. These matrix identities are independent of the previously documented `mada` implementation problems.

## Phase B: robustness of the fitted correlation boundary

The new [Phase B empirical stability protocol](docs/PHASE_B_REITSMA_STABILITY.md) examines the eight-arm Pinto-Villalba TCCS ischaemic model by changing REML versus ML, 0.25/0.5/1 continuity corrections, and leave-one-arm/family-out fits. It additionally records failures and near-boundary frequencies in study-level and publication-family bootstrap refits. Launch the isolated [Phase B R workflow](.github/workflows/r-phase-b.yml), which installs `mada` 0.5.12 and uploads the detailed `phase_B_outputs/` tables and figures. The original archived audit and results remain unchanged. The [validated Phase B results (400 bootstrap draws per scheme and estimator)](docs/PHASE_B_RESULTS_20261016.md) report the model stability, boundary frequencies and constrained likelihood-profile findings.

## Phase C: known-correlation Monte Carlo

[Prespecified Phase C simulation protocol](docs/PHASE_C_SIMULATION_PLAN.md) and [R implementation](scripts/09_phase_c_known_rho_simulation.R) investigate the collapse of Zhou–Dendukuri I² for **known population correlations**, separating intrinsic near-singular covariance from falsely extreme fitted correlations at moderate true rho. The [Phase C GitHub Actions workflow](.github/workflows/r-phase-c.yml) performs quick PR smoke checks and runs 100 replications/scenario (13,200 REML and 1,800 targeted paired ML fits) on integration to `main`. Replicate-level data, denominator-aware summaries, diagnostics and figures are uploaded as Actions artifacts. Run locally with `PHASE_C_REPS=100 Rscript scripts/09_test_phase_c.R` after installing mada 0.5.12.

## Phase D: classify singularity mechanisms

[Phase D1 mathematical and estimation audit](docs/PHASE_D1_AUDIT.md) found two different causes of a near-zero fitted determinant: intrinsic small-K boundary attraction and persistent approximation-induced pseudo-true covariance singularity in low-precision binomial data. [Phase D2](docs/PHASE_D2_MODEL_COMPARISON.md) now fits a direct-count, correlated **binomial-normal GLMM** with `lme4::glmer` (Laplace ML) against both ML and REML normal-normal `mada` models **on identical simulated 2×2 tables**. The [R workflow](.github/workflows/r-phase-d2.yml) uploads paired 7-scenario results, singularity and convergence diagnostics, and comparisons against known population I². This is a separate methodological investigation from the original `mada` I² code audit. The independently checked [Phase D2 simulation results](docs/PHASE_D2_RESULTS_20261217.md) report 350 paired datasets / 1050 fitted models, including substantial residual boundary solutions under the binomial GLMM.

## Phase D3: bivariate numerical integration sensitivity

[Phase D3 protocol](docs/PHASE_D3_NUMERICAL_INTEGRATION.md) evaluates whether the residual singular GLMM covariance solutions in Phase D2 respond to increased accuracy of 2D adaptive Gauss-Hermite integration. The [reproducible R script](scripts/17_phase_d3_quadrature.R) compares `lme4` Laplace with `GLMMadaptive` quadrature at 5/9/13 points using precisely matched 2x2 samples and the pre-existing D1 RNG streams. The [dedicated CI workflow](.github/workflows/r-phase-d3.yml) tests integration and uploads fitted I², rho, covariance eigenvalues, convergence, timing and quadrature-order stability. This study is exploratory until higher-replication validation.

### Phase D3: validated numerical maxima

[The Phase D3 maxima reliability audit](docs/PHASE_D3_MAXIMA_RESULTS_20261218.md) uses the same originally simulated 2×2 tables and independently re-evaluates likelihoods on 61/81/101-node tensor quadrature, comparing AGHQ multi-start interior candidates against exact rank-one GH201 boundary optima. The focused eight-dataset audit identifies six cases with boundary-adjacent likelihood plateaus and two with clearly favored strictly positive-definite interior solutions, and documents a corrected distinction between singular lme4 solutions and genuine interior maxima. [Methods and reproducibility](docs/PHASE_D3_MAXIMA_VALIDATION.md).
