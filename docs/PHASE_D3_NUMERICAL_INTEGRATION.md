# Phase D3 — Numerical integration of the correlated binomial-normal DTA model

## The scientific question

When a correctly specified bivariate binomial-normal GLMM estimates an almost singular between-study covariance despite a nonsingular population covariance, is the behaviour caused by inadequate numerical integration (Laplace), or does it persist with higher-accuracy adaptive Gaussian quadrature?

Previous stages:
- [D1](PHASE_D1_AUDIT.md): small-K covariance-boundary attraction is present in the normal-normal oracle, even with known within-study variances. At larger K, the normal-normal approximation and continuity correction can produce a pseudo-true singular covariance.
- [D2](PHASE_D2_RESULTS_20261217.md): GLMM Laplace reduced the discordant low-I2 frequency at rho=0.99,K=160,nD=nND=50 from 94% (mada ML) to 62% (50 matched replicates), but this leaves a substantial unexplained component.

**This D3 analysis must not assume that increasing quadrature points resolves all singular solutions.** Distinguish numerical integration quality from optimizer behaviour and actual likelihood flatness.

## Model

For study i:

TP_i | theta_i ~ Binomial(nD_i, plogis(theta_Se,i))
FP_i | theta_i ~ Binomial(nND_i, plogis(theta_FPR,i))

(theta_Se,i, theta_FPR,i) ~ Normal_2(mu, Psi).

With stacked counts:
- First endpoint uses TP successes/FN failures;
- second endpoint uses FP successes/TN failures;
- fixed formula: cbind(successes,failures) ~ 0 + endpoint;
- random formula: ~ 0 + endpoint | study, allowing a **2×2 unstructured correlated covariance**;
- no continuity correction in either direct-count model.

Reference: lme4::glmer(..., nAGQ=1) [Laplace]. D3: GLMMadaptive::mixed_model(..., control=list(nAGQ=q)) for q in {5,9,13}, interpreted as q^2 quadrature nodes per bivariate study effect before adaptation.

**These are different R implementations and optimizers in addition to different numerical integration methods.** A change in estimates is compatible with integration sensitivity but does not prove integration alone is responsible. To isolate pure integration effects, evaluate multiple quadrature orders **at common fixed parameter values** in a later confirmatory step.

## Fixed design

Seven prespecified previously explored scenarios: rho=0,K=6 and K=20; rho=.99,K=6; rho=.9 and .99,K=160; rho=1,K=160; plus rho=.99,K=160 with nD=150,nND=500 as a higher-precision control. Otherwise nD=nND=50.

Generating logit means: (2.0997, -1.2637), between-study standard deviations: (1.1746, 0.6381). RNG streams are the D1/D2 L'Ecuyer scheme and provide exact matched paired 2x2 tables across fits and exact replicate reproducibility. The population Zhou index has already been verified independently.

- PR software smoke: 1 replicate/scenario and quadrature 5,9.
- Controlled pilot: 20 replicates/scenario and quadrature 5,9,13.
- Follow-up if findings warrant it: at least 100–500 matched replicates for selected cases.
- Computational overhead is substantial near singular covariances and is an outcome recorded in seconds.

## Metrics

Every record preserves the scenario, seed, method, quadrature order, success/failure, warning details, optimizer code, estimated mean logit Se/FPR (indirectly through I2), estimated rho, tau2_Se and tau2_FPR, log-likelihood, smallest eigenvalue, eigenvalue ratio, reconstructed Zhou I2 and both generalized directional heterogeneity ratios.

Definitions:
- Estimated near-boundary correlation: |rho_hat|>=0.999 (only when both marginal variances positive).
- Near-rank deficiency: eig_min/eig_max<1e-8. This is different from a marginal variance reaching zero and a correlation becoming undefined.
- Discordant low I2: estimated I2<0.05 *when population I2>=0.25* (do not use for true rho=1).
- Compare q=5,9 against highest available q using *paired* absolute differences of I2, rho and log-likelihood, conditional on both fits passing convergence checks.
- Report failures on attempted-fit denominators. No silent exclusion of singular fits.

## Interpretation

If q=9 and q=13 estimates agree while Laplace differs, integration effects are plausible. If q=9 and q=13 disagree materially, numerical integration has not yet stabilized. If all methods return singular solutions despite stable quadrature and no optimizer issues, lack of covariance identification (or near-boundary pseudo-true likelihood behaviour) is a stronger explanation. If AGHQ cannot fit singular cases, this is itself an important *limitation*, not proof the covariance is well identified.

Do not compare raw logLik from different R packages without first verifying constants and parameter likelihood conventions. Within GLMMadaptive, compare logLik across quadrature orders (same model implementation).

## Reproduction

  D3_REPS=20 D3_QUADS=5,9,13 Rscript scripts/17_test_phase_d3.R

GitHub Actions: .github/workflows/r-phase-d3.yml. Five files in phase_D3_outputs: D3_design.csv, D3_all_fits.csv, D3_summary.csv, D3_quadrature_stability.csv, sessionInfo.txt.

## Literature foundation

- Zhao Y, Khan B, Negeri Z. An evaluation of computational methods for aggregate data meta-analyses of diagnostic test accuracy studies. BMC Medical Research Methodology 2024;24:111. https://doi.org/10.1186/s12874-024-02217-2
- Ju K et al. Laplace approximation, penalized quasi-likelihood, and adaptive Gauss–Hermite quadrature for GLMMs: meta-analysis of binary outcome with sparse data. BMC Medical Research Methodology 2020;20:152. https://doi.org/10.1186/s12874-020-01035-6
- GLMMadaptive API: https://drizopoulos.github.io/GLMMadaptive/reference/mixed_model.html
- lme4 API: https://lme4.github.io/lme4/reference/glmer.html

## D3 numerical stability follow-up, 18 December 2026

The full 20-replicate pilot finished ([run 50135494212](https://github.com/alejandrocuevas-ufro/mada-zhou-i2-reproducibility/actions/runs/50135494212), artifact 17155847100). All 560 attempted fits were returned. Lme4 Laplace 140/140, AGHQ5 135/140, AGHQ9 135/140, AGHQ13 136/140 classified converged; AGHQ nonconvergence was concentrated in K=6 (particularly rho=.99). This is not publication-precision Monte Carlo.

Two crucial diagnostics:
- rho=.99,K=160,50/50: I²<5% in 16/20 lme4 Laplace versus **0/20** AGHQ13. AGHQ13 median I²≈28.47%; generating I²≈32.21%. However q9 vs q13 differs by median **2.38 I² percentage points** and up to **16.5 points** in one dataset; integration stabilization is incomplete.
- rho=1,K=160,50/50 (truly singular population): lme4 Laplace median I²≈0 but AGHQ13 median I²≈22.77%; q9 vs q13 median difference≈1.14 I² percentage points, with max≈17.3. These finite-K findings do not establish AGHQ13 inconsistency.

### Why the next computation is not more Monte Carlo

To distinguish integration from differences between fitting programs, refit the **existing 20 replicates**, generating no new Monte Carlo samples, at these quadrature orders:
1. GLMMadaptive nAGQ=1 (within-package Laplace comparator), alongside nAGQ=5,9,13 for seven scenarios.
2. GLMMadaptive nAGQ=9,13,17,21 for only rho=.99/1 and K=160 in the low-precision scheme.

The main tests are same-package nAGQ=1 vs nAGQ=13 and convergence of model parameters and log-likelihood between nAGQ=13,17,21. If the latter is not stable, D3 remains open.

Matching seed streams:

    D3_REPS=20 D3_QUADS=1,5,9,13 Rscript scripts/17_test_phase_d3.R
    D3_REPS=20 D3_SCENARIOS=rho099_K160_low,rho1_K160_low D3_QUADS=9,13,17,21 Rscript scripts/17_test_phase_d3.R

Archive/move phase_D3_outputs between runs to prevent overwriting. GitHub Actions retains separate run artifacts. Later confirmatory analysis should also evaluate common-parameter likelihood quadrature error and alternate optimizer initializations.

### Structural confounding found in the package source

**Critical caution:** GLMMadaptive parameterizes the random-effects covariance through **log-Cholesky diagonal factors**. In its source (`R/Functions.R`, `chol_transf()`), the diagonal entries are transformed with `exp(...)` and the covariance is reconstructed by `crossprod(mat)`. With finite parameters this enforces positive-definiteness rather than permitting exact rank deficiency. An exactly singular covariance is therefore not an ordinary finite parameter solution in GLMMadaptive. By contrast, lme4 may report genuine boundary solutions with a zero Cholesky factor.

Source: [GLMMadaptive chol_transf, lines around 1626–1655](https://github.com/drizopoulos/GLMMadaptive/blob/master/R/Functions.R), and [package documentation on log-Cholesky scaling](https://drizopoulos.github.io/GLMMadaptive/articles/Methods.html).

Consequently, **the dramatic reduction in exact rank-deficient matrices between lme4 and GLMMadaptive cannot by itself be credited to quadrature accuracy**: the methods differ in parameter space and optimizer. The rho=1 true-singular positive control is indispensable. Within-GLMMadaptive nAGQ=1/5/9/13 comparisons and 17/21-point extrapolation now become a necessary diagnostic, but they do not estimate the boundary likelihood itself. A definitive boundary comparison requires an integration method/likelihood that permits rank-one covariance, plus profile likelihood or common-parameter objective evaluation. D3 must not be called complete until this distinction is resolved.
