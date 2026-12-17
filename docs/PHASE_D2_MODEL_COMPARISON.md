# Phase D2 — Why can fitted bivariate I² be nearly zero?

**Primary question:** Under what circumstances does a fitted, nearly zero Zhou–Dendukuri I² reflect (a) a truly singular population between-study covariance, (b) an unstable small-K covariance estimate, or (c) a biased normal-normal approximation to binomial count data?

## What has already been established

[Phase D1](PHASE_D1_AUDIT.md) is complete. It demonstrated that (i) at true rho=0, K=6, nD=nND=50, small-K covariance estimation frequently produces singular fits even under an oracle normal-normal model; (ii) at true rho=0.99, K=160, nD=nND=50, mada's normal-normal approximation plus continuity correction produces a pseudo-true rho essentially equal to +1, while more accurate within-study modelling is expected to reduce this approximation problem. D2 is **not** a repeat of D1.

## Exact model comparison (matched data)

We generate the **same TP, FN, FP, TN tables** for every compared model from the previously validated, fixed L'Ecuyer common-random-number streams in scripts/10_rng_streams.R. Across true rho and K scenarios, the study latent effects and binomial uniforms are paired, so contrasts are not needlessly inflated by unrelated simulations.

The three fits per replicate are:

1. **mada ML (primary normal-normal comparator):** reitsma(..., method="ml", correction=.5, correction.control="all"). This uses a two-stage approximate normal likelihood on transformed sensitivity and FPR, with within-study variance estimation and continuity correction.
2. **mada REML (historical Phase C/D1 comparator):** same counts, identical correction but restricted maximum likelihood.
3. **lme4::glmer binomial-normal (primary direct-count comparator):** cbind(successes,failures) ~ 0 + endpoint + (0 + endpoint | study), with two endpoint observations per study; endpoint "Se" uses TP successes / FN failures, endpoint "FPR" uses FP successes / TN failures. The study-specific random intercepts are **correlated** across the two endpoints. Fit by ML using Laplace approximation (nAGQ=1), bobyqa optimizer; *no continuity correction*. This is a proper binomial-normal hierarchical model under the stated generating assumptions, **but numerical integration is approximate** (Laplace) and its fitted correlation can still be unstable when K is small.

The primary matched comparison is **mada ML vs GLMM ML**. Comparing the GLMM ML against mada REML confounds the fitting likelihood with the REML/ML distinction and is used only as contextual sensitivity analysis.

### Scenarios

| Identifier | True rho | K | nD / nND | Primary hypothesis |
|---|---:|---:|---|---|
| rho0_K6_low | 0 | 6 | 50/50 | Small-K estimation instability |
| rho0_K20_low | 0 | 20 | 50/50 | Does increasing K resolve small-K instability? |
| rho099_K6_low | +0.99 | 6 | 50/50 | Nearly singular true covariance + small-K |
| rho09_K160_low | +0.90 | 160 | 50/50 | Approximation effect without true singularity |
| rho099_K160_low | +0.99 | 160 | 50/50 | Phase D1 large-K pseudo-true collapse |
| rho1_K160_low | +1.00 | 160 | 50/50 | **True singular population covariance positive control** |
| rho099_K160_high | +0.99 | 160 | 150/500 | Within-study precision control |

For all scenarios: latent means on logit Se/FPR scale (2.0997, −1.2637) and SD (1.1746, 0.6381), exactly as in Phases C and D1. The design uses 7 scenarios, two/replicate on pull requests as a smoke check; 50 per scenario on a push to main or a manual default; a manual larger follow-up can use up to 1000. The different methods use identical counts for each scenario-replicate.

## Diagnostic estimands

For **each fitted covariance** Psi, we compute the **same** determinant-based index using the estimated marginal between-study variances, model-estimated mean logit Se and FPR, and the corrected Zhou expected-within formula based on the original reference-positive and reference-negative sample sizes.

This makes the *target definition* comparable across fitting methods. It does NOT make the binomial model and normal model use the same likelihood. The "population I²" is defined using the generating parameters, as in Phase C.

We record:
- optimizer status, warning texts, lme4 gradient/Hessian diagnostics where available, lme4 singular-fit flag (tol=1e-4);
- covariance eigenvalues, minimum eigenvalue/max eigenvalue ratio, marginal variance collapse, and fitted random-effects correlation if defined;
- **near-boundary rho** (|rho_hat|>=0.999), **rank deficiency** (min_eigen/max_eigen<1e-8; separate definition), and **discordant low I²** (fitted I²<0.05 when population I²>=0.25);
- strongly standardized directional heterogeneity along the eigenvalues of W^(-1/2) Psi W^(-1/2), and the two marginal heterogeneity ratios;
- rates and medians **conditional on convergence**, plus *the denominator of attempted fits*. Do not discard failures without recording them.

**Nuance:** a zero fitted marginal variance makes rho *undefined*. It should not be mislabelled a perfect correlation. The index can still be zero due to zero covariance rank; both cases need distinct reporting.

The main pairing table contains GLMM minus mada ML differences for fitted I², rank-deficient covariance probability, and discordance probability, with a sample size of pairs *where both estimators passed their convergence tests*. This is a descriptive numerical comparison. A formal interval should eventually use matched-binomial/bootstrap theory and adequate Monte Carlo replications.

## Interpretation matrix

| Pattern | Most defensible conclusion |
|---|---|
| rho_true=1 gives small I² in both methods and Psi near rank one | Correct recognition of a truly singular generating covariance (subject to sampling/estimation error) |
| rho_true=0, K=6 frequently near zero under both models and oracle arm | Intrinsic small-K covariance estimation instability; not specific to mada |
| rho_true=.99, K=160 gives near-zero I² in mada but is reduced in GLMM | Evidence that the normal-normal approximation is materially responsible for the excess collapse |
| rho_true=.99, K=160 also near-zero in GLMM | Possible weakness of the numerical Laplace approximation, optimizer, and/or covariance identification; investigate with additional quadrature or independent software before concluding |
| nonconverged / Hessian issues common in one method | Numerical rather than substantive evidence; method comparison requires caution |

## Computational reproducibility

Run from the repo root with mada 0.5.12, lme4 and the D1 RNG module:

    D2_REPS=50 Rscript scripts/16_test_phase_d2.R

Or launch .github/workflows/r-phase-d2.yml. Saved outputs (phase_D2_outputs):
D2_scenarios.csv; D2_model_fits.csv (replicate-level); D2_model_comparison.csv; D2_paired_contrasts.csv; sessionInfo.txt.

## Methodological references

- Chu H & Cole SR (2006), bivariate binomial-normal diagnostic accuracy meta-analysis.
- Hamza TH, Reitsma JB & Stijnen T (2008), bivariate normal-normal vs binomial-normal DTA approaches.
- Bivariate ML and GLMM comparison: BMJ Open (2022), 12:e055336, https://doi.org/10.1136/bmjopen-2021-055336.
- lme4 glmer documentation: https://lme4.github.io/lme4/reference/glmer.html — nAGQ=1 uses Laplace approximation.
- Zhou Y & Dendukuri N (2014), Statistics in Medicine, DOI 10.1002/sim.6115.

## What remains open

A successful D2 analysis will not, by itself, establish universal superiority of GLMM or demonstrate that the determinant-based index has failed. Needed for publication-quality inference: larger matched simulation counts; Monte Carlo uncertainty intervals; independent integration/optimizer cross-check; multiple heterogeneity scales and varying denominators; and external-data validation on TCCS and other real analyses.
