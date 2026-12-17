# Phase D2 — Results of paired binomial-normal versus normal-normal models

**Run date:** 2026-12-17 UTC. **Status:** validated exploratory experiment; not a calibrated inferential study.

**Source:** [GitHub Actions run 49970760884](https://github.com/alejandrocuevas-ufro/mada-zhou-i2-reproducibility/actions/runs/49970760884), [D2 numerical artifact](https://github.com/alejandrocuevas-ufro/mada-zhou-i2-reproducibility/actions/runs/49970760884/artifacts/17078381959). Artifact retention ends 2027-01-16. Source and methods are permanently on main in [scripts/16_phase_d2_binomial_glmm.R](../scripts/16_phase_d2_binomial_glmm.R), [scripts/16_test_phase_d2.R](../scripts/16_test_phase_d2.R), and [D2 protocol](PHASE_D2_MODEL_COMPARISON.md).

## Main question

Is a very small fitted Zhou–Dendukuri I² evidence of genuine between-study singularity, an unstable small-K estimate, or a consequence of approximating binomial count data by a normal-normal model?

D1 already gave a mathematical and pseudo-true-parameter answer for the normal-normal model; D2 evaluates a direct-count binomial-normal model on exactly the **same simulated datasets**.

## Design and computational verification

Seven targeted scenarios, 50 independent replicates/scenario (fixed, nested L'Ecuyer-CMRG RNG streams). Each 2×2 dataset was fit by:

1. mada 0.5.12, normal-normal, ML (primary normal-normal comparator, +0.5 correction under "all").
2. mada 0.5.12, normal-normal, REML (historical benchmark).
3. lme4::glmer, bivariate correlated binomial-normal GLMM, ML via Laplace approximation (nAGQ=1; no continuity correction).

All 1050 fitted model objects had optimizer success codes and produced valid finite covariance-derived indices; 350 attempted per estimator, zero recorded optimizer failures. All 21 scenario/model summary rows were independently recomputed from 1050 replicate rows and matched. Each of the 350 GLMM fits uses the identical 2×2 counts as its paired mada ML/REML counterparts.

**Convergence caveat:** lme4::isSingular was TRUE in **131/350** GLMM fits. All those 131 had no stored Hessian diagnostic in the extracted output; the remaining 219 had positive Hessian minima. The successful optimizer return does not certify reliable covariance identification. These 131 singular solutions are intentionally counted as substantive outcomes, not discarded as fit failures. No conventional confidence intervals for near-boundary correlations are reported.

## Main outcome: apparent heterogeneity absent, population heterogeneity present

**Discordance:** fitted Zhou–Dendukuri I² < 5%, when *population* Zhou–Dendukuri I² >= 25%. All numbers in the last three columns are observed proportions of 50 successful fits each, not formal error rates with calibrated coverage.

| True rho | K | Diseased/healthy n | Population I² | mada ML discordance | mada REML discordance | Binomial GLMM discordance |
|---:|---:|---|---:|---:|---:|---:|
| 0.00 | 6 | 50/50 | 77.11% | 50% | 46% | 40% |
| 0.00 | 20 | 50/50 | 77.11% | 0% | 0% | 0% |
| +0.99 | 6 | 50/50 | 32.21% | 92% | 86% | 82% |
| +0.90 | 160 | 50/50 | 59.49% | 20% | 20% | **0%** |
| +0.99 | 160 | 50/50 | 32.21% | 94% | 94% | **62%** |
| +1.00 | 160 | 50/50 | 0% | Not applicable | Not applicable | Not applicable |
| +0.99 | 160 | 150/500 | 72.24% | 10% | 10% | 4% |

For **true rho=1**, a near-zero population I² is mathematically expected, and consequently it is not correct to classify a low fitted I² as "discordance" in that scenario.

## Boundary correlations and covariance rank

The numerical threshold for fitted *correlation near boundary* was abs(rho_hat) >= 0.999; the separate rank-deficiency criterion was smallest eigenvalue/largest eigenvalue < 1e-8.

| True rho, K, sizes | Near-boundary rho (mada ML) | Near-boundary rho (GLMM) | Rank-deficient Psi (mada ML) | Rank-deficient Psi (GLMM) |
|---|---:|---:|---:|---:|
| rho=0, K=6, 50/50 | 50% | 38% | 48% | 40% |
| rho=0, K=20, 50/50 | 0% | 0% | 0% | 0% |
| rho=.9, K=160, 50/50 | 20% | 0% | 20% | 0% |
| rho=.99, K=160, 50/50 | 94% | 62% | 94% | 62% |
| rho=1, K=160, 50/50 | 94% | 74% | 92% | 74% |
| rho=.99, K=160, 150/500 | 14% | 8% | 10% | 4% |

Do not interpret this fitted-boundary threshold as a hypothesis test of true covariance rank. A zero marginal variance makes rho mathematically undefined, and singularity should then be reported by rank diagnostics rather than an artificial perfect correlation.

## Paired contrasts — a different question than separate proportions

Because each matched replicate is fit with both methods, the primary comparison is the per-replicate difference **GLMM minus mada ML**. Monte Carlo SE uses the SD of the 50 paired differences divided by sqrt(50):

| Scenario | Difference in proportion with discordant low I² | MCSE (percentage points) | Mean paired difference in estimated I² (percentage points) |
|---|---:|---:|---:|
| rho=0, K=6, 50/50 | −10 pp | 4.3 | +5.62 |
| rho=0, K=20, 50/50 | 0 pp | 0.0 | +2.98 |
| rho=.99, K=6, 50/50 | −10 pp | 4.3 | +5.54 |
| rho=.9, K=160, 50/50 | **−20 pp** | 5.7 | +17.29 |
| rho=.99, K=160, 50/50 | **−32 pp** | 6.7 | +11.86 |
| rho=1, K=160, 50/50 | Not applicable | Not applicable | +6.53 |
| rho=.99, K=160, 150/500 | −6 pp | 3.4 | +5.74 |

These differences are descriptive evidence of a model effect; 50 replicates per scenario are too few for publication-level precision and no multiple-testing claims are made. For fixed marginal heterogeneity, the difference in fitted I² also arises from differences in marginal random-effect variance estimates and estimated mean logits, not just rho.

## Scientific interpretation — preliminary but discriminating

**(A) Genuine population singularity:** The true-rho=1 population matrix has rank 1, so true Zhou I² is exactly zero. Both model families often return near-zero fitted indices in this positive-control scenario (as expected), but finite-sample estimates need not be perfectly singular.

**(B) Small-K estimation instability:** At true rho=0, K=6, both model families return near-zero I² often (mada ML 50%, GLMM 40%). Thus bypassing the normal approximation does NOT eliminate the small-K phenomenon, consistent with the normal-normal oracle results already in D1. At K=20 with the same true rho and sample sizes, neither model returned discordance in 50 replicates.

**(C) Model approximation:** At true rho=.9, K=160, 50/50, the excessive near-zero fits of mada ML (20%) disappeared in the binomial GLMM (0%). This specifically supports a material role for the two-stage normal approximation and/or its continuity-correction rule in that scenario.

**(D) Near-singular but not truly singular:** At true rho=.99, K=160, 50/50, the GLMM reduced discordance from 94% to 62% but **did NOT resolve it**. This residual phenomenon can reflect near-boundary covariance estimation under limited per-study information, the Laplace approximation of the binomial-normal integral, optimization/parametrization, or a combination. It is NOT evidence that a GLMM fully cures boundary estimates, and no mechanism can be assigned with certainty from this experiment alone.

**(E) Greater within-study precision:** At true rho=.99, K=160 with 150/500 sample sizes, discordance was much lower in both methods (10% vs 4%), supporting the importance of per-study precision.

The original mada implementation bug in the I² post-estimation code is **distinct** from all this: both model families' fitted covariances were translated into the same reconstructed determinant-based index.

## What we must do before drawing stronger conclusions

1. Repeat at least the rho=0,K=6 and rho=.9/.99,K=160 low-precision scenarios with 500–1000 matched replications and explicit Monte Carlo uncertainty.
2. Independently validate the **GLMM integration**, because lme4::glmer with two correlated study-level random effects uses **Laplace approximation (nAGQ=1)**. An adaptive quadrature implementation for two random dimensions, or a validated alternative integration method, is essential to decide whether the residual 62% is an issue of covariance identification or of numerical integration.
3. Compare alternate parameterizations/optimizers, including whether Fisher-z rho parameterization changes the tendency of the Cholesky optimizer to select singular solutions, without falsely treating an interior-parameter guarantee as unbiased inference.
4. Extend to changing between-study variances and heterogeneous study sizes, and use a real dataset such as Pinto-Villalba as an applicability check.

## References

- Reitsma JB et al. (2005), bivariate random-effects meta-analysis.
- Chu H & Cole SR (2006), binomial-normal bivariate DTA meta-analysis.
- BMJ Open (2022) empirical LMM–GLMM comparison: https://doi.org/10.1136/bmjopen-2021-055336
- lme4 glmer documentation: https://lme4.github.io/lme4/reference/glmer.html
- D1 evidence and derivations: [PHASE_D1_AUDIT.md](PHASE_D1_AUDIT.md)
