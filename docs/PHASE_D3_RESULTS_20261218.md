# Phase D3 — Numerical integration, boundary parameterisation and the determinant I²

**Audit date:** 18 December 2026. **Primary source:** GitHub Actions [560-fit run 50135494212](https://github.com/alejandrocuevas-ufro/mada-zhou-i2-reproducibility/actions/runs/50135494212) ([source artifact](https://github.com/alejandrocuevas-ufro/mada-zhou-i2-reproducibility/actions/runs/50135494212/artifacts/17155847100)), and raw study-level output. Only the 20-replicate numerical pilot is interpreted here; no increase in Monte Carlo sample size.

## 1. Reproducible computations and fit outcomes

Seven D2 scenarios, 20 matched 2×2 datasets/scenario, Laplace via lme4 and AGHQ of 5/9/13 points via GLMMadaptive: **560 model fits attempted; 546 classified converged**. By method: 140/140 lme4, 135/140 AGHQ5, 135/140 AGHQ9, 136/140 AGHQ13. Nonconvergence in AGHQ was concentrated in few-study scenarios; no missing replicate was silently counted as a normal I². **Extra curvature diagnostic:** one AGHQ5 fit (true rho=.99, K=160, 150/500, replicate 15) reported status `ok` but a negative Hessian minimum eigenvalue (−0.0731), so an optimizer success flag is not sufficient to establish a local maximum. It is preserved in the raw table and must be investigated or separately excluded in curvature-sensitive analyses.

| Scenario, original study sizes | Population I² | lme4 Laplace low I² (<5%) | AGHQ13 low I² (<5%) | Median fitted I², AGHQ13 |
|---|---:|---:|---:|---:|
| True ρ=0, K=6, 50/50 | 77.11% | 6/20 | 0/20 | 54.13% |
| True ρ=0, K=20, 50/50 | 77.11% | 0/20 | 0/20 | 75.12% |
| True ρ=.99, K=6, 50/50 | 32.21% | 16/20 | 0/16 (4 nonconverged) | 22.92% |
| True ρ=.9, K=160, 50/50 | 59.49% | 0/20 | 0/20 | 54.97% |
| True ρ=.99, K=160, 50/50 | 32.21% | 16/20 | 0/20 | 28.47% |
| True ρ=1, K=160, 50/50 | **0% (rank one)** | 17/20 | 0/20 | 22.77% |
| True ρ=.99, K=160, 150/500 | 72.24% | 1/20 | 0/20 | 74.77% |

**Note on rho=1:** the table's 'low I²' column describes only the *fitted I²<5% frequency*, not an erroneous discordance: the true population index is zero and 17/20 lme4 results near zero are qualitatively expected.

## 2. Numerical quadrature is not yet stable in the hardest regimes

Comparison of AGHQ9 with AGHQ13 *on the same replicates where both converged*:

| Scenario | Number of matched converged pairs | Median absolute ΔI² | Maximum absolute ΔI² | Pairs with absolute ΔI² > 5 percentage points |
|---|---:|---:|---:|---:|
| True ρ=0, K=6 | 20 | 0.025 pp | 12.35 pp | 1 |
| True ρ=0, K=20 | 20 | 0.0004 pp | 0.0033 pp | 0 |
| True ρ=.99, K=6 | 15 | 0.498 pp | 17.84 pp | 4 |
| True ρ=.9, K=160 | 20 | 0.017 pp | 1.01 pp | 0 |
| True ρ=.99, K=160 | 20 | **2.38 pp** | **16.46 pp** | 2 |
| True ρ=1, K=160 | 20 | **1.14 pp** | **17.33 pp** | 3 |
| True ρ=.99, K=160, 150/500 | 20 | 0.031 pp | 2.85 pp | 0 |

These are absolute **differences in I² proportion multiplied by 100**, i.e. percentage points, not relative percentage differences. With rho close to unity, the large maximum differences and some differences in log-likelihood imply that 13 quadrature points cannot yet be treated as a fully validated numerical gold standard.

## 3. Structural confounder: GLMMadaptive forbids exact singularity

Examination of GLMMadaptive's **actual source** shows that random-effects covariance is parameterised by an upper Cholesky factor whose diagonal is transformed through exp(). In two dimensions, if the Cholesky diagonal factors are exp(a) and exp(c), then:

    det(Psi) = [exp(a) exp(c)]² > 0

at all finite parameter values. Consequently, an exactly singular fitted covariance is **not part of the finite parameter space** of GLMMadaptive, while lme4 permits zero Cholesky factors. This distinction alone can prevent literal rho=1 estimates or exact I²=0 independently of quadrature. It also makes the true-rho=1 positive control crucial. Primary source: [GLMMadaptive R/Functions.R, chol_transf](https://github.com/drizopoulos/GLMMadaptive/blob/master/R/Functions.R); package documentation explicitly names log-Cholesky in [Methods for MixMod objects](https://drizopoulos.github.io/GLMMadaptive/articles/Methods.html).

**Scientific correction:** the 80%-to-0% contrast in low I² for rho=.99,K=160 is a genuine *between-estimator* contrast, but it cannot be attributed to integration accuracy alone. The two methods also have different numerical parameter spaces and optimisers.

## 4. Tests required to resolve the causal mechanism without more Monte Carlo

1. Refit the SAME 20 raw datasets at GLMMadaptive AGHQ1/5/9/13. Comparing AGHQ1 and AGHQ13 holds the model implementation and log-Cholesky parameterisation fixed. This does not yet remove possible optimisation differences.
2. Refit the SAME 20 datasets at AGHQ9/13/17/21 in the two most extreme K=160 scenarios (true rho=.99 and 1), and examine parameter and marginal likelihood convergence.
3. Evaluate the *exact boundary* binomial-normal model at rho=+1 and -1 via independent one-dimensional Gaussian quadrature of the random effects, and compare its maximized likelihood with the interior AGHQ model on the SAME count data. This bypasses the log-Cholesky constraint; test quadrature with 61 vs 101 normal-weight nodes.
4. If likelihood at a genuine boundary is higher than the interior fitted likelihood, this demonstrates that the positive-definiteness-constrained fit missed a better boundary solution (subject to common log-likelihood normalisation). If interior fitted likelihood is higher, a finite-sample interior optimum is plausible even when population rho=1.

## 5. Current conclusion

The D3 numerical pilot demonstrates **material method sensitivity**, not yet a verified stand-alone Laplace integration artifact. A definitive recommendation about boundary heterogeneity requires **both** checking the finite-parameter constraint and resolving the likelihood at the truly singular boundary. Until those tests pass, do not recommend replacing lme4 with GLMMadaptive merely because the latter returns fewer exactly singular matrices.

## 6. Within-program Laplace vs AGHQ: 700 fitted models, 20 matching replicates

**Run:** [50396129503](https://github.com/alejandrocuevas-ufro/mada-zhou-i2-reproducibility/actions/runs/50396129503), [artifact 17272016460](https://github.com/alejandrocuevas-ufro/mada-zhou-i2-reproducibility/actions/runs/50396129503/artifacts/17272016460). Exactly the original D3 20 datasets in all seven scenarios. Models: lme4 Laplace, and GLMMadaptive with nAGQ=1/5/9/13. All 700 attempted fits generated rows; successful by method: lme4 140/140, GLMMadaptive q1 139/140, q5 135/140, q9 135/140, q13 136/140. Failures are retained, not treated as observed zeros.

| True rho, K, nD/nND | Population I² | lme4 Laplace median I² | GLMMadaptive q1 median I² | GLMMadaptive q13 median I² |
|---|---:|---:|---:|---:|
| 0, 6, 50/50 | 77.11% | 53.65% | 63.48% | 54.13% |
| .99, 6, 50/50 | 32.21% | ≈0% | 44.01% | 22.92% (16/20 converged) |
| .90, 160, 50/50 | 59.49% | 54.1% | 56.4% | 55.0% |
| .99, 160, 50/50 | 32.21% | ≈0% | **50.89%** | **28.47%** |
| 1, 160, 50/50 | **0%** | ≈0% | **49.40%** | **22.77%** |
| .99, 160, 150/500 | 72.24% | ~74.2% | ~78.4% (19/20 converged) | ~74.8% |

### Interpretation

**Same-package integration effect:** for rho=.99,K=160,50/50, the median within-GLMMadaptive paired difference |I²(q1)-I²(q13)| is **26.22 percentage points**; the median absolute log-likelihood difference is 6.71 units (the log-likelihood objective is approximated differently at different quadrature orders). At true rho=1,K=160, the corresponding median |delta I²| is 25.55 percentage points, median abs delta log-likelihood 6.26. Thus one-point Laplace is substantially different from higher-order integration **even while holding the package and log-Cholesky parameterization fixed**. This is genuine integration-order *sensitivity*, not necessarily pure numerical integration bias, because optima can differ.

**Between-program parameterization effect:** lme4 Laplace is almost singular on 16/20 true rho=.99 K160 datasets while GLMMadaptive q1 has 0/20 I²<5% and median I² 50.89%. Therefore the initially observed discrepancy cannot be ascribed to Laplace alone; parameter space and optimizer play major roles.

**Curvature caveat:** one GLMMadaptive q1 fit under true rho=.99 K6 had negative minimum Hessian eigenvalue <−3000 although marked `ok`. A converged model object does not guarantee a local maximum; Hessian and boundary diagnostics must accompany all rates.

## 7. Independent exact-rank-one boundary likelihood: five previous replicates per difficult scenario

**Run:** [50397452881](https://github.com/alejandrocuevas-ufro/mada-zhou-i2-reproducibility/actions/runs/50397452881), [artifact 17270358836](https://github.com/alejandrocuevas-ufro/mada-zhou-i2-reproducibility/actions/runs/50397452881/artifacts/17270358836). Same previous D3 seeds, no new Monte Carlo datasets. Independently maximized rho=+1 and rho=−1 boundary-specific likelihoods via 1D binomial-normal Gaussian-Hermite integration at 201 nodes; max 101-vs201 absolute logLik discrepancy among winning boundary models ≈0.0011.

The best singular solution always had rho=+1 in these 10 datasets. Comparing the exact-rank-one maximum to the GLMMadaptive q21 interior solution:

| True population rho | Boundary logLik higher by >0.05 | Interior AGHQ21 logLik higher by >0.05 | Ambiguous absolute difference ≤0.05 |
|---|---:|---:|---:|
| +0.99 | 3/5 | 1/5 | 1/5 |
| +1.00 | 3/5 | 2/5 | 0/5 |

Examples: true rho=.99, replicate2, rank-one minus AGHQ21 logLik +0.2238, favoring the exact rank-one fit; replicate4, −3.0977, favoring a strictly interior fit. True rho=1, replicate2 +0.1647 (boundary favored), replicate4 −2.7988 (interior favored). This is possible under finite binomial sampling even if the *population* covariance has rank one, but numerical approximations and optimization still require cross-verification.

**Critical caveat:** a boundary log-likelihood above the computed interior fit does not establish that *no* better interior solution exists; it shows the reported interior fit has not beaten a valid boundary candidate. Furthermore, AGHQ21 log-likelihood is an approximation and 101/201 GH checks validate the rank-one side only. These are likelihood comparisons, NOT inferential hypothesis tests of covariance rank.

**The remaining D3 gate:** numerical convergence of q13, q17 and q21 on all 20 fixed matched replicates is required before declaring D3 resolved. Until then, do not recommend a default model based solely on fewer singular fits.
