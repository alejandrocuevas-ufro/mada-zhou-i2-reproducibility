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
