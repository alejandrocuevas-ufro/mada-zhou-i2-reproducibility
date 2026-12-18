# D3 — Reliability of likelihood maxima: targeted numerical audit

**Date:** 18 December 2026. **Purpose:** numerical mechanism, not a new Monte Carlo experiment. Reuse **original replicate IDs 2, 4, 8, 13**, in both known-rho scenarios (0.99 and 1) with K=160, nD=nND=50. The selection is diagnostic (not random); never interpret 6/8 or 2/8 as population frequencies.

## Audit sources

- [Original D3 20-replicate high-order quadrature run 50396149947](https://github.com/alejandrocuevas-ufro/mada-zhou-i2-reproducibility/actions/runs/50396149947).
- [8-dataset common-objective run 50400617535](https://github.com/alejandrocuevas-ufro/mada-zhou-i2-reproducibility/actions/runs/50400617535); [original numerical artifact 17272962775](https://github.com/alejandrocuevas-ufro/mada-zhou-i2-reproducibility/actions/runs/50400617535/artifacts/17272962775). Contains full TP/FN/FP/TN counts, 64 fitted candidate records, parameters, Hessians, and independently evaluated common likelihoods.
- [R source](../scripts/19_phase_d3_common_objective_audit.R) and [methodological protocol](PHASE_D3_MAXIMA_VALIDATION.md), including the critical fixed classification of genuinely interior matrices versus lme4 rank-one boundary fits.

Six model estimates per dataset were compared: AGHQ13/17/21 default fits, AGHQ21 warm-started from the AGHQ13 covariance, AGHQ21 started near rho=1, and lme4 Laplace. In addition, independently maximized the exact rank-one binomial-normal likelihood at rho=+1 and rho=−1. All six fit parameter vectors were evaluated under the **same independent binomial-normal marginal log likelihood** via GH61/81/101 nodes per dimension. Rank-one likelihood is 1D and was evaluated with GH201 nodes.

## Corrected boundary-versus-interior classification

Original printed output from run 50400617535 misleadingly labelled exact-singular lme4 fits as "interior". The underlying likelihood values are valid; only that label was wrong. **Positive definite interior** here requires |rho_hat| < 1−1e-8 and I² > 1e-6, in addition to a successful fit and a finite independently computed likelihood. Singular lme4 fits are separately compared with the independently optimized rank-one model.

Delta LL below is **exact-rank-one logLik minus best genuinely positive-definite interior logLik**. Positive indicates a better singular candidate; a negative value indicates a better interior candidate. Small differences are numerical/practical indeterminacy, not significant tests.

| True rho | Replicate | Best strict interior | Interior I² | Delta logLik (singular - interior) | Interpretation |
|---:|---:|---|---:|---:|---|
| .99 | 2 | AGHQ21 near-boundary start | 4.54% | +0.00517 | Practically tied |
| 1 | 2 | AGHQ21 near-boundary start | 4.52% | +0.00618 | Practically tied |
| .99 | 4 | AGHQ21 AGHQ13 warm start | **57.48%** | **−3.09883** | Interior strongly favored |
| 1 | 4 | AGHQ21 AGHQ13 warm start | **57.09%** | **−2.80017** | Interior strongly favored |
| .99 | 8 | AGHQ21 near-boundary start | 4.51% | +0.00259 | Practically tied |
| 1 | 8 | AGHQ21 near-boundary start | 4.49% | +0.00363 | Practically tied |
| .99 | 13 | AGHQ21 near-boundary start | 4.60% | +0.00201 | Practically tied |
| 1 | 13 | AGHQ21 AGHQ13 warm start | 4.42% | +0.00359 | Practically tied |

**Numerical precision.** The largest absolute difference between GH81 and GH101 values for any tested interior candidate was ≤ **0.00223 logLik** within each dataset. The best singular solutions differed by ≤ **0.000174 logLik** between GH101 and GH201. Thus differences of 2.8–3.1 greatly exceed integration uncertainty, whereas differences of 0.002–0.006 are too close to interpret as clearly distinguishing exactly singular from nearly singular.

**No standard hypothesis-testing interpretation** applies to this numerical screening. The 0.05 logLik cutoff is descriptive, not a p-value threshold or calibrated likelihood-ratio test at a parameter boundary.

## Optimizer dependence: a substantive mechanism

In **6 of 8 deliberately selected datasets**, the default AGHQ21 solution was more than **0.07** logLik units worse than an alternative candidate. For true rho=.99, replicate 2:

| Candidate | Common GH101 logLik | I² |
|---|---:|---:|
| AGHQ21 default | −918.372351 | 23.77% |
| AGHQ21 warm from AGHQ13 | −918.292264 | 20.12% |
| AGHQ21 starting near rho=1 | −918.153469 | 4.54% |
| lme4 Laplace, fitted exactly singular | −918.148595 | ≈0% |
| Independent exact-rank-one GH201 | **−918.148298** | **0%** |

The default AGHQ21 fit had a **positive Hessian minimum eigenvalue**, yet did not identify the best accessible solution. A good convergence flag and even positive local curvature do not establish global maximization.

In the two replicate-4 datasets, the genuinely interior fit won decisively; a deliberately near-boundary start gave *worse* likelihood and **negative local Hessian curvature**. Therefore, always selecting a near-rank-one start is not a valid universal correction.

An independent Python/SciPy standard-normal GH101 evaluation corroborated the first R likelihood comparisons to within 0.000131; independent optimization with rho≈0.999999775 reached −918.14848, only 0.00018 worse than the exact boundary likelihood. A fixed-rho profile demonstrated that the likelihood becomes nearly flat very near rho=1. These calculations are an additional numerical cross-check, not a global-optimum theorem.

## Scientific conclusion and recommendation

1. **Interior solution numerically supported:** replicate 4 in each true-rho scenario had stable integration, positive local Hessian, concordant interior estimates and a >2.8 logLik advantage over rank-one. Both are supported *among examined candidates*, not mathematically certified global maxima.
2. **Boundary-adjacent plateau:** in replicates 2,8,13 of each scenario, the exact rank-one maximum and best strictly interior solution have nearly indistinguishable likelihood. lme4 rank-one re-evaluation independently agrees closely with GH201. Reporting only an I²=0 or an arbitrary positive I² from default AGHQ can be misleading.
3. **D3 mechanism:** numerical quadrature order, optimizer initialization and positivity constraints on the covariance parameterization all contribute. Fewer singular estimates under a parameterization that excludes the boundary cannot alone be presented as evidence that higher quadrature order solves a scientific problem.

**Next gate:** To publish general frequencies of near-zero I², repeat the multistart/common-objective diagnostic for all 40 original difficult datasets or justify a representative subset, and then proceed to D4 profiles and formal identifiability/singularity uncertainty before a larger Monte Carlo.
