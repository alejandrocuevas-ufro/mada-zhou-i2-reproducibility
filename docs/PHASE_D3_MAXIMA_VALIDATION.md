# Phase D3 — How to determine whether fitted covariance estimates are credible likelihood maxima

**Status:** D3 numerical reliability qualification; do not infer a mathematical proof of the global MLE from a successful optimizer message.

## What the 20-replicate 9/13/17/21 experiment established

[Run 50396149947](https://github.com/alejandrocuevas-ufro/mada-zhou-i2-reproducibility/actions/runs/50396149947) fitted **200/200 models** successfully in the two most difficult known-rho populations (K=160, nD=nND=50, rho_true=.99 or 1). At rho_true=.99 the fitted bivariate Zhou I² medians were **29.15%, 28.47%, 28.62%, 28.69%** for AGHQ9/13/17/21 (population I² 32.21%). At rho_true=1 they were **23.86%, 22.77%, 26.16%, 24.68%**, despite the generating I² being exactly zero.

Median agreement *alone is insufficient*. On the same 20 datasets:

| True rho | \|ΔI²\| median, AGHQ17 to AGHQ21 | \|ΔI²\| max, AGHQ17 to AGHQ21 | Median \|ΔlogLik\| |
|--|--:|--:|--:|
| .99 | 1.11 percentage points | 6.29 points | 0.0189 |
| 1.00 | 1.65 points | 11.55 points | 0.0360 |

For q13 to q21 the largest differences in I² reached **11.02 and 14.93 percentage points**, respectively. The 21-point estimates therefore do **not** yet satisfy a strict practical stability criterion for all replicates.

Note: direct comparison of package-reported log-likelihoods across quadrature orders confounds the optimum with the changing numerical approximation to the same integral. This is why the **common-parameter re-evaluation** below is essential.

## Exact question

For each *fixed original dataset*, distinguish:

1. **Integration error:** Does a fitted parameter vector's marginal log likelihood change when evaluated with progressively more independent quadrature nodes?
2. **Suboptimal interior optimizer:** Do alternative initial values yield parameters with a higher likelihood when all candidates are evaluated by the *same independent numerical objective*?
3. **True rank-one boundary candidate:** Does the binomial-normal likelihood evaluated at exactly rho=+1 or -1 exceed all interior candidates?
4. **Flat likelihood:** Is the difference between best interior and boundary so small that the data do not meaningfully distinguish them?

## Implementation: independent binomial-normal objective, no new replicates

[Script 19](../scripts/19_phase_d3_common_objective_audit.R) uses only previously sampled L'Ecuyer D3 datasets. First targets include rho_true=.99/1 with replicate numbers 2,4,8,13, which were chosen *before viewing this new common-objective evaluation* to cover both boundary-favorable and highly quadrature-sensitive datasets.

For each: re-fit AGHQ13,17,21 from default initialisation; fit AGHQ21 from AGHQ13's estimated beta and covariance; fit AGHQ21 from a positive-definite initial covariance with rho=.9999; fit lme4 Laplace. Save all estimates, optimizer flags, Hessian information and the raw TP/FN/FP/TN counts.

An independently coded **tensor-product N(0,1) Gauss–Hermite quadrature** evaluates the *same binomial-normal marginal log likelihood* (including binomial coefficients) at each fitted parameter vector, with 61,81 and 101 nodes *per dimension*. Thus all fitted vectors are compared using a common objective at fixed parameters. This is distinct from blindly comparing each software package's internally approximated fitted log-likelihoods.

The exact rank-one model is profiled separately with rho exactly +1 or −1 and 201-node one-dimensional Gauss–Hermite quadrature. Its maximized likelihood is compared against the **best independently re-evaluated interior** candidate, not simply against one GLMMadaptive fit.

### Prespecified numerical decision rules (screening criteria, not hypothesis tests)

- **Integration adequate for this dataset and parameter vector:** difference \|LL_GH81−LL_GH101\| < 0.01 in log-likelihood units (more nodes or alternate integration otherwise). The 61-vs-101 value is reported for an additional rough check.
- **Alternative-start robustness:** no candidate starting from another value improves the *common* log-likelihood by more than 0.01 compared with the selected best. A well-behaved Hessian/optimizer convergence code strengthens but cannot alone prove maximization.
- **Interior versus singular:** positive difference LL_boundary−LL_best_interior >0.05 = rank-one candidate better than *all evaluated* interior fits. Negative <−0.05 = a better interior candidate was found. Magnitude ≤0.05 = numerically close / practically flat. These cutoffs describe **numerical separation** only, not p-values or formal confidence intervals.
- **Interpretation caution:** a boundary likelihood higher than all tested interior solutions does NOT exclude another, better interior optimum. Conversely, a finite interior optimum under a truly rank-one generating covariance is possible because of binomial sampling variability.

This design does not replace an exhaustive profile likelihood over rho and the two variances; it indicates which datasets warrant that more computationally expensive step.

## Reproducibility

From repository root with GLMMadaptive and lme4 installed:

    D3_OPT_REPS=2,4,8,13 D3_OPT_SCENARIOS=rho099_K160_low,rho1_K160_low Rscript scripts/19_phase_d3_common_objective_audit.R

The GitHub workflow \`.github/workflows/r-phase-d3-common-objective.yml\` runs the same R script and uploads: \`D3_selected_counts.csv\`, \`D3_common_objective_fits.csv\`, \`D3_common_objective_classification.csv\` and sessionInfo.

## Related package documentation

- [GLMMadaptive mixed_model API](https://drizopoulos.github.io/GLMMadaptive/reference/mixed_model.html): initial_values supplies fixed betas and covariance matrix D; optimizer methods available.
- [GLMMadaptive numerical optimization and integration vignette](https://drizopoulos.github.io/GLMMadaptive/articles/Optimization.html): adaptive GH and the hybrid EM/quasi-Newton algorithm.

### Important boundary-vs-interior classification correction

The first expanded 8-dataset run 50400617535 exposed an auditing problem: the `best_interior` label mistakenly included fitted lme4 solutions at **exactly singular covariance**, since it excluded only methods whose names began with `rank_one_`. The common-objective likelihood values remained numerically valid, but the earlier *classification label* was wrong.

Correct rule: classify as a **strictly positive-definite interior candidate** only a solution with nonzero marginal covariance (I² > 1e-6), |rho_hat| < 1−1e-8, successful fit, and finite independently computed common log-likelihood. All lme4 boundary fits are classified separately, and their common likelihood can be cross-checked against the independently optimized exact rank-one model.

For the four chosen replicates in each of the two true-rho populations, the independent exact singular candidate is compared with the **best genuinely interior** AGHQ or lme4 fit. This corrected separation is essential: near-exact agreement between lme4 rank-one and independently optimized rank-one confirms numerical consistency of the *boundary* likelihood; it does not independently show an interior optimum equivalent to the boundary.

This correction does not change the actual fitted parameters, the 8×8 model outcomes, or the conclusion that some default GLMMadaptive fits are suboptimal under a common high-precision likelihood. It only prevents treating one singular fit as evidence about the best interior fit.
