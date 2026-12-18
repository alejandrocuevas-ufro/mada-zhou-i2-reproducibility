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

## Verified common-objective example: rho_true=.99, K=160, 50/50, replicate 2

[Smoke GitHub Actions run 50400153567](https://github.com/alejandrocuevas-ufro/mada-zhou-i2-reproducibility/actions/runs/50400153567) passed with successful extraction and independent re-evaluation of all six interior fits plus two exact rank-one signs. All methods use precisely the same 160 synthetic study 2×2 tables, originally generated in Phase C/D1.

| Fitted candidate | Independent GH101 log likelihood | Fitted Zhou I² |
|---|---:|---:|
| GLMMadaptive AGHQ21, default start | −918.372351 | 23.769% |
| GLMMadaptive AGHQ21, warm AGHQ13 start | −918.292264 | 20.116% |
| GLMMadaptive AGHQ21, near-rho=1 initialisation | −918.153469 | 4.536% |
| lme4 Laplace, rank-one fitted covariance | −918.148595 | ≈0% |
| Exact rho=+1 rank-one, GH201 independent likelihood | **−918.148298** | **0%** |

The best reported GLMMadaptive q21 likelihood was raised by ≈0.219 units by changing the starting covariance. Its standard q21 fit had a formally positive Hessian minimum, demonstrating that an apparently converged local solution is not enough to establish the maximum of the full likelihood. The rank-one model was only ~0.005 higher than the best near-boundary GLMMadaptive fit; the boundary decision is therefore numerically delicate, unlike the material optimiser-start discrepancy.

Independent Python likelihood re-evaluation agreed with the R standard-normal GH101 calculation to **0.000131 absolute log-likelihood units at most** for this dataset. An independent Python L-BFGS-B fit with 101-node 2D Gaussian quadrature reached **−918.148480**, rho_hat≈0.999999775; this is within **0.000182** of the independent exact-rank-one GH201 optimum. The fitted-rho identification is effectively boundary-flat for this replicate. The Python calculation is an independent numerical cross-check, not proof of a global MLE.

**Correct interpretation:** The original q21 default solution was suboptimal among tried starts; once improved, the interior-versus-boundary distinction becomes practically negligible for these data. Consequently neither its I²=23.77% nor an exact zero should be reported uncritically as a uniquely identified measure of latent heterogeneity.

**Next validation gate:** the same test is currently configured for the prespecified original D3 replicas 2,4,8,13 in both true rho=.99 and 1 populations, [run 50400617535](https://github.com/alejandrocuevas-ufro/mada-zhou-i2-reproducibility/actions/runs/50400617535). The full analysis should only be summarized when completed and all numerics extracted. A reproducible workflow does not imply that an ongoing job has finished.
