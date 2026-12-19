# Independent critical review of external audit — 19 December 2026

**Scope.** Audit methodological interpretation and preservation, not treat external review as authority. All estimates below are model-dependent; do not claim a global MLE merely because a package declares convergence.

## Findings: accepted, qualified, or awaiting independent replication

### 1. Structural determinant and original mada error — confirmed

For positive marginal variances det(Psi)=tau2_Se*tau2_FPR*(1-rho^2). Rank-one Psi yields Zhou–Dendukuri I²=0, **meaning zero 2D generalized volume, not absence of marginal heterogeneity**. This mathematical fact is distinct from the implementation errors in mada 0.5.12. The permanent published-reanalysis CSV gives ECG I² 9.227995% (native) vs 53.188037% (reconstructed). Preserve this separation in the manuscript.

### 2. TCCS ischemic, eight analytic arms — independent replication confirms substantive model dependence

An independent Python/SciPy two-dimensional binomial-normal ML calculation, with multiple starting values and direct TP/FN/FP/TN binomial likelihood, refitted the eight original TCCS ischemic records in data/published_reanalyses_2x2.csv. Best estimates: rho≈−0.7584, I²≈37.26%, tau2_Se≈0.5056, tau2_FPR≈3.5188. Independent 61- and 81-node normal GH reevaluation produced virtually the same log likelihood (approximately −36.96558). Compare the original normal-normal REML mada rho≈−1 and I²=0.00256359%. This strongly supports the auditor's numeric observation. It **does not** prove the latent population correlation is interior or identify the true model; the normal-normal analysis and binomial analysis have different observation likelihoods and ML/REML estimation. Eight analysis arms should not automatically be described as eight independent source cohorts; Postert 1998/99 independence remains unverified.

The so-called hemorrhagic K=4 dataset mixes **three TCCS study arms and Sarwal 2022 POCUS B-mode**. The independent binomial ML estimate is close to rho=+1 with I²≈0, consistent with the audit, but K=4 and technology mixing preclude a strong diagnostic headline. Describe the mixed subgroup correctly.

The auditor's qualitative claim about a broad exact-binomial rho profile is **supported in part**, but "almost equally likely from −1 to +0.3" is too strong. An independent fixed-rho profile optimized all nuisance parameters under a direct binomial-normal likelihood using GH51: relative deviances at rho≈−1,−0.9,−0.7584,−0.5,0,+0.3 were 0.549,0.156,0,0.299,1.955,3.693, respectively. The +0.3 value is therefore substantially less supported than the optimum (relative likelihood about exp(−3.693/2)=0.158) although precision remains weak. The profile is descriptive, NOT a calibrated 95% confidence interval. Correct the empirical TCCS illustration, making it a demonstration of specification sensitivity.

### 3. D3 numerical maxima — strong correction, but an excessive categorical claim

Existing 20-replicate D3 high-order runs and the eight fixed-data likelihood audit show strong dependence on parameter constraints, integration and initial values. GLMMadaptive's log-Cholesky covariance parametrization excludes exactly singular Psi at finite parameters; lme4 can return a rank-one estimate. Therefore the 0/20 exact-singularity phenomenon under one fit implementation is **not** independent evidence of higher precision or of lower error.

The eight-case audit used four replicate IDs (2,4,8,13) at two true-rho scenarios (0.99 and 1) **paired by common random numbers**: they are eight different fitted datasets, but only four independent RNG streams/pairs. In six cases the exact-rank-one likelihood and best strictly positive-definite fit were almost tied (+0.002 to +0.006 logLik difference); in two (the replicate-4 datasets), an interior fit improved logLik by 3.099 and 2.800 relative to rank one. Some default AGHQ21 fits were demonstrably suboptimal even with reassuring optimizer convergence and local Hessian curvature. See docs/PHASE_D3_MAXIMA_RESULTS_20261218.md.

The auditor's rates 15/20 (rho=.99) and 17/20 (rho=1) of *exact* rank-one maxima are **not independently verified by the project's eight-case checks**. These rates are plausible and directionally consistent, but need reproducible code, full 40-case profile data, nuisance reoptimization and independent integration tolerances. Saying 'lme4 acertaba' universally is unjustified: an approximate Laplace fit can land at the correct boundary in some cases but need not find the maximum in every case. D3 should no longer claim AGHQ 'fixes' the boundary problem simply because GLMMadaptive excludes the exact boundary.

### 4. D1 small-K and continuity correction — quantities confirmed, attribution qualified

The repository's permanently committed results/D1_design_factor_summary.csv and results/D1_oracle_summary.csv contain true rho=0, K=6, nD=nND=50:
- 32.5% of approximate mada fits with I² <5%;
- 21.25% of matched normal-normal oracle fits with I² <5%;
- different endpoint: exactly boundary-rho frequencies were 10.75% versus 15.75%.

The 21.25/32.5≈65% ratio is a **descriptive quotient, not a causal attribution** that 'two thirds of failures' derive from one unique component; oracle normal data differ from approximated transformed binomial data. Report denominators and common RNG matching without claiming identifiability of individual causes.

At true rho=.99, K=160 and 50/50, changing continuity correction to only zero-containing study tables increased estimated tau2_Se / generated tau2_Se from 0.71066 to 0.79180. The difference divided by the original attenuation (1−0.71066) is about 28.0%. This is a particular decomposition of **marginal variance attenuation**, not 28% of total Zhou I² bias or boundary rate. The remaining distortion may arise from the two-stage normal approximation, but the two sources should not be claimed additive without a factorial causal design.

### 5. Riley (2007) and Jackson et al. (2012): important prior art — confirmed

Riley et al., BMC Med Res Methodol 2007;7:3, DOI https://doi.org/10.1186/1471-2288-7-3, already studied estimates of between-study correlation equal to ±1 for bivariate normal random-effects meta-analysis, particularly with few studies or substantial within-study variation. Their result must be cited; do not claim discovery of boundary correlations here.

Jackson, White & Riley, Stat Med 2012;31:3805–3820, DOI https://doi.org/10.1002/sim.5453, proposed a published multivariate I_R² precision-impact measure. For equal within-study covariance matrices, the descriptive V=1−sqrt(det(W)/det(W+Psi)) agrees with two-dimensional I_R² when W is the common within covariance. **For unequal study precisions, the quantities are different.** Recalculation for the actual eight TCCS ischemic records gave I_R²=**60.069%** using the same normal-normal Psi and C_F=inv(sum inv(S_i)), C_R=inv(sum inv(S_i+Psi)), I_R²=1−sqrt(det(C_F)/det(C_R)). The Phase A illustrative V was 39.88%. I_R² is a complementary *distinct estimand*, not a correction to the Zhou statistic.

### 6. Data loss and durable recovery — verified with proper provenance labels

Original October 2026 GitHub Actions artifacts for B run 38835153868 and C run 38837447182 no longer appear. A full **original local Phase C ZIP** was recovered and verified, containing 15,000 fitted model rows, 150 summary rows and 132 population scenario rows. Original corrected C figure bundle also exists.

A reproducible **recovery run for B** (50484501674) generated 1,600 bootstrap fit-level rows, matching the October report's summary outcomes. The B archive must be labelled **regenerated**, not the expired original. D2 original fits (1,050) and all original available D3 runs (560, 700, 200, plus rank-one and eight-case model checks) were downloaded and verified; original artifacts expire in January 2027.

A local checked ZIP with SHA256 manifest is available in this conversation: I2_Zhou_respaldo_completo_replicas_B_C_D2_D3_20261219.zip. This local bundle is separate from permanent repository storage.

The repository now has a dedicated archival workflow in .github/workflows/archive-research-data.yml. It has already committed B/D2/D3 to a Git branch archive/research-data-20261219, under results/archived_runs/, which was independently verified by directly fetching several CSV files. It also regenerates Phase C using the version-controlled scripts, seed and mada 0.5.12; compare the **regenerated** C rows and summaries to the recovered original October ZIP before interpreting numerical identity. The archive branch should be reviewed and merged to main for durable discoverability.

## Recommended corrections and sequencing

1. Rewrite TCCS as a model-sensitivity case; label the K=4 hemorrhagic data correctly; investigate source-cohort overlap.
2. Correct bibliographic novelty: Riley 2007 boundary-estimation work and Jackson et al. 2012 I_R² are existing contributions.
3. Remove categorical claims that AGHQ cures near-zero heterogeneity, and distinguish rank-one truth, sampled boundary MLE, interior MLE, numerical approximation, and stopping/initialisation artifacts.
4. Request or reproduce the auditor's full 40 fixed-rho binomial-normal likelihood profiles to check 15/20 and 17/20; do not treat them as established facts until replicated.
5. Prespecify calibrated profiles/uncertainty and sensitivity over both marginal random-effects variance magnitudes and per-study sizes before a large simulation extension. Report tau2_Se, tau2_FPR, rho, both marginal indices, eigenspectrum, original Zhou I² and properly computed I_R² alongside, not as substitutes for one another.
6. Keep a distinct communication track for the native mada implementation fix versus the independent statistical problem of a determinant-based volume index and near-boundary fitting.

## Key external references

- Riley RD et al. 2007. DOI: https://doi.org/10.1186/1471-2288-7-3.
- Jackson D, White IR, Riley RD. 2012. DOI: https://doi.org/10.1002/sim.5453.
- Zhou Y, Dendukuri N. 2014. DOI: https://doi.org/10.1002/sim.6115.
