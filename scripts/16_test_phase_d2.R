# Phase D2 automated validation; includes actual model fitting.
# It verifies pairing, parameter ordering, binomial count preservation,
# finite covariance estimates, success/failure accounting, and population I2.
source("scripts/16_phase_d2_binomial_glmm.R")

stopifnot(nrow(scenarios)==7L,
          nrow(data)==nrow(scenarios)*N_REPS*3L,
          nrow(summary_table)==nrow(scenarios)*3L,
          nrow(paired)==nrow(scenarios),
          all(summary_table$attempted==N_REPS),
          all(summary_table$converged+
              summary_table$failed_or_nonconverged==N_REPS),
          all(paired$n_pair_total==N_REPS),
          all(paired$n_both_converged+paired$n_excluded==N_REPS),
          length(unique(data$scenario))==7L,
          all(data$population_I2>=0 & data$population_I2<=1))

# The primary fitted-binomial arm must actually succeed in >= one sample of
# each key scenario; ensure "workflow success" is not empty model evaluation.
for(sc in scenarios$scenario) {
  subset_s <- data[data$scenario==sc,]
  stopifnot(any(subset_s$method=="binomial_glmm_laplace_ml" &
                subset_s$status=="ok"))
}

# The theoretical population matrix is nonsingular when rho=0 and singular
# at rho=1, despite fixed positive marginal between-study variances.
pop0 <- scenarios$population_I2[scenarios$scenario=="rho0_K6_low"]
pop99 <- scenarios$population_I2[scenarios$scenario=="rho099_K160_low"]
pop1 <- scenarios$population_I2[scenarios$scenario=="rho1_K160_low"]
stopifnot(abs(pop0-0.771090220863763)<1e-8,
          abs(pop99-0.322121265808621)<1e-8,
          abs(pop1)<1e-15)

# Verify explicit Se / FPR ordering, rather than FPR / specificity.
probe <- data.frame(TP=c(1,2,3),FN=c(4,3,2),
                    FP=c(5,4,3),TN=c(1,2,3))
d <- long_DTA(probe)
stopifnot(identical(levels(d$endpoint),c("Se","FPR")),
          identical(d$successes,c(probe$TP,probe$FP)),
          identical(d$failures,c(probe$FN,probe$TN)),
          all(table(d$study)==2L))
for(m in unique(data$method)){
  z <- data[data$method==m & data$status=="ok",]
  if(nrow(z)){
    stopifnot(all(is.finite(z$estimated_I2)),
              all(z$estimated_I2>=0 & z$estimated_I2<=1),
              all(z$tau2_se>=0 & z$tau2_fpr>=0),
              all(z$psi_eig_ratio>=-1e-10 &
                  z$psi_eig_ratio<=1+1e-10),
              all(z$max_marginal_I2>=0 & z$max_marginal_I2<=1))
  }
}
files <- file.path(outdir,c("D2_scenarios.csv","D2_model_fits.csv",
                             "D2_model_comparison.csv",
                             "D2_paired_contrasts.csv","sessionInfo.txt"))
stopifnot(all(file.exists(files)),all(file.info(files)$size>0))
cat("PASS: D2 direct binomial GLMM and paired ML/REML comparisons.\n")
