# D3 regression tests, run from repository root.
source("scripts/17_phase_d3_quadrature.R")
stopifnot(nrow(scenarios)>0L,nrow(scenarios)<=7L,
          nrow(raw)==nrow(scenarios)*N_REPS*(1L+length(Q)),
          nrow(summary)==nrow(scenarios)*(1L+length(Q)),
          nrow(stability)==nrow(scenarios)*length(Q),
          all(summary$attempts==N_REPS),
          all(summary$successes+summary$failed==N_REPS),
          all(raw$population_I2>=0 & raw$population_I2<=1),
          all(scenarios$population_I2>=0 & scenarios$population_I2<=1))
# Correlation is 0, 0.9, .99 or 1, all previously studied.
for (cc in list(c("rho0_K6_low",0.771090220863763),
                c("rho099_K160_low",0.322121265808621),
                c("rho1_K160_low",0))) {
  ids <- which(scenarios$scenario==cc[1])
  if(length(ids))stopifnot(abs(scenarios$population_I2[ids]-
                             as.numeric(cc[2]))<1e-8)
}
# All matches must share the same seed and replicates.
for(s in unique(raw$scenario)){
  a <- raw[raw$scenario==s & raw$method=="lme4_Laplace",]
  for(m in unique(raw$method)){
    b <- raw[raw$scenario==s & raw$method==m,]
    a <- a[order(a$replicate),];b <- b[order(b$replicate),]
    stopifnot(identical(a$replicate,b$replicate),
              identical(a$seed,b$seed))
  }
}
if(!any(raw$method=="lme4_Laplace" & raw$status=="ok"))
  stop("No successful Laplace GLMM fits")
if(!any(grepl("^AGHQ_",raw$method) & raw$status=="ok"))
  stop("No successful AGHQ fits; do not treat workflow as successful")
valid <- raw[raw$status=="ok",]
stopifnot(all(valid$I2>=0 & valid$I2<=1),
          all(is.finite(valid$I2)),
          all(valid$eig_ratio>=-1e-8 &
              valid$eig_ratio<=1+1e-8),
          all(valid$tau2_Se>=0 & valid$tau2_FPR>=0))
for(f in c("D3_design.csv","D3_all_fits.csv","D3_summary.csv",
           "D3_quadrature_stability.csv","sessionInfo.txt"))
  stopifnot(file.exists(file.path(outdir,f)),
            file.info(file.path(outdir,f))$size>0)
cat("D3 checks PASS, including paired observations, full denominator accounting,",
    " and actually successful AGHQ integrations.\n")
