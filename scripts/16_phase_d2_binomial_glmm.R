# Phase D2 — matched counts, two-stage normal-normal vs binomial-normal GLMM
#
# Common-data contrast (each replicate, same TP/FN/FP/TN):
#   1 mada 0.5.12, normal-normal, ML (primary matched estimator)
#   2 mada 0.5.12, normal-normal, REML (Phase C/D1 reference)
#   3 lme4::glmer, correlated bivariate binomial-normal GLMM, ML/Laplace
#
# Rscript scripts/16_test_phase_d2.R
# D2_REPS=50 Rscript scripts/16_test_phase_d2.R
#
# This script uses existing Phase D1 common-random-numbers generator.
suppressPackageStartupMessages({
  library(mada)
  library(lme4)
})
stopifnot(as.character(packageVersion("mada")) == "0.5.12")
source("scripts/zhou_i2_utils.R")
source("scripts/10_rng_streams.R")

N_REPS <- suppressWarnings(as.integer(Sys.getenv("D2_REPS", "50")))
if (length(N_REPS) != 1L || is.na(N_REPS) || N_REPS < 1L ||
    N_REPS > 1000L) stop("D2_REPS must be in [1, 1000].")
outdir <- "phase_D2_outputs"
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
mu <- c(2.0997, -1.2637)
SD <- c(1.1746, .6381)

scenarios <- data.frame(
  scenario=c("rho0_K6_low","rho0_K20_low","rho099_K6_low",
             "rho09_K160_low","rho099_K160_low",
             "rho1_K160_low","rho099_K160_high"),
  rho_true=c(0,0,.99,.9,.99,1,.99),
  K=c(6L,20L,6L,160L,160L,160L,160L),
  nD=c(50L,50L,50L,50L,50L,50L,150L),
  nND=c(50L,50L,50L,50L,50L,50L,500L),
  scheme_id=c(1L,1L,1L,1L,1L,1L,2L),
  stringsAsFactors=FALSE
)

# Population target: compare all fits to same known generating covariance and
# expected within-study variance as in Phase C. The index is descriptive.
population_ZD <- function(rho,nD,nND) {
  var <- SD^2
  w <- c(
    (exp(mu[1]+var[1]/2)+exp(-mu[1]+var[1]/2)+2)/nD,
    (exp(mu[2]+var[2]/2)+exp(-mu[2]+var[2]/2)+2)/nND
  )
  rootT <- prod(SD) * sqrt((1-abs(rho))*(1+abs(rho)))
  rootT/(rootT+sqrt(prod(w)))
}
scenarios$population_I2 <- mapply(population_ZD,scenarios$rho_true,
                                  scenarios$nD,scenarios$nND)
write.csv(scenarios,file.path(outdir,"D2_scenarios.csv"),
          row.names=FALSE)

# Explicit two-row-per-study structure: false positive RATE, not specificity.
# No continuity correction is applied to the GLMM.
long_DTA <- function(counts) {
  n <- nrow(counts)
  ans <- data.frame(
    study=factor(rep(seq_len(n), times=2L)),
    endpoint=factor(rep(c("Se","FPR"),each=n),
                    levels=c("Se","FPR")),
    successes=c(counts$TP,counts$FP),
    failures=c(counts$FN,counts$TN)
  )
  stopifnot(nrow(ans)==2*n,
            all(ans$successes >= 0),all(ans$failures >= 0),
            all(ans$successes + ans$failures > 0),
            identical(as.numeric(ans$successes[seq_len(n)]),
                      as.numeric(counts$TP)),
            identical(as.numeric(ans$successes[n+seq_len(n)]),
                      as.numeric(counts$FP)))
  ans
}

empty_record <- function(method, counts) {
  data.frame(
    method=method, status="unknown", failure="",
    n_studies=nrow(counts),
    n_zero_cell_arms=sum(rowSums(counts[,c("TP","FN","FP","TN")]==0)>0),
    warning_count=0L, warnings="",
    optimizer_code=NA_integer_, optimizer_messages="",
    optimizer_hessian_min=NA_real_, optimizer_hessian_condition=NA_real_,
    is_singular_lme4=NA, rho_defined=NA,
    tau2_se=NA_real_,tau2_fpr=NA_real_,rho_hat=NA_real_,
    psi_eig_min=NA_real_,psi_eig_max=NA_real_,
    psi_eig_ratio=NA_real_, minimum_variance=NA_real_,
    estimated_I2=NA_real_, max_marginal_I2=NA_real_,
    direction_max_I2=NA_real_, direction_min_I2=NA_real_,
    stringsAsFactors=FALSE
  )
}

# Shared post-estimation index for both models, using the SAME definition of W.
# For binomial-normal GLMM, plug in estimated means, estimated covariance,
# and the uncorrected reference-standard sample sizes.
derive_index <- function(beta,Psi,counts) {
  stopifnot(length(beta)==2L,identical(dim(Psi),c(2L,2L)),
            all(is.finite(c(beta,Psi))),
            max(abs(Psi-t(Psi)))<1e-7)
  eig <- eigen((Psi+t(Psi))/2,symmetric=TRUE,
               only.values=TRUE)$values
  if (min(eig) < -1e-7*max(1,max(abs(eig))))
    stop("estimated covariance materially indefinite")
  eig <- sort(pmax(eig,0))
  v <- diag(Psi)
  if(any(v < 0)) stop("negative marginal variance")
  nd <- counts$TP+counts$FN
  nn <- counts$FP+counts$TN
  if (any(nd<=0) || any(nn<=0))stop("invalid reference denominators")
  W <- c((exp(beta[1]+v[1]/2)+exp(-beta[1]+v[1]/2)+2)*mean(1/nd),
         (exp(beta[2]+v[2]/2)+exp(-beta[2]+v[2]/2)+2)*mean(1/nn))
  if(any(!is.finite(W)) || any(W<=0))stop("invalid W")
  e <- eigen(diag(1/sqrt(W)) %*% Psi %*% diag(1/sqrt(W)),
             symmetric=TRUE,only.values=TRUE)$values
  e <- sort(pmax(e,0))
  rootT <- sqrt(prod(e))
  estimated_I2 <- rootT/(1+rootT)
  # Correlation undefined if either marginal variance estimated at zero.
  rho <- if(all(v>1e-12)) {
    max(-1,min(1,Psi[1,2]/sqrt(prod(v))))
  } else NA_real_
  list(
    tau2_se=v[1], tau2_fpr=v[2], rho_hat=rho,
    rho_defined=is.finite(rho),
    psi_eig_min=eig[1],psi_eig_max=eig[2],
    psi_eig_ratio=if(eig[2]>0) eig[1]/eig[2] else 0,
    minimum_variance=min(v),
    estimated_I2=estimated_I2,
    max_marginal_I2=max(v/(v+W)),
    direction_max_I2=max(e/(1+e)),
    direction_min_I2=min(e/(1+e))
  )
}

run_mada <- function(counts, method=c("ml","reml")) {
  method <- match.arg(method)
  o <- empty_record(paste0("mada_",method),counts)
  warnings <- character()
  fit <- tryCatch(withCallingHandlers(
    mada::reitsma(counts,method=method,correction=.5,
                  correction.control="all"),
    warning=function(w){warnings <<- c(warnings,conditionMessage(w));
                        invokeRestart("muffleWarning")}),
    error=function(e)e)
  o$warning_count <- length(warnings)
  o$warnings <- paste(unique(warnings),collapse=" | ")
  if(inherits(fit,"error")){
    o$status <- "fit_error";o$failure <- conditionMessage(fit);return(o)
  }
  # mada's mvmeta object exposes a convergence logical and niter; note that
  # convergence TRUE does not rule out a covariance boundary optimum.
  conv <- fit$converged
  if(length(conv)==1 && !is.na(conv)) {
    o$optimizer_code <- if(isTRUE(conv))0L else 1L
    if(!isTRUE(conv)){o$optimizer_messages <- "mada converged=FALSE"}
  }
  derived <- tryCatch(
    derive_index(as.numeric(fit$coefficients),fit$Psi,counts),
    error=function(e)e)
  if(inherits(derived,"error")){
    o$status <- "extraction_error";o$failure <- conditionMessage(derived)
    return(o)
  }
  for(nm in names(derived))o[[nm]] <- derived[[nm]]
  o$status <- if(isTRUE(o$optimizer_code == 1L))"nonconverged" else "ok"
  o
}

run_binomial <- function(counts) {
  o <- empty_record("binomial_glmm_laplace_ml",counts)
  warnings <- character()
  fit <- tryCatch(withCallingHandlers(
    lme4::glmer(cbind(successes,failures) ~ 0 + endpoint +
                 (0 + endpoint | study),
                data=long_DTA(counts),family=binomial(link="logit"),
                nAGQ=1L,
                control=lme4::glmerControl(
                  optimizer="bobyqa",calc.derivs=TRUE,
                  optCtrl=list(maxfun=100000))),
    warning=function(w){warnings <<- c(warnings,conditionMessage(w));
                        invokeRestart("muffleWarning")}),
    error=function(e)e)
  o$warning_count <- length(warnings)
  o$warnings <- paste(unique(warnings),collapse=" | ")
  if(inherits(fit,"error")){
    o$status <- "fit_error";o$failure <- conditionMessage(fit);return(o)
  }
  op <- fit@optinfo
  o$optimizer_code <- if(length(op$conv$opt)==1)as.integer(op$conv$opt) else NA_integer_
  messages <- op$conv$lme4$messages
  o$optimizer_messages <- paste(unique(messages),collapse=" | ")
  o$is_singular_lme4 <- lme4::isSingular(fit,tol=1e-4)
  if(!is.null(op$derivs$Hessian)){
    H <- (op$derivs$Hessian+t(op$derivs$Hessian))/2
    h <- eigen(H,symmetric=TRUE,only.values=TRUE)$values
    o$optimizer_hessian_min <- min(h)
    if(max(abs(h))>0)
      o$optimizer_hessian_condition <-
        max(abs(h))/max(min(abs(h)),.Machine$double.eps)
  }
  derived <- tryCatch({
    beta <- lme4::fixef(fit)[c("endpointSe","endpointFPR")]
    Psi <- as.matrix(lme4::VarCorr(fit)$study)
    Psi <- Psi[c("endpointSe","endpointFPR"),
               c("endpointSe","endpointFPR"),drop=FALSE]
    derive_index(as.numeric(beta),Psi,counts)
  },error=function(e)e)
  if(inherits(derived,"error")){
    o$status <- "extraction_error";o$failure <- conditionMessage(derived)
    return(o)
  }
  for(nm in names(derived))o[[nm]] <- derived[[nm]]
  # A singular random-effects covariance is a *substantive outcome*;
  # lme4's "boundary (singular) fit" warning is NOT an optimizer failure.
  # Keep singular fits and their I2 values in the convergence denominator.
  actual_failures <- messages[!grepl("boundary \\(singular\\) fit", messages)]
  o$status <- if((!is.na(o$optimizer_code) && o$optimizer_code != 0L) ||
                  length(actual_failures)>0L)"nonconverged" else "ok"
  o
}

# Reproducibility: same (scheme_id, replicate) pool reused for all cells,
# and smaller K use prefixes of larger K. This is paired across methods too.
records <- list()
ii <- 1L
for(s in seq_len(nrow(scenarios))){
  sc <- scenarios[s,]
  for(rep in seq_len(N_REPS)){
    pool <- draw_latent_pool(sc$scheme_id,rep,160L)
    counts <- counts_from_pool(pool,sc$K,sc$rho_true,
                               sc$nD,sc$nND,mu,SD)
    three <- list(run_mada(counts,"ml"),run_mada(counts,"reml"),
                  run_binomial(counts))
    for(row in three){
      row$scenario <- sc$scenario
      row$rho_true <- sc$rho_true
      row$K <- sc$K;row$nD <- sc$nD;row$nND <- sc$nND
      row$replicate <- rep
      row$seed <- pool$seed
      row$population_I2 <- sc$population_I2
      row$estimated_boundary <- row$status=="ok" &&
        is.finite(row$rho_hat) && abs(row$rho_hat)>=.999
      row$covariance_rank_deficient <- row$status=="ok" &&
        is.finite(row$psi_eig_ratio) && row$psi_eig_ratio<1e-8
      row$discordant_low_I2 <- row$status=="ok" &&
        is.finite(row$estimated_I2) &&
        row$estimated_I2<.05 && row$population_I2>=.25
      records[[ii]] <- row
      ii <- ii+1L
    }
  }
  cat("D2 completed scenario",sc$scenario,"of",nrow(scenarios),"\n")
  flush.console()
}
data <- do.call(rbind,records)
rownames(data) <- NULL
write.csv(data,file.path(outdir,"D2_model_fits.csv"),row.names=FALSE)

mean_ok <- function(x) if(length(x))mean(x) else NA_real_
q <- function(x,p) {
  x <- x[is.finite(x)]
  if(!length(x))return(NA_real_)
  as.numeric(quantile(x,probs=p,names=FALSE))
}
groups <- unique(data[,c("scenario","method")])
summary_rows <- lapply(seq_len(nrow(groups)),function(j){
  x <- data[data$scenario==groups$scenario[j] &
            data$method==groups$method[j],]
  good <- x[x$status=="ok",]
  data.frame(scenario=groups$scenario[j],method=groups$method[j],
             rho_true=x$rho_true[1],K=x$K[1],nD=x$nD[1],nND=x$nND[1],
             population_I2=x$population_I2[1],attempted=nrow(x),
             converged=nrow(good),failed_or_nonconverged=nrow(x)-nrow(good),
             warning_fraction=mean(x$warning_count>0),
             optimizer_problem_fraction=mean(x$status!="ok"),
             singular_lme4_fraction=mean_ok(good$is_singular_lme4[!is.na(good$is_singular_lme4)]),
             boundary_rho_fraction=mean_ok(good$estimated_boundary),
             rank_deficient_fraction=mean_ok(good$covariance_rank_deficient),
             discordance_fraction=mean_ok(good$discordant_low_I2),
             I2_median=q(good$estimated_I2,.5),
             I2_mean=mean_ok(good$estimated_I2),
             I2_p025=q(good$estimated_I2,.025),
             I2_p975=q(good$estimated_I2,.975),
             tau2_se_median=q(good$tau2_se,.5),
             tau2_fpr_median=q(good$tau2_fpr,.5),
             rho_median=q(good$rho_hat,.5),
             stringsAsFactors=FALSE)
})
summary_table <- do.call(rbind,summary_rows)
write.csv(summary_table,file.path(outdir,"D2_model_comparison.csv"),
          row.names=FALSE)

# Paired difference GLMM minus mada ML on *same counts*; only both
# converged pairs contribute. Report exclusion counts.
paired <- lapply(scenarios$scenario,function(sc){
  d <- subset(data,scenario==sc)
  ml <- d[d$method=="mada_ml",]
  gl <- d[d$method=="binomial_glmm_laplace_ml",]
  ml <- ml[order(ml$replicate),];gl <- gl[order(gl$replicate),]
  stopifnot(identical(ml$replicate,gl$replicate),
            identical(ml$seed,gl$seed))
  both <- ml$status=="ok" & gl$status=="ok"
  data.frame(
    scenario=sc,n_pair_total=nrow(ml),n_both_converged=sum(both),
    n_excluded=sum(!both),
    mean_paired_difference_I2=if(any(both))
      mean(gl$estimated_I2[both]-ml$estimated_I2[both]) else NA_real_,
    mean_paired_difference_rank_deficient=if(any(both))
      mean(gl$covariance_rank_deficient[both]-
             ml$covariance_rank_deficient[both]) else NA_real_,
    mean_paired_difference_discordance=if(any(both))
      mean(gl$discordant_low_I2[both]-
             ml$discordant_low_I2[both]) else NA_real_,
    stringsAsFactors=FALSE)
})
paired <- do.call(rbind,paired)
write.csv(paired,file.path(outdir,"D2_paired_contrasts.csv"),
          row.names=FALSE)

capture.output({
  cat("Phase D2, RNG:",RNG_KIND,"seed:",RNG_BASE_SEED,
      "\nN_REPS per scenario:",N_REPS,"\n")
  cat("Model methods: mada ML, mada REML, lme4 GLMM ML Laplace nAGQ=1\n")
  print(sessionInfo())
},file=file.path(outdir,"sessionInfo.txt"))
cat("\nPhase D2: full status table\n")
print(table(data$method,data$status))
cat("\nPhase D2 comparison (all I2 are proportions)\n")
print(summary_table[,c("scenario","method","converged",
                      "boundary_rho_fraction","rank_deficient_fraction",
                      "discordance_fraction","I2_median")],
      digits=4,row.names=FALSE)
cat("\nPhase D2 paired comparisons\n")
print(paired,digits=4,row.names=FALSE)
