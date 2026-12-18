# D3 focused audit of maxima using a COMMON, independently computed likelihood.
# Existing (scheme 1, replicate) L'Ecuyer streams from D1/D2/D3; NO new Monte Carlo.
#
# Rscript scripts/19_phase_d3_common_objective_audit.R
# D3_OPT_REPS=2,4,8,13 Rscript scripts/19_phase_d3_common_objective_audit.R
#
# This is NOT a proof of a global maximum. It tests the obtained candidate
# against alternative starts, positive definite interiors, an *exact* rank-one
# covariance and independent fixed-parameter likelihood quadrature.
suppressPackageStartupMessages({
  library(GLMMadaptive)
  library(lme4)
})
source("scripts/10_rng_streams.R")
mu0 <- c(2.0997,-1.2637)
sd0 <- c(1.1746,.6381)
reps <- suppressWarnings(as.integer(strsplit(
  Sys.getenv("D3_OPT_REPS","2,4,8,13"),",",fixed=TRUE)[[1]]))
if (anyNA(reps)||!length(reps)||any(reps<1|reps>20)||
    anyDuplicated(reps))stop("D3_OPT_REPS must be distinct 1..20")
groups <- data.frame(
  scenario=c("rho099_K160_low","rho1_K160_low"),
  rho_true=c(.99,1),stringsAsFactors=FALSE)
chosen <- trimws(strsplit(Sys.getenv("D3_OPT_SCENARIOS",
                     "rho099_K160_low,rho1_K160_low"),",",fixed=TRUE)[[1]])
if(!length(chosen)||!all(chosen %in% groups$scenario))
  stop("D3_OPT_SCENARIOS invalid")
groups <- groups[groups$scenario %in% chosen,,drop=FALSE]
dir.create("phase_D3_optimum_outputs",showWarnings=FALSE,recursive=TRUE)
outdir <- "phase_D3_optimum_outputs"

# Golub-Welsch Gaussian quadrature under N(0,1), with negligible
# zero-weight tail nodes removed before log(). Independently validate moments.
normal_gh <- function(q){
  stopifnot(q>=5)
  J <- matrix(0,q,q)
  for(i in seq_len(q-1L)){
    J[i,i+1L] <- sqrt(i)
    J[i+1L,i] <- sqrt(i)
  }
  eig <- eigen(J,symmetric=TRUE)
  w <- eig$vectors[1,]^2
  z <- eig$values
  keep <- w>0
  w <- w[keep];z <- z[keep]
  o <- order(z)
  z <- z[o];w <- w[o]/sum(w)
  stopifnot(abs(sum(w*z^2)-1)<1e-9,
            abs(sum(w*z^4)-3)<1e-8,
            all(is.finite(log(w))))
  list(z=z,logw=log(w))
}
GH <- list(q61=normal_gh(61L),q81=normal_gh(81L),
           q101=normal_gh(101L),q201=normal_gh(201L))

# Both likelihoods explicitly include binomial coefficients. These are
# common to fitted models and exact singular-boundary models.
softplus <- function(x)pmax(x,0)+log1p(exp(-abs(x)))
stable_sum <- function(x){
  m <- max(x)
  if(!is.finite(m))return(-Inf)
  m+log(sum(exp(x-m)))
}
ll_2d <- function(beta,P,counts,gh){
  stopifnot(length(beta)==2L,identical(dim(P),c(2L,2L)))
  if(any(!is.finite(c(beta,P))))return(NA_real_)
  P <- (P+t(P))/2
  ev <- eigen(P,symmetric=TRUE)
  if(min(ev$values)< -1e-7)return(NA_real_)
  # Eigen square root works also for PSD rank-one, unlike chol().
  B <- ev$vectors %*% diag(sqrt(pmax(ev$values,0)),2L)
  q <- length(gh$z)
  z1 <- rep(gh$z,each=q); z2 <- rep(gh$z,times=q)
  et1 <- beta[1]+B[1,1]*z1+B[1,2]*z2
  et2 <- beta[2]+B[2,1]*z1+B[2,2]*z2
  lw <- rep(gh$logw,each=q)+rep(gh$logw,times=q)
  nd <- counts$TP+counts$FN
  nn <- counts$FP+counts$TN
  # For each study, vectorize across the Gaussian node grid.
  ll <- 0
  for(i in seq_len(nrow(counts))){
    terms <- lchoose(nd[i],counts$TP[i])+
      lchoose(nn[i],counts$FP[i])+
      counts$TP[i]*et1 - nd[i]*softplus(et1)+
      counts$FP[i]*et2 - nn[i]*softplus(et2)+lw
    ll <- ll+stable_sum(terms)
  }
  ll
}
# Rank-one normal random effects reduce exactly to one-dimensional integral.
ll_rankone <- function(par,counts,signrho,gh){
  b <- par[1:2];s <- exp(par[3:4])
  x <- gh$z
  e1 <- b[1]+s[1]*x
  e2 <- b[2]+signrho*s[2]*x
  lp <- 0
  nd <- counts$TP+counts$FN
  nn <- counts$FP+counts$TN
  for(i in seq_len(nrow(counts))){
    terms <- lchoose(nd[i],counts$TP[i])+
      lchoose(nn[i],counts$FP[i])+
      counts$TP[i]*e1-nd[i]*softplus(e1)+
      counts$FP[i]*e2-nn[i]*softplus(e2)+gh$logw
    lp <- lp+stable_sum(terms)
  }
  lp
}
fit_rankone <- function(counts,signrho){
  starts <- list(c(mu0,log(sd0)),
                 c(mu0+c(.12,-.12),log(sd0*.85)),
                 c(mu0-c(.12,-.12),log(sd0*1.15)))
  trial <- lapply(starts,function(z)tryCatch(
    optim(z,function(p)-ll_rankone(p,counts,signrho,GH$q201),
      method="L-BFGS-B",
      lower=c(-8,-8,-4,-4),
      upper=c(8,8,2,2),control=list(maxit=400,factr=1e7)),
    error=function(e)e))
  trial <- Filter(function(x)!inherits(x,"error")&&
                             is.finite(x$value),trial)
  if(!length(trial))return(NULL)
  opt <- trial[[which.min(vapply(trial,function(x)x$value,1.0))]]
  L101 <- ll_rankone(opt$par,counts,signrho,GH$q101)
  L201 <- ll_rankone(opt$par,counts,signrho,GH$q201)
  data.frame(method=paste0("rank_one_",if(signrho>0)"plus" else "minus"),
     status=if(opt$convergence==0)"ok" else "nonconverged",
     optimizer_code=opt$convergence,optim_hessian_min=NA_real_,
     fit_logLik=NA_real_,
     common_logLik_61=NA_real_,common_logLik_81=NA_real_,
     common_logLik_101=L101,common_logLik_201=L201,
     delta_GH101_201=L201-L101,
     betaSe=opt$par[1],betaFPR=opt$par[2],
     tau2Se=exp(2*opt$par[3]),tau2FPR=exp(2*opt$par[4]),
     rho_hat=signrho,I2=0,
     elapsed_sec=NA_real_,warnings="",reason="",stringsAsFactors=FALSE)
}
long_counts <- function(counts){
  n <- nrow(counts)
  data.frame(study=factor(rep(seq_len(n),times=2)),
     endpoint=factor(rep(c("Se","FPR"),each=n),levels=c("Se","FPR")),
     successes=c(counts$TP,counts$FP),
     failures=c(counts$FN,counts$TN))
}
extract_index <- function(b,P,counts){
  v <- diag(P)
  nd <- counts$TP+counts$FN;nn <- counts$FP+counts$TN
  W <- c((exp(b[1]+v[1]/2)+exp(-b[1]+v[1]/2)+2)*mean(1/nd),
         (exp(b[2]+v[2]/2)+exp(-b[2]+v[2]/2)+2)*mean(1/nn))
  detP <- max(0,det(P))
  T <- sqrt(detP/prod(W))
  T/(1+T)
}
record_model <- function(fit,counts,method,elapsed, warnings){
  if(inherits(fit,"error"))
    return(data.frame(method=method,status="fit_error",
      optimizer_code=NA_integer_,optim_hessian_min=NA_real_,
      fit_logLik=NA_real_,
      common_logLik_61=NA_real_,common_logLik_81=NA_real_,
      common_logLik_101=NA_real_,common_logLik_201=NA_real_,
      delta_GH101_201=NA_real_,
      betaSe=NA_real_,betaFPR=NA_real_,tau2Se=NA_real_,
      tau2FPR=NA_real_,rho_hat=NA_real_,I2=NA_real_,
      elapsed_sec=elapsed,warnings=paste(warnings,collapse=" | "),
      reason=conditionMessage(fit)))
  tmp <- tryCatch({
    if(inherits(fit,"glmerMod")){
      b <- as.numeric(lme4::fixef(fit)[c("endpointSe","endpointFPR")])
      P <- as.matrix(lme4::VarCorr(fit)$study)
      P <- P[c("endpointSe","endpointFPR"),
             c("endpointSe","endpointFPR"),drop=FALSE]
      ec <- fit@optinfo$conv$opt
      oc <- if(length(ec))as.integer(ec) else 0L
      H <- fit@optinfo$derivs$Hessian
      hmin <- if(is.matrix(H))
        min(eigen((H+t(H))/2,symmetric=TRUE,
                 only.values=TRUE)$values) else NA_real_
      valid <- (oc==0L)
      fitLL <- as.numeric(stats::logLik(fit))
    }else{
      b <- as.numeric(fit$coefficients[c("endpointSe","endpointFPR")])
      P <- as.matrix(fit$D)
      H <- fit$Hessian
      hmin <- if(is.matrix(H))
        min(eigen((H+t(H))/2,symmetric=TRUE,
                 only.values=TRUE)$values) else NA_real_
      oc <- if(isTRUE(fit$converged))0L else 1L
      valid <- isTRUE(fit$converged)
      fitLL <- as.numeric(fit$logLik)
    }
    if(anyNA(c(b,P))||length(b)!=2L)stop("invalid coefficients")
    if(!identical(dim(P),c(2L,2L)))stop("invalid covariance dimension")
    L61 <- ll_2d(b,P,counts,GH$q61)
    L81 <- ll_2d(b,P,counts,GH$q81)
    L101 <- ll_2d(b,P,counts,GH$q101)
    list(
      method=method,status=if(valid)"ok" else "nonconverged",
      optimizer_code=oc,optim_hessian_min=hmin,fit_logLik=fitLL,
      common_logLik_61=L61,common_logLik_81=L81,
      common_logLik_101=L101,common_logLik_201=NA_real_,
      delta_GH101_201=NA_real_,
      betaSe=b[1],betaFPR=b[2],
      tau2Se=P[1,1],tau2FPR=P[2,2],
      rho_hat=if(all(diag(P)>1e-12))
        P[1,2]/sqrt(prod(diag(P))) else NA_real_,
      I2=extract_index(b,P,counts),
      elapsed_sec=elapsed,warnings=paste(unique(warnings),collapse=" | "),
      reason="")
  },error=function(e)e)
  if(inherits(tmp,"error"))return(record_model(tmp,counts,method,
                                               elapsed,warnings))
  as.data.frame(tmp,stringsAsFactors=FALSE)
}
fit_aghq <- function(d,q,start=NULL,tag="default"){
  warnings <- character()
  st <- proc.time()[["elapsed"]]
  fit <- tryCatch(withCallingHandlers(
    GLMMadaptive::mixed_model(
      fixed=cbind(successes,failures)~0+endpoint,
      random=~0+endpoint|study,data=d,family=binomial(),
      initial_values=start,
      control=list(nAGQ=as.integer(q),iter_EM=20L,
                   iter_qN_outer=15L,
                   optimizer="optim",optim_method="BFGS")),
    warning=function(w){warnings <<- c(warnings,conditionMessage(w));
                        invokeRestart("muffleWarning")}),
    error=function(e)e)
  list(fit=fit,elapsed=proc.time()[["elapsed"]]-st,
       warnings=warnings,tag=paste0("AGHQ_",q,"_",tag))
}
fit_lme4 <- function(d){
  warnings <- character()
  st <- proc.time()[["elapsed"]]
  fit <- tryCatch(withCallingHandlers(
    lme4::glmer(cbind(successes,failures)~0+endpoint+
      (0+endpoint|study),data=d,family=binomial(),nAGQ=1L,
      control=lme4::glmerControl(optimizer="bobyqa",calc.derivs=TRUE,
                                optCtrl=list(maxfun=100000))),
    warning=function(w){warnings <<- c(warnings,conditionMessage(w));
                        invokeRestart("muffleWarning")}),
    error=function(e)e)
  list(fit=fit,elapsed=proc.time()[["elapsed"]]-st,
       warnings=warnings,tag="lme4_Laplace")
}
records <- list();rawcounts <- list()
for(si in seq_len(nrow(groups))){
 sc <- groups[si,]
 for(rep in reps){
  pool <- draw_latent_pool(1L,rep,160L)
  cts <- counts_from_pool(pool,160L,sc$rho_true,50L,50L,mu0,sd0)
  cts$scenario <- sc$scenario
  cts$replicate <- rep
  cts$study <- seq_len(nrow(cts))
  rawcounts[[length(rawcounts)+1L]] <- cts
  cts <- cts[,c("TP","FN","FP","TN")]
  d <- long_counts(cts)
  q13 <- fit_aghq(d,13L)
  q17 <- fit_aghq(d,17L)
  q21 <- fit_aghq(d,21L)
  fitlist <- list(q13,q17,q21)
  if(!inherits(q13$fit,"error")){
    b <- as.numeric(q13$fit$coefficients[
      c("endpointSe","endpointFPR")])
    P <- as.matrix(q13$fit$D)
    if(length(b)==2L && identical(dim(P),c(2L,2L))&&
        all(is.finite(c(b,P))))
      fitlist[[length(fitlist)+1L]] <-
        fit_aghq(d,21L,start=list(betas=b,D=P),tag="warm_q13")
  }
  # Near-boundary starting covariance is strictly positive definite.
  Dnear <- diag(sd0) %*%
     matrix(c(1,.9999,.9999,1),2,2) %*% diag(sd0)
  fitlist[[length(fitlist)+1L]] <-
    fit_aghq(d,21L,start=list(betas=mu0,D=Dnear),
             tag="near_boundary_start")
  fitlist[[length(fitlist)+1L]] <- fit_lme4(d)
  rs <- lapply(fitlist,function(f){
    record_model(f$fit,cts,f$tag,f$elapsed,f$warnings)})
  rs <- c(rs,list(fit_rankone(cts,+1),fit_rankone(cts,-1)))
  rs <- Filter(Negate(is.null),rs)
  for(x in rs){
    x$scenario <- sc$scenario;x$replicate <- rep
    x$seed <- pool$seed;x$rho_true <- sc$rho_true
    records[[length(records)+1L]] <- x
  }
  cat("common-objective D3",sc$scenario,"rep",rep,
      "model successes:",paste(vapply(rs,function(x)x$status,""),collapse=","),
      "\n")
  flush.console()
 }
}
fits <- do.call(rbind,records)
counts_df <- do.call(rbind,rawcounts)
write.csv(fits,file.path(outdir,"D3_common_objective_fits.csv"),row.names=FALSE)
write.csv(counts_df,file.path(outdir,"D3_selected_counts.csv"),row.names=FALSE)

# For each dataset, compare all *approximate* interior solutions under
# the same independent standard-normal GH101 log-likelihood.
# The rank-one subset is a genuine boundary candidate with GH201.
checks <- lapply(split(fits,list(fits$scenario,fits$replicate),drop=TRUE),
   function(x){
    rank <- x[grepl("^rank_one_",x$method) & x$status=="ok",,drop=FALSE]
    # A singular lme4 fit is ALSO a boundary candidate, even when it did
    # not come from the explicitly constrained rank-one optimizer. Do not
    # label it "interior" simply because its method != rank_one_plus.
    # The absolute correlation check excludes exact and roundoff-rank-one
    # covariance; the positive I2 threshold additionally excludes cases
    # with one estimated marginal variance collapsing to zero.
    pd <- !grepl("^rank_one_",x$method) & x$status=="ok" &
          is.finite(x$common_logLik_101) &
          is.finite(x$rho_hat) & (abs(x$rho_hat)<1-1e-8) &
          is.finite(x$I2) & (x$I2>1e-6)
    inter <- x[pd,,drop=FALSE]
    boundary_other <- x[!grepl("^rank_one_",x$method) &
                          x$status=="ok" & !pd &
                          is.finite(x$common_logLik_101),,drop=FALSE]
    if(!nrow(rank)||!nrow(inter))
      return(data.frame(scenario=x$scenario[1],
         replicate=x$replicate[1],n_interior=nrow(inter),
         rank_vs_best_interior=NA_real_,best_interior="not-available",
         GH61_101_max_abs=NA_real_))
    best <- inter[which.max(inter$common_logLik_101),,drop=FALSE]
    rankbest <- rank[which.max(rank$common_logLik_201),,drop=FALSE]
    data.frame(scenario=x$scenario[1],replicate=x$replicate[1],
      n_interior=nrow(inter),
      rank_vs_best_interior=rankbest$common_logLik_201-
         best$common_logLik_101,
      best_interior=best$method,
      GH61_101_max_abs=max(abs(inter$common_logLik_101-
                               inter$common_logLik_61)),
      GH81_101_max_abs=max(abs(inter$common_logLik_101-
                               inter$common_logLik_81)),
      rank_GH101_201_abs=abs(rankbest$delta_GH101_201),
      nonrankone_boundary_candidates=nrow(boundary_other),
      best_nonrankone_boundary_logLik=if(nrow(boundary_other))
        max(boundary_other$common_logLik_101) else NA_real_,
      best_interior_I2=best$I2,
      best_interior_hessian_min=best$optim_hessian_min,
      stringsAsFactors=FALSE)
   })
summary <- do.call(rbind,checks)
rownames(summary) <- NULL
write.csv(summary,file.path(outdir,"D3_common_objective_classification.csv"),
          row.names=FALSE)
capture.output({
  cat("Phase D3 common parameter evaluation. GH: 61,81,101 (2D),",
      "101,201 (rank-one)\n")
  cat("Replicates:",paste(reps,collapse=",")," scenarios:",
      paste(groups$scenario,collapse=","),"\n")
  print(sessionInfo())
},file=file.path(outdir,"sessionInfo.txt"))

cat("\nD3 common-objective classification\n")
print(summary,digits=6,row.names=FALSE)
cat("\nStatuses\n");print(table(fits$method,fits$status))

# We require meaningful data + successful independent objective extraction.
stopifnot(nrow(fits)>0, nrow(summary)==nrow(groups)*length(reps),
          all(is.finite(summary$rank_vs_best_interior)),
          all(is.finite(summary$GH81_101_max_abs)),
          all(is.finite(summary$rank_GH101_201_abs)),
          all(summary$best_interior_I2>1e-6),
          all(summary$n_interior>=1L))
cat("PASS: full common-objective likelihood evaluations and boundary comparison\n")
