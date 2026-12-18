# D3: assess Laplace vs two-dimensional adaptive Gauss-Hermite quadrature
# for directly fitted bivariate binomial-normal DTA meta-analysis.
#
# Reproducible from repository root:
# D3_REPS=20 D3_QUADS=5,9,13 Rscript scripts/17_test_phase_d3.R
#
# D1/D2 CRN: the identical 2x2 counts in every model comparison.
# Model: TP|FN logit Se, FP|TN logit FPR, correlated 2D study effects.
suppressPackageStartupMessages({
  library(lme4)
  library(GLMMadaptive)
})
source("scripts/10_rng_streams.R")
N_REPS <- suppressWarnings(as.integer(Sys.getenv("D3_REPS", "20")))
if (length(N_REPS)!=1L || is.na(N_REPS) || N_REPS<1 || N_REPS>500L)
  stop("D3_REPS must be 1..500")
quad_txt <- Sys.getenv("D3_QUADS","5,9,13")
Q <- suppressWarnings(as.integer(strsplit(quad_txt,",",fixed=TRUE)[[1]]))
if (anyNA(Q) || any(Q<1L | Q>25L) || length(unique(Q))!=length(Q))
  stop("D3_QUADS must be unique integer values from 1 to 25")
Q <- sort(Q)
D3_mu <- c(2.0997,-1.2637)
D3_sd <- c(1.1746,.6381)
outdir <- "phase_D3_outputs"
dir.create(outdir,showWarnings=FALSE,recursive=TRUE)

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

population_I2 <- function(rho,nD,nND){
  v <- D3_sd^2
  w <- c((exp(D3_mu[1]+v[1]/2)+exp(-D3_mu[1]+v[1]/2)+2)/nD,
         (exp(D3_mu[2]+v[2]/2)+exp(-D3_mu[2]+v[2]/2)+2)/nND)
  t <- prod(D3_sd)*sqrt((1-abs(rho))*(1+abs(rho)))
  t/(t+sqrt(prod(w)))
}
scenarios$population_I2 <- mapply(population_I2,
  scenarios$rho_true,scenarios$nD,scenarios$nND)
# Optional targeted deep-accuracy probe. Never alter random-number streams:
# each replicate's seed depends on scheme and replicate, not on scenario order.
target <- trimws(strsplit(Sys.getenv("D3_SCENARIOS",""),",",fixed=TRUE)[[1]])
target <- target[nzchar(target)]
if (length(target)) {
  if(!all(target %in% scenarios$scenario))
    stop("D3_SCENARIOS contains unknown scenario labels")
  scenarios <- scenarios[scenarios$scenario %in% target,,drop=FALSE]
  rownames(scenarios) <- NULL
}
write.csv(scenarios,file.path(outdir,"D3_design.csv"),row.names=FALSE)

prepare_long <- function(counts){
  n <- nrow(counts)
  data.frame(
    study=factor(rep(seq_len(n),2L)),
    endpoint=factor(rep(c("Se","FPR"),each=n),levels=c("Se","FPR")),
    successes=c(counts$TP,counts$FP),
    failures=c(counts$FN,counts$TN)
  )
}

# Identical post-fit statistic across models, never mada's native I2.
# Return explicit near-boundary diagnostics and the two generalized eigenvalues.
derived <- function(b,P,counts){
  if(!is.matrix(P)||!identical(dim(P),c(2L,2L))||
     any(!is.finite(P))||length(b)!=2L||any(!is.finite(b)))stop("invalid b/Psi")
  P <- (P+t(P))/2
  v <- diag(P)
  eig <- sort(eigen(P,symmetric=TRUE,only.values=TRUE)$values)
  if (min(eig) < (-1e-8 * max(1, max(abs(eig)))))
    stop("covariance not PSD")
  eig <- pmax(eig,0)
  if(any(v<0))stop("negative marginal variance")
  nd <- counts$TP+counts$FN
  nn <- counts$FP+counts$TN
  W <- c((exp(b[1]+v[1]/2)+exp(-b[1]+v[1]/2)+2)*mean(1/nd),
         (exp(b[2]+v[2]/2)+exp(-b[2]+v[2]/2)+2)*mean(1/nn))
  standard <- diag(1/sqrt(W)) %*% P %*% diag(1/sqrt(W))
  ee <- pmax(eigen(standard,symmetric=TRUE,only.values=TRUE)$values,0)
  root <- sqrt(prod(ee))
  rho <- if(all(v>1e-12))P[1,2]/sqrt(prod(v)) else NA_real_
  if(is.finite(rho)){
    if(abs(rho)>1+1e-7)stop("rho invalid")
    rho <- max(-1,min(1,rho))
  }
  list(tau2_Se=v[1],tau2_FPR=v[2],rho_hat=rho,
       eig_min=eig[1],eig_max=eig[2],
       eig_ratio=if(eig[2]>0)eig[1]/eig[2] else 0,
       I2=root/(1+root),
       marginal_I2_Se=v[1]/(v[1]+W[1]),
       marginal_I2_FPR=v[2]/(v[2]+W[2]),
       directional_max=max(ee/(1+ee)),
       directional_min=min(ee/(1+ee)))
}
blank <- function(method,counts,q=NA_integer_){
  data.frame(method=method,nAGQ=q,status="unknown",reason="",
    warnings="",warning_count=0L,
    converged=NA,optimizer_code=NA_integer_,hessian_min=NA_real_,
    logLik=NA_real_,elapsed_sec=NA_real_,
    tau2_Se=NA_real_,tau2_FPR=NA_real_,rho_hat=NA_real_,
    eig_min=NA_real_,eig_max=NA_real_,eig_ratio=NA_real_,
    I2=NA_real_,marginal_I2_Se=NA_real_,marginal_I2_FPR=NA_real_,
    directional_max=NA_real_,directional_min=NA_real_,
    n_zero_cell_studies=sum(rowSums(counts==0)>0),stringsAsFactors=FALSE)
}
runner <- function(counts,q=NULL){
  d <- prepare_long(counts)
  method <- if(is.null(q))"lme4_Laplace" else paste0("AGHQ_",q)
  o <- blank(method,counts,if(is.null(q))NA_integer_ else q)
  warnings <- character()
  start <- proc.time()[["elapsed"]]
  fit <- tryCatch(withCallingHandlers({
    if(is.null(q)){
      lme4::glmer(cbind(successes,failures) ~ 0+endpoint+
         (0+endpoint|study), data=d, family=binomial(),
         nAGQ=1L,control=lme4::glmerControl(
           optimizer="bobyqa",calc.derivs=TRUE,
           optCtrl=list(maxfun=100000)))
    }else{
      GLMMadaptive::mixed_model(
        fixed=cbind(successes,failures) ~ 0 + endpoint,
        random=~ 0 + endpoint | study,
        data=d, family=binomial(),
        control=list(nAGQ=as.integer(q),iter_EM=20L,
                     iter_qN_outer=15L,
                     optimizer="optim",optim_method="BFGS"))
    }
  },warning=function(w){
    warnings <<- c(warnings,conditionMessage(w))
    invokeRestart("muffleWarning")
  }),error=function(e)e)
  o$elapsed_sec <- proc.time()[["elapsed"]]-start
  o$warnings <- paste(unique(warnings),collapse=" | ")
  o$warning_count <- length(warnings)
  if(inherits(fit,"error")){
    o$status <- "fit_error";o$reason <- conditionMessage(fit)
    return(o)
  }
  tmp <- tryCatch({
    if(is.null(q)){
      b <- as.numeric(lme4::fixef(fit)[c("endpointSe","endpointFPR")])
      P <- as.matrix(lme4::VarCorr(fit)$study)
      P <- P[c("endpointSe","endpointFPR"),
             c("endpointSe","endpointFPR"),drop=FALSE]
      opt <- fit@optinfo
      code <- if(length(opt$conv$opt))as.integer(opt$conv$opt) else NA_integer_
      msgs <- opt$conv$lme4$messages
      # Singular boundary is not an optimizer nonconvergence reason.
      true_problem <- msgs[!grepl("boundary \\(singular\\) fit",msgs)]
      h <- if(is.matrix(opt$derivs$Hessian))
        min(eigen((opt$derivs$Hessian+t(opt$derivs$Hessian))/2,
                  symmetric=TRUE,only.values=TRUE)$values)
        else NA_real_
      list(b=b,P=P,logLik=as.numeric(stats::logLik(fit)),
           converged=(is.na(code)||code==0)&&!length(true_problem),
           code=code,hessian_min=h)
    }else{
      b <- as.numeric(fit$coefficients[c("endpointSe","endpointFPR")])
      # The random-effect ordering must match model matrix columns.
      P <- as.matrix(fit$D)
      if(!identical(dim(P),c(2L,2L)))stop("AGHQ random covariance not 2x2")
      expected <- colnames(model.matrix(~0+endpoint,d))
      if(!is.null(rownames(P))){
        if(!all(expected %in% rownames(P)))stop("AGHQ covariance names differ")
        P <- P[expected,expected,drop=FALSE]
      }
      H <- fit$Hessian
      h <- if(is.matrix(H)&&all(is.finite(H)))
        min(eigen((H+t(H))/2,symmetric=TRUE,
                  only.values=TRUE)$values) else NA_real_
      list(b=b,P=P,logLik=as.numeric(fit$logLik),
           converged=isTRUE(fit$converged),
           code=if(isTRUE(fit$converged))0L else 1L,
           hessian_min=h)
    }
  },error=function(e)e)
  if(inherits(tmp,"error")){
    o$status <- "extraction_error";o$reason <- conditionMessage(tmp)
    return(o)
  }
  o$converged <- tmp$converged
  o$optimizer_code <- tmp$code
  o$hessian_min <- tmp$hessian_min
  o$logLik <- tmp$logLik
  deriv <- tryCatch(derived(tmp$b,tmp$P,counts),error=function(e)e)
  if(inherits(deriv,"error")){
    o$status <- "derived_error";o$reason <- conditionMessage(deriv)
    return(o)
  }
  for(nm in names(deriv))o[[nm]] <- deriv[[nm]]
  o$status <- if(isTRUE(tmp$converged))"ok" else "nonconverged"
  o
}
records <- list()
i <- 1L
for(s in seq_len(nrow(scenarios))){
  sc <- scenarios[s,]
  for(rep in seq_len(N_REPS)){
    pool <- draw_latent_pool(sc$scheme_id,rep,160L)
    counts <- counts_from_pool(pool,sc$K,sc$rho_true,sc$nD,sc$nND,D3_mu,D3_sd)
    fits <- c(list(runner(counts,NULL)),lapply(Q,function(qq)runner(counts,qq)))
    for(x in fits){
      x$scenario <- sc$scenario
      x$replicate <- rep
      x$seed <- pool$seed
      x$K <- sc$K
      x$nD <- sc$nD
      x$nND <- sc$nND
      x$rho_true <- sc$rho_true
      x$population_I2 <- sc$population_I2
      x$boundary_rho <- x$status=="ok" && is.finite(x$rho_hat) &&
                        abs(x$rho_hat)>=.999
      x$rank_deficient <- x$status=="ok" && is.finite(x$eig_ratio) &&
                          x$eig_ratio<1e-8
      x$low_discordant <- x$status=="ok" && is.finite(x$I2) &&
                          x$I2<.05 && x$population_I2>=.25
      records[[i]] <- x
      i <- i+1L
    }
  }
  cat("D3 scenario completed:",sc$scenario,"\n")
  flush.console()
}
raw <- do.call(rbind,records)
rownames(raw) <- NULL
write.csv(raw,file.path(outdir,"D3_all_fits.csv"),row.names=FALSE)

# Only make within-AGHQ comparisons on matches, use 13 as reference where
# available; never treat between-quadrature likelihood differences as
# independent samples.
base <- paste0("AGHQ_",max(Q))
stability <- do.call(rbind,lapply(seq_len(nrow(scenarios)),function(s){
  sc <- scenarios$scenario[s]
  df <- raw[raw$scenario==sc,]
  ref <- df[df$method==base,]
  ref <- ref[order(ref$replicate),]
  do.call(rbind,lapply(Q,function(q){
    cur <- df[df$method==paste0("AGHQ_",q),]
    cur <- cur[order(cur$replicate),]
    stopifnot(identical(cur$seed,ref$seed),identical(cur$replicate,ref$replicate))
    both <- cur$status=="ok" & ref$status=="ok"
    data.frame(scenario=sc,q=q,reference=max(Q),
      available_pairs=sum(both),excluded=sum(!both),
      median_abs_delta_I2=if(any(both))
        median(abs(cur$I2[both]-ref$I2[both])) else NA_real_,
      median_abs_delta_rho=if(any(both))
        median(abs(cur$rho_hat[both]-ref$rho_hat[both]),na.rm=TRUE)
        else NA_real_,
      median_abs_delta_logLik=if(any(both))
        median(abs(cur$logLik[both]-ref$logLik[both]))
        else NA_real_,stringsAsFactors=FALSE)
  }))
}))
write.csv(stability,file.path(outdir,"D3_quadrature_stability.csv"),
          row.names=FALSE)

summary <- do.call(rbind,lapply(unique(raw$scenario),function(sc){
  do.call(rbind,lapply(unique(raw$method),function(m){
    d <- raw[raw$scenario==sc & raw$method==m,]
    good <- d[d$status=="ok",]
    f <- function(field)if(nrow(good))mean(good[[field]]) else NA_real_
    med <- function(field)if(nrow(good))median(good[[field]]) else NA_real_
    data.frame(scenario=sc,method=m,
      attempts=nrow(d),successes=nrow(good),failed=nrow(d)-nrow(good),
      boundary_fraction=f("boundary_rho"),
      rank_deficient_fraction=f("rank_deficient"),
      low_discordance_fraction=f("low_discordant"),
      median_I2=med("I2"),median_rho=med("rho_hat"),
      median_tau2_Se=med("tau2_Se"),median_tau2_FPR=med("tau2_FPR"),
      median_elapsed_sec=med("elapsed_sec"),
      population_I2=d$population_I2[1],rho_true=d$rho_true[1],
      K=d$K[1],nD=d$nD[1],nND=d$nND[1],
      stringsAsFactors=FALSE)
  }))
}))
write.csv(summary,file.path(outdir,"D3_summary.csv"),row.names=FALSE)

capture.output({
 cat("Phase D3: Laplace vs AGHQ, R project 2026-12-17\n")
 cat("Replications/scenario:",N_REPS,"\nQuad points:",paste(Q,collapse=","),"\n")
 print(sessionInfo())
},file=file.path(outdir,"sessionInfo.txt"))

cat("\nPhase D3 model fit outcomes\n")
print(table(raw$method,raw$status))
cat("\nPhase D3 summary\n")
print(summary[,c("scenario","method","successes","boundary_fraction",
 "rank_deficient_fraction","low_discordance_fraction","median_I2")],
 row.names=FALSE,digits=3)
cat("\nPhase D3 quadrature stability vs highest points\n")
print(stability,row.names=FALSE,digits=3)
