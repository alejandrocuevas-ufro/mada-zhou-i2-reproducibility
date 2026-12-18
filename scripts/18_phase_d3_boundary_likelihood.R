# Phase D3 independent exact-rank-one boundary likelihood check.
# Motivated by log-Cholesky parameterization in GLMMadaptive, which excludes
# singular random-effect covariance at any finite transformed parameter.
#
# For *the same existing CRN replicate streams*, compare:
# (a) an adaptive 2D binomial-normal GLMM fit (q=13, q=21)
# (b) the BEST rank-one (rho=+1 or rho=-1) binomial-normal likelihood,
#     evaluated by independently coded 1D Gaussian quadrature with 61/101 nodes.
#
# Unlike the ordinary GLMMadaptive covariance optimizer, this arm allows
# exact PSD rank-one covariance, without imposing a nearly-singular floor.
#
# Run from repo root:
#   D3_BOUNDARY_REPS=5 Rscript scripts/18_phase_d3_boundary_likelihood.R
#
# This is a fixed set of existing D1/D2/D3 common random numbers, NOT a new
# Monte Carlo experiment. Do not interpret five replicates as frequencies.
suppressPackageStartupMessages(library(GLMMadaptive))
source("scripts/10_rng_streams.R")
n_rep <- suppressWarnings(as.integer(Sys.getenv("D3_BOUNDARY_REPS","5")))
if(length(n_rep)!=1L||is.na(n_rep)||n_rep<1L||n_rep>20L)
  stop("D3_BOUNDARY_REPS must be in 1..20")
outdir <- "phase_D3_boundary_outputs"
dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
mu <- c(2.0997,-1.2637); sd_between <- c(1.1746,.6381)
scenarios <- data.frame(
  scenario=c("rho099_K160_low","rho1_K160_low"),
  rho_true=c(.99,1),K=160L,nD=50L,nND=50L,scheme_id=1L,
  stringsAsFactors=FALSE
)

# Golub-Welsch Jacobi eigenproblem for *standard normal* GH quadrature:
#  weights positive, sum to 1 and moment E[Z^4]=3.
normal_quadrature <- function(q){
  stopifnot(q>=3L)
  J <- matrix(0,q,q)
  for(k in seq_len(q-1L)){
    J[k,k+1L] <- sqrt(k)
    J[k+1L,k] <- sqrt(k)
  }
  eg <- eigen(J,symmetric=TRUE)
  nodes <- eg$values
  weights <- eg$vectors[1,]^2
  ord <- order(nodes)
  nodes <- nodes[ord];weights <- weights[ord]
  # Eigenvector end components for very distant GH nodes can underflow
  # to exactly zero at n>=61; they have negligible Gaussian mass.
  # Drop only *zero* weights before taking log and renormalise.
  keep <- weights>0
  nodes <- nodes[keep];weights <- weights[keep]
  weights <- weights/sum(weights)
  stopifnot(abs(sum(weights)-1)<1e-12,
            abs(sum(weights*nodes^2)-1)<1e-10,
            abs(sum(weights*nodes^4)-3)<1e-9,
            all(weights>0))
  list(nodes=nodes,logw=log(weights))
}
gh61 <- normal_quadrature(61L)
gh101 <- normal_quadrature(101L)
gh201 <- normal_quadrature(201L)

rankone_loglik <- function(par, counts, signrho, rule=gh201){
  K <- nrow(counts);q <- length(rule$nodes)
  b <- par[1:2];s <- exp(par[3:4])
  if(any(!is.finite(c(b,s))))return(-Inf)
  eta1 <- b[1]+s[1]*rule$nodes
  eta2 <- b[2]+signrho*s[2]*rule$nodes
  pp1 <- matrix(rep(plogis(eta1),each=K),nrow=K,ncol=q)
  pp2 <- matrix(rep(plogis(eta2),each=K),nrow=K,ncol=q)
  L <- dbinom(matrix(counts$TP,K,q),size=matrix(counts$TP+counts$FN,K,q),
              prob=pp1,log=TRUE) +
       dbinom(matrix(counts$FP,K,q),size=matrix(counts$FP+counts$TN,K,q),
              prob=pp2,log=TRUE) +
       matrix(rule$logw,K,q,byrow=TRUE)
  m <- apply(L,1,max)
  if(any(!is.finite(m)))return(-Inf)
  sum(m+log(rowSums(exp(L-m))))
}

rankone_optimum <- function(counts,sgn){
  starts <- list(c(mu,log(sd_between)),
                 c(mu[1]+.15,mu[2]-.15,log(sd_between)),
                 c(mu[1]-.15,mu[2]+.15,log(sd_between*.8)))
  tries <- lapply(starts,function(start){
    tryCatch(optim(start,fn=function(p)-rankone_loglik(p,counts,sgn,gh201),
          method="L-BFGS-B",lower=c(-8,-8,-4,-4),
          upper=c(8,8,2,2),
          control=list(maxit=300,factr=1e8)),
      error=function(e)e)
  })
  fit <- Filter(function(x)!inherits(x,"error")&&is.finite(x$value),tries)
  if(!length(fit))return(data.frame(rankone_sign=sgn,status="error",
    logLik_201=NA_real_,logLik_101=NA_real_,logLik_61=NA_real_,quadrature_gap=NA_real_,
    converged=FALSE,beta_Se=NA_real_,beta_FPR=NA_real_,
    sd_Se=NA_real_,sd_FPR=NA_real_))
  vals <- vapply(fit,function(x)x$value,numeric(1))
  o <- fit[[which.min(vals)]]
  ll_201 <- rankone_loglik(o$par,counts,sgn,gh201)
  ll_101 <- rankone_loglik(o$par,counts,sgn,gh101)
  ll_61 <- rankone_loglik(o$par,counts,sgn,gh61)
  data.frame(rankone_sign=sgn,
    status=if(o$convergence==0)"ok" else "nonconverged",
    logLik_201=ll_201,logLik_101=ll_101,logLik_61=ll_61,
    quadrature_gap=ll_201-ll_101,
    converged=(o$convergence==0),
    beta_Se=o$par[1],beta_FPR=o$par[2],
    sd_Se=exp(o$par[3]),sd_FPR=exp(o$par[4]))
}

fit_aghq <- function(counts,q){
  K <- nrow(counts)
  d <- data.frame(
    study=factor(rep(seq_len(K),2)),
    endpoint=factor(rep(c("Se","FPR"),each=K),levels=c("Se","FPR")),
    successes=c(counts$TP,counts$FP),
    failures=c(counts$FN,counts$TN))
  warns <- character()
  fit <- tryCatch(withCallingHandlers(
    GLMMadaptive::mixed_model(
      fixed=cbind(successes,failures)~0+endpoint,
      random=~0+endpoint|study,data=d,family=binomial(),
      control=list(nAGQ=as.integer(q),iter_EM=20L,
                   iter_qN_outer=15L,optimizer="optim",
                   optim_method="BFGS")),
    warning=function(w){warns <<- c(warns,conditionMessage(w));
                        invokeRestart("muffleWarning")}),
    error=function(e)e)
  if(inherits(fit,"error"))
    return(data.frame(q=q,status="fit_error",reason=conditionMessage(fit),
      logLik=NA_real_,rho_hat=NA_real_,I2=NA_real_))
  o <- tryCatch({
    P <- as.matrix(fit$D)
    b <- as.numeric(fit$coefficients[c("endpointSe","endpointFPR")])
    r <- P[1,2]/sqrt(prod(diag(P)))
    w <- c((exp(b[1]+P[1,1]/2)+exp(-b[1]+P[1,1]/2)+2)/50,
           (exp(b[2]+P[2,2]/2)+exp(-b[2]+P[2,2]/2)+2)/50)
    root <- sqrt(max(det(P),0))/sqrt(prod(w))
    data.frame(q=q,status=if(isTRUE(fit$converged))"ok" else "nonconverged",
      reason=paste(unique(warns),collapse=" | "),
      logLik=as.numeric(fit$logLik),
      rho_hat=r,I2=root/(1+root))
  },error=function(e)e)
  if(inherits(o,"error"))
    return(data.frame(q=q,status="extraction_error",
      reason=conditionMessage(o),logLik=NA_real_,
      rho_hat=NA_real_,I2=NA_real_))
  o
}
ranks <- list();comparisons <- list()
idx <- 1L
for(ss in seq_len(nrow(scenarios))){
  sc <- scenarios[ss,]
  for(rep in seq_len(n_rep)){
    pool <- draw_latent_pool(1L,rep,160L)
    d <- counts_from_pool(pool,sc$K,sc$rho_true,50L,50L,mu,sd_between)
    aghq <- lapply(c(13L,21L),function(q)fit_aghq(d,q))
    rankfits <- lapply(c(-1,1),function(signrho)
      rankone_optimum(d,signrho))
    for(v in rankfits){
      v$scenario <- sc$scenario;v$replicate <- rep;v$seed <- pool$seed
      ranks[[length(ranks)+1L]] <- v
    }
    best_rank <- rankfits[[which.max(vapply(rankfits,function(x)
      x$logLik_201,numeric(1)))]]
    a13 <- aghq[[1]];a21 <- aghq[[2]]
    comparisons[[idx]] <- data.frame(
      scenario=sc$scenario,replicate=rep,seed=pool$seed,
      rankone_sign=best_rank$rankone_sign,
      ll_rankone=best_rank$logLik_201,
      quad101vs201=best_rank$quadrature_gap,
      ll_aghq13=a13$logLik,ll_aghq21=a21$logLik,
      aghq13_status=a13$status,aghq21_status=a21$status,
      ll_rankone_minus_aghq21=best_rank$logLik_201-a21$logLik,
      ll_aghq21_minus_aghq13=a21$logLik-a13$logLik,
      rho_aghq21=a21$rho_hat,I2_aghq21=a21$I2)
    idx <- idx+1L
    cat(sc$scenario,rep,
        "best singular rho",best_rank$rankone_sign,
        "rankoneLL - AGHQ21LL",round(best_rank$logLik_201-a21$logLik,5),
        "GH error 101vs201",round(best_rank$quadrature_gap,6),"\n")
    flush.console()
  }
}
rank_df <- do.call(rbind,ranks);cmp <- do.call(rbind,comparisons)
write.csv(rank_df,file.path(outdir,"D3_rankone_maxlik.csv"),row.names=FALSE)
write.csv(cmp,file.path(outdir,"D3_rankone_vs_AGHQ.csv"),row.names=FALSE)
capture.output({
  cat("D3 boundary likelihood audit. GH normal nodes: 61,101,201.\n")
  cat("All counts reuse D1/D2/D3 RNG stream 20261015; n_rep:",n_rep,"\n")
  print(sessionInfo())
},file=file.path(outdir,"sessionInfo.txt"))
cat("\nD3 boundary-likelihood comparison\n")
print(cmp[,c("scenario","replicate","rankone_sign",
            "quad101vs201","ll_rankone_minus_aghq21",
            "ll_aghq21_minus_aghq13","rho_aghq21","I2_aghq21")],
      digits=6,row.names=FALSE)

# These checks prevent silent success with missing boundary optimum or
# unstable quadrature. A genuine scientifically informative failure is retained
# in CSV and flagged rather than edited out of the sample.
stopifnot(nrow(cmp)==nrow(scenarios)*n_rep,
          all(is.finite(cmp$ll_rankone)),
          all(is.finite(cmp$ll_aghq21)),
          all(abs(cmp$quad101vs201)<0.005),
          all(cmp$aghq21_status=="ok"))
cat("PASS: independent rank-one GH likelihood compared against interior AGHQ21.\n")
