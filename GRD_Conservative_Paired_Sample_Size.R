# GRD: conservative-boundary paired comparisons + sample-size search
# Chien-Hua Wu / Statistics in Medicine revision (synthetic IBS design)
# Base R only (recommended R >= 4.2). No clinical patient data are needed.
#
# Terminal:
#   Rscript GRD_Conservative_Paired_Sample_Size.R --mode=quick --study=both
#   Rscript GRD_Conservative_Paired_Sample_Size.R --mode=full --study=paired
#   Rscript GRD_Conservative_Paired_Sample_Size.R --mode=full --study=size
#   Rscript GRD_Conservative_Paired_Sample_Size.R --mode=full --study=both --n-grid=360,450,540,720,900,1200,1500,1800 --out=GRD_full_extended
#   Add --resume to resume an interrupted run with IDENTICAL settings and code.
#
# RStudio:
#   source("GRD_Conservative_Paired_Sample_Size.R")
#   run_grd(mode="quick", study="both")
#   run_grd(mode="full", study="both")
#
# IMPORTANT: quick/pilot results are diagnostics only, NOT submission results.
# New boundaries are fitted from scratch; these are not the historical Table 4
# boundary vectors. All tables use the allocation-probability estimator in
# BOTH streams, not the conventional count-normalized estimator.
# Human DMC acceptance, clinical recommendations & end-to-end reporting time
# are NOT simulated by this program.

options(stringsAsFactors = FALSE, digits = 16)

# ---- 1. IBS data-generating models -----------------------------------------
ibs_scenarios <- function() {
  # Matches §6.1/§S5.1.2. The combined case uses mean=0.42, heterogeneous
  # SDs (1,1.5,2), and standardized t5. Alternative means add 0, .235, .47.
  make <- function(name, m=-0.58, sd=rep(1,3), err="normal")
    list(name=name, m=m, sd=rep(sd, length.out=3), err=err)
  list(
    make("matched"),
    make("mean_lower", m=-1.58),
    make("mean_higher", m=0.42),
    make("scale_small", sd=0.75),
    make("scale_large", sd=1.5),
    make("heteroscedastic", sd=c(1,1.5,2)),
    make("heavy_t5", err="t5"),
    make("skew_lognormal", err="lognormal"),
    make("combined_shift_scale_heavy", m=0.42, sd=c(1,1.5,2), err="t5")
  )
}

privacy_epsilon <- function(eta) {
  ifelse(eta == 0, Inf, log(1 + 3 * (1-eta)/eta))
}

look_schedule <- function(N) {
  N <- as.integer(N)
  stopifnot(N >= 9L)
  k <- as.integer(round(N*c(1/3,2/3,1)))
  stopifnot(k[3] == N, all(diff(k)>0), k[1]>2)
  k
}

spending <- function(t, alpha) {
  ans <- numeric(length(t))
  positive <- t > 0
  ans[positive] <- 2*pnorm(-qnorm(1-alpha/2)/sqrt(t[positive]))
  ans
}

cp_upper <- function(x,n,gamma) {
  # One-sided Clopper-Pearson upper limit; gamma = noncoverage probability.
  stopifnot(length(n)==1L, n>0, gamma>0, gamma<1,
            all(x>=0 & x<=n))
  out <- rep(1, length(x)); ii <- x < n
  out[ii] <- qbeta(1-gamma, x[ii]+1, n-x[ii])
  out
}
cp_lower <- function(x,n,gamma) {
  stopifnot(length(n)==1L, n>0, gamma>0, gamma<1,
            all(x>=0 & x<=n))
  out <- numeric(length(x)); ii <- x > 0
  out[ii] <- qbeta(gamma, x[ii], n-x[ii]+1)
  out
}

# ---- 2. Immutable routing and paired Wald paths ---------------------------
# Equal allocation p=(1/3,1/3,1/3), Theta_eta=(1-eta)I+eta*p*1'.
# For C = [I_2,-1_2], C P^(-1) Theta_eta^(-1) e_J Y
#       = 3/(1-eta) * (1{J=1}-1{J=3}, 1{J=2}-1{J=3})' * Y.
# The common scalar cancels exactly in the studentized Wald statistic.
# Thus group sums and squared sums are sufficient to compute W; the eta=0
# stream is exactly the original-label allocation-probability estimator.
# This optimized formula is specific to three arms with EQUAL independent
# allocation and constant eta. Do not use it for other allocation ratios.

wald_from_groups <- function(S, Q, n, tol=1e-12) {
  # S and Q: B x 3 matrices of cumulative sum(Y), sum(Y^2) by label.
  a <- S[,1L]-S[,3L]; b <- S[,2L]-S[,3L]
  v11 <- (Q[,1L]+Q[,3L]-a*a/n)/(n-1)
  v22 <- (Q[,2L]+Q[,3L]-b*b/n)/(n-1)
  v12 <- (Q[,3L]-a*b/n)/(n-1)
  detv <- v11*v22-v12*v12
  valid <- is.finite(detv) & is.finite(v11) & is.finite(v22) &
    v11>0 & v22>0 & detv>tol*v11*v22
  w <- rep(NA_real_, nrow(S))
  w[valid] <- (v22[valid]*a[valid]^2 - 2*v12[valid]*a[valid]*b[valid] +
                  v11[valid]*b[valid]^2)/(n*detv[valid])
  # Only clamp negligible negative values from floating-point roundoff.
  tiny <- is.finite(w) & w<0 & w>=-1e-10
  w[tiny] <- 0
  w[!is.finite(w) | w<0] <- NA_real_
  w
}

# One batch of independently generated participants in a single stage.
# For normal outcomes use exact conditional normal sufficient statistics:
# counts of (original label, redraw label, U band) are multinomial; within a
# cell, sample sum and centered sum of squares are independent Gaussian /
# chi-square draws. This is distributionally identical to individual normal
# outcomes, not a Gaussian approximation to the Wald paths. Shared cell
# moments create genuinely paired streams across all routing strengths.
normal_stage <- function(B, n, eta, mu, sd) {
  edges <- sort(unique(c(0, eta, 1)))
  widths <- diff(edges)
  cells <- expand.grid(A=1:3, D=1:3, band=seq_along(widths))
  prob <- widths[cells$band]/9
  counts <- rmultinom(B, size=n, prob=prob)
  E <- length(eta)
  S <- Q <- array(0, dim=c(B,3L,E))
  for (c in seq_len(nrow(cells))) {
    a <- cells$A[c]; d <- cells$D[c]
    nn <- counts[c,]
    sm <- nn*mu[a]+sqrt(nn)*sd[a]*rnorm(B)
    # rchisq(df=0) is the point mass at zero.
    ss <- sm^2/pmax(nn,1)+sd[a]^2*rchisq(B,df=pmax(nn-1,0))
    for (e in seq_len(E)) {
      # U is in [edges[band], edges[band+1]); use redraw if U<eta.
      j <- if (edges[cells$band[c]+1L] <= eta[e]) d else a
      S[,j,e] <- S[,j,e]+sm
      Q[,j,e] <- Q[,j,e]+ss
    }
  }
  list(S=S,Q=Q)
}

# Heavy-tailed/skewed cases are generated at participant level.
nonnormal_stage <- function(B,n,eta,mu,sd,err) {
  nn <- B*n
  A <- matrix(sample.int(3L,nn,replace=TRUE),nrow=B)
  D <- matrix(sample.int(3L,nn,replace=TRUE),nrow=B)
  U <- matrix(runif(nn),nrow=B)
  error <- switch(err,
    t5=rt(nn,df=5)*sqrt(3/5),
    lognormal=(exp(rnorm(nn))-exp(1/2))/sqrt(exp(2)-exp(1)),
    stop("Unknown error distribution: ",err))
  Y <- matrix(mu[as.vector(A)] + sd[as.vector(A)]*error,nrow=B)
  Y2 <- Y^2
  E <- length(eta); S <- Q <- array(0,dim=c(B,3L,E))
  for (e in seq_len(E)) {
    J <- A
    redraw <- U < eta[e]
    J[redraw] <- D[redraw]
    for (j in 1:3) {
      z <- J==j
      S[,j,e] <- rowSums(Y*z)
      Q[,j,e] <- rowSums(Y2*z)
    }
  }
  list(S=S,Q=Q)
}

simulate_paths <- function(M,N,eta,scen,alternative=FALSE,batch=512L,
                           tol=1e-12,seed_state=NULL) {
  if (!is.null(seed_state)) assign(".Random.seed",seed_state,envir=.GlobalEnv)
  stopifnot(M>=1,batch>=1, length(eta)>0, eta[1]==0,
            all(diff(eta)>0),all(eta>=0 & eta<1))
  looks <- look_schedule(N); stage <- diff(c(0L,looks)); K <- length(looks)
  E <- length(eta)
  mu <- rep(scen$m,3)+if(alternative) c(0,.235,.47) else rep(0,3)
  W <- array(NA_real_,dim=c(M,K,E))
  for (start in seq.int(1L,M,by=batch)) {
    ii <- start:min(start+batch-1L,M); B <- length(ii)
    S <- Q <- array(0,dim=c(B,3L,E))
    for (k in seq_len(K)) {
      z <- if(scen$err=="normal")
        normal_stage(B,stage[k],eta,mu,scen$sd) else
        nonnormal_stage(B,stage[k],eta,mu,scen$sd,scen$err)
      S <- S+z$S; Q <- Q+z$Q   # historical contributions NEVER rerouted
      for (e in seq_len(E))
        W[ii,k,e] <- wald_from_groups(matrix(S[,,e],nrow=B,ncol=3),
                                    matrix(Q[,,e],nrow=B,ncol=3),
                                    looks[k],tol)
    }
  }
  W
}

# ---- 3. Conservative calibration (finite nuisance grid) -------------------
# Fixed threshold uses first-crossing counts among survivors but divides by
# the ORIGINAL B, never by the number of survivors.
# At each look, fit the smallest pooled candidate satisfying the adaptive
# beta score <= alpha_fit spending increment for every nuisance scenario.
# These adaptive scores are fitting devices, NOT valid post-selection
# confidence intervals. Independent validation below provides the audit.
max_allowed_count <- function(B, target, gamma_score) {
  if (cp_upper(0,B,gamma_score)>target) return(-1L)
  lo <- 0L; hi <- B
  while (lo<hi) {
    mid <- as.integer(ceiling((lo+hi)/2))
    if (cp_upper(mid,B,gamma_score)<=target) lo <- mid else hi <- mid-1L
  }
  lo
}

crossings <- function(W,b,looks) {
  M <- nrow(W); K <- ncol(W)
  stopifnot(length(b)==K,length(looks)==K)
  first <- integer(M); reached_bad <- logical(M)
  for(k in seq_len(K)) {
    alive <- first==0L
    bad <- alive & !is.finite(W[,k])
    reached_bad <- reached_bad | bad
    # Nonfinite statistics cannot reject. Inf boundary disables the look.
    take <- alive & is.finite(W[,k]) & W[,k]>=b[k]
    first[take] <- k
  }
  stopN <- rep(tail(looks,1),M)
  rejected <- first>0L
  stopN[rejected] <- looks[first[rejected]]
  list(rej=rejected,first=first,stopN=stopN,any_bad=reached_bad,
       unresolved=first==0L & !is.finite(W[,K]))
}

fit_one <- function(paths,e,looks,alpha_fit=.045,gamma_fit=.05,
                    scenario_names) {
  J <- length(paths); B <- dim(paths[[1]])[1]; K <- length(looks)
  gamma_score <- gamma_fit/(J*K)
  delta <- diff(spending(c(0,looks/tail(looks,1)),alpha_fit))
  alive <- rep(list(rep(TRUE,B)),J)
  boundary <- rep(Inf,K); log <- vector("list",K)
  for (k in seq_len(K)) {
    vals <- lapply(seq_len(J),function(j) {
      x <- paths[[j]][,k,e]
      x[alive[[j]] & is.finite(x)]
    })
    allowed <- max_allowed_count(B,delta[k],gamma_score)
    if (allowed >= 0) {
      # W>=b crosses; a threshold must be STRICTLY larger than each
      # scenario's (allowed+1)-th highest survivor, accounting for ties.
      forbidden <- vapply(vals,function(v) {
        if (length(v)<=allowed) return(-Inf)
        idx <- length(v)-allowed
        sort(v,partial=idx)[idx]
      },numeric(1))
      cutoff <- max(forbidden)
      best <- vapply(vals,function(v) {
        ok <- v[v>cutoff]
        if(length(ok)) min(ok) else Inf
      },numeric(1))
      boundary[k] <- min(best)
    }
    hits <- integer(J)
    for(j in seq_len(J)) {
      w <- paths[[j]][,k,e]
      hit <- alive[[j]] & is.finite(w) & w>=boundary[k]
      hits[j] <- sum(hit); alive[[j]][hit] <- FALSE
    }
    # A disabled look has no crossings. In quick mode even the zero-count
    # beta score may exceed the tiny spending target, hence disabling.
    if(is.finite(boundary[k]))
      stopifnot(allowed>=0, all(hits<=allowed),
                all(cp_upper(hits,B,gamma_score)<=delta[k]+1e-12))
    log[[k]] <- data.frame(look=k,Nlook=looks[k],
      scenario=scenario_names,B=B,first_crossings=hits,first_rate=hits/B,
      target_increment=delta[k],allowed_count=allowed,
      beta_score=cp_upper(hits,B,gamma_score),boundary=boundary[k],
      disabled=!is.finite(boundary[k]))
  }
  list(b=boundary,audit=do.call(rbind,log))
}

# ---- 4. Independent validation + paired performance -----------------------
paired_summary <- function(g,o,N,eta,scenario,phase) {
  M <- length(g$rej)
  go <- g$rej & !o$rej; og <- !g$rej & o$rej
  loss <- as.numeric(o$rej)-as.numeric(g$rej)
  nd <- g$stopN-o$stopN
  pg <- mean(g$rej); po <- mean(o$rej)
  mcse <- function(x) sqrt(x*(1-x)/M)
  data.frame(N=N,eta=eta,epsilon=privacy_epsilon(eta),scenario=scenario,
    phase=phase,M=M,GRD_rejections=sum(g$rej),Original_rejections=sum(o$rej),
    GRD_only=sum(go),Original_only=sum(og),
    both_reject=sum(g$rej & o$rej),neither_reject=sum(!g$rej & !o$rej),
    GRD_rate=pg,Original_rate=po,GRD_rate_MCSE=mcse(pg),
    Original_rate_MCSE=mcse(po),
    GRD_only_rate=mean(go),Original_only_rate=mean(og),
    disagreement=mean(go|og),disagreement_MCSE=mcse(mean(go|og)),
    power_loss=mean(loss),power_loss_MCSE=sd(loss)/sqrt(M),
    ESS_G=mean(g$stopN),ESS_O=mean(o$stopN),
    ESS_difference=mean(nd),ESS_difference_MCSE=sd(nd)/sqrt(M),
    GRD_reached_failures=sum(g$any_bad),GRD_unresolved=sum(g$unresolved),
    Original_reached_failures=sum(o$any_bad),Original_unresolved=sum(o$unresolved))
}

evaluate_paths <- function(W,bmat,N,eta,scen,phase,gamma_null,gamma_power) {
  looks <- look_schedule(N); M <- dim(W)[1]; E <- length(eta); K <- length(looks)
  # The original-label stream is eta=0, with the SAME estimator and its
  # own calibrated eta=0 boundary. Because every eta uses the same simulated
  # trial, the comparator is paired and shared across routing strengths.
  original <- crossings(matrix(W[,,1],nrow=M,ncol=K),bmat[1,],looks)
  comparison <- validation <- first <- vector("list",E)
  for(e in seq_len(E)) {
    g <- crossings(matrix(W[,,e],nrow=M,ncol=K),bmat[e,],looks)
    if(eta[e]==0) {
      stopifnot(identical(g$rej,original$rej),identical(g$first,original$first),
                identical(g$stopN,original$stopN),identical(g$any_bad,original$any_bad))
    }
    comparison[[e]] <- paired_summary(g,original,N,eta[e],scen,phase)
    x <- sum(g$rej)
    validation[[e]] <- data.frame(N=N,eta=eta[e],epsilon=privacy_epsilon(eta[e]),
      scenario=scen,phase=phase,M=M,rejections=x,rate=x/M,
      MCSE=sqrt((x/M)*(1-x/M)/M),ESS=mean(g$stopN),
      ESS_MCSE=sd(g$stopN)/sqrt(M),reached_failures=sum(g$any_bad),
      unresolved=sum(g$unresolved),
      null_simul_upper=if(phase=="null") cp_upper(x,M,gamma_null) else NA_real_,
      power_simul_lower=if(phase=="alternative") cp_lower(x,M,gamma_power) else NA_real_)
    first[[e]] <- data.frame(N=N,eta=eta[e],scenario=scen,phase=phase,
      look=seq_len(K),Nlook=looks,first_crossings=tabulate(g$first,nbins=K),
      M=M)
  }
  list(comparison=do.call(rbind,comparison),validation=do.call(rbind,validation),
       first=do.call(rbind,first))
}

# ---- 5. Unit checks independent of the full Monte Carlo run ---------------
unit_checks <- function() {
  y <- c(-2,.4,1.2,-.5,2,1.3,0,.7,-1,1.1,-.2,.8)
  j <- c(1,2,3,1,2,3,2,1,3,3,2,1)
  n <- length(y); eta <- .3; p <- rep(1/3,3)
  theta <- (1-eta)*diag(3)+eta*outer(p,rep(1,3))
  C <- cbind(diag(2),-rep(1,2))
  # Explicit individual contributions using full inverse, not fast formula.
  onehot <- diag(3)[,j,drop=FALSE]
  X <- t(diag(1/p) %*% solve(theta) %*% sweep(onehot,2,y,"*"))
  Z <- X %*% t(C)
  m <- colMeans(Z); direct <- as.numeric(n*t(m)%*%solve(cov(Z),m))
  S <- matrix(sapply(1:3,function(a)sum(y[j==a])),1)
  Q <- matrix(sapply(1:3,function(a)sum(y[j==a]^2)),1)
  stopifnot(isTRUE(all.equal(wald_from_groups(S,Q,n),direct,tolerance=1e-10)))
  z <- crossings(rbind(c(1,5,9),c(NA,2,NA),c(9,NA,NA)),c(4,4,4),c(10,20,30))
  stopifnot(identical(z$first,c(2L,0L,1L)),identical(z$any_bad,c(FALSE,TRUE,FALSE)),
            identical(z$unresolved,c(FALSE,TRUE,FALSE)))
  # Tied first-crossing check: tie must be excluded if too many cross.
  B <- 200L; paths <- list(array(rep(c(1,2,3,4),length.out=B*3),c(B,3,1)),
                            array(rep(c(1,2,2,5),length.out=B*3),c(B,3,1)))
  fit <- fit_one(paths,1,c(10,20,30),alpha_fit=.5,gamma_fit=.05,
                 scenario_names=c("a","b"))
  stopifnot(all(fit$audit$first_crossings[!fit$audit$disabled] <=
                  fit$audit$allowed_count[!fit$audit$disabled]))
  invisible(TRUE)
}

# ---- 6. Reproducible study runner ------------------------------------------
# L'Ecuyer-CMRG streams, assigned once before any fitting. All size/routing
# grids are prespecified. Every boundary is frozen before ANY independent
# validation. The null family covers all N x eta x 9 nuisance configurations.
# Power lower bounds cover all N x eta for matched alternative separately.
# Thus the two families each have >=95% simultaneous coverage conditional on
# frozen vectors; they are NOT claimed to have joint 95% coverage.
# Small runs may disable early looks or fail the multiplicity-aware audit.
# Do not tune frozen boundaries on validation data.
make_streams <- function(Ngrid,J,seed) {
  RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
  cur <- .Random.seed; out <- vector("list",length(Ngrid))
  names(out) <- as.character(Ngrid)
  for(N in Ngrid) {
    cal <- nul <- vector("list",J)
    for(j in seq_len(J)) {cal[[j]]<-cur; cur<-parallel::nextRNGStream(cur)}
    for(j in seq_len(J)) {nul[[j]]<-cur; cur<-parallel::nextRNGStream(cur)}
    alt <- cur; cur <- parallel::nextRNGStream(cur)
    out[[as.character(N)]] <- list(cal=cal,nul=nul,alt=alt)
  }
  out
}

atomic_rds <- function(object,path) {
  tmp <- paste0(path,".tmp")
  saveRDS(object,tmp,compress=TRUE)
  # Completed checkpoints are immutable; never overwrite one.
  if(file.exists(path)) stop("Refusing to overwrite checkpoint: ",path)
  if(!file.rename(tmp,path)) stop("Could not commit checkpoint: ",path)
}

run_grd <- function(mode=c("quick","pilot","full"),study=c("both","paired","size"),
                    n_grid=NULL,eta=c(0,.15,.30,.50),seed=3055302L,
                    batch=512L,out_dir=NULL,resume=FALSE,source_file=NULL,
                    tol=1e-12) {
  mode <- match.arg(mode); study <- match.arg(study)
  unit_checks()
  reps <- switch(mode,quick=c(cal=1000L,val=500L),
                 pilot=c(cal=20000L,val=5000L),
                 full=c(cal=300000L,val=50000L))
  if (is.null(n_grid)) n_grid <- if(study=="paired") 360L else
    if(mode=="quick") c(360L,450L) else c(360L,450L,540L,720L,900L,1200L)
  stopifnot(all(is.finite(n_grid)),all(n_grid==as.integer(n_grid)),
            all(n_grid>=9),length(n_grid)>0,length(eta)>=1,
            eta[1]==0,all(diff(eta)>0),all(eta>=0 & eta<1))
  n_grid <- sort(unique(as.integer(n_grid)))
  if(study %in% c("paired","both") && !360L %in% n_grid)
    stop("paired/both require N=360 in the grid")
  if(study=="paired" && !identical(n_grid,360L))
    stop("paired study is N=360 only; use both for multiple N")
  if(is.null(out_dir)) out_dir <- paste0("GRD_",mode,"_",study)
  # Source checksum used in checkpoints where Rscript source is available.
  source_md5 <- if(!is.null(source_file) && file.exists(source_file))
    unname(tools::md5sum(source_file)) else NA_character_
  # Fingerprint key functions also when invoked interactively via source().
  fingerprints <- c("ibs_scenarios","privacy_epsilon","look_schedule","spending",
    "cp_upper","cp_lower","wald_from_groups","normal_stage","nonnormal_stage",
    "simulate_paths","max_allowed_count","crossings","fit_one","paired_summary",
    "evaluate_paths","make_streams","unit_checks","run_grd")
  signature_code <- vapply(fingerprints,function(f)
    paste(deparse(body(get(f,mode="function"))),collapse="\n"),character(1))
  scen <- ibs_scenarios(); J <- length(scen); E <- length(eta)
  scen_names <- vapply(scen,function(x)x$name,character(1))
  gamma_null <- .05/(length(n_grid)*E*J)
  gamma_power <- .05/(length(n_grid)*E)
  cfg <- list(mode=mode,study=study,n_grid=n_grid,eta=eta,seed=seed,batch=batch,
    Bcal=unname(reps["cal"]),M=unname(reps["val"]),alpha=.05,
    alpha_fit=.045,gamma_fit=.05,gamma_null=gamma_null,gamma_power=gamma_power,
    null_family=length(n_grid)*E*J,power_family=length(n_grid)*E,
    tol=tol,scenarios=scen,source_md5=source_md5,function_fingerprint=signature_code,
    R_version=R.version.string,R_platform=R.version$platform,RNG="L'Ecuyer-CMRG")
  if(dir.exists(out_dir) && length(list.files(out_dir,all.files=TRUE,no..=TRUE))) {
    if(!resume) stop("Output directory is not empty. Use --resume or a fresh directory.")
    cf <- file.path(out_dir,"config.rds")
    if(!file.exists(cf) || !identical(readRDS(cf),cfg))
      stop("Resume refused: settings, code fingerprint, or R version changed.")
  } else {
    dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
    atomic_rds(cfg,file.path(out_dir,"config.rds"))
  }
  streams <- make_streams(n_grid,J,seed)
  if(!file.exists(file.path(out_dir,"rng_streams.rds")))
    atomic_rds(streams,file.path(out_dir,"rng_streams.rds"))
  stopifnot(identical(readRDS(file.path(out_dir,"rng_streams.rds")),streams))
  if(!is.null(source_file)&&file.exists(source_file)) {
    dest <- file.path(out_dir,"executed_source.R")
    if(!file.exists(dest)) stopifnot(file.copy(source_file,dest,overwrite=FALSE))
    stopifnot(identical(unname(tools::md5sum(dest)),source_md5))
  }
  capture.output(sessionInfo(),file=file.path(out_dir,"session_info.txt"))
  capture.output(str(cfg[setdiff(names(cfg),"function_fingerprint")]),
                 file=file.path(out_dir,"run_settings.txt"))
  write.csv(data.frame(scenario=scen_names,common_mean=vapply(scen,function(s)s$m,numeric(1)),
    sd1=vapply(scen,function(s)s$sd[1],numeric(1)),sd2=vapply(scen,function(s)s$sd[2],numeric(1)),
    sd3=vapply(scen,function(s)s$sd[3],numeric(1)),error=vapply(scen,function(s)s$err,character(1))),
    file.path(out_dir,"scenario_manifest.csv"),row.names=FALSE)
  if(mode!="full") message("DIAGNOSTIC mode: not manuscript-ready; early looks may be disabled.")

  # PHASE A: calibration. ALL sizes calibrated and frozen before phase B.
  for(N in n_grid) {
    ck <- file.path(out_dir,paste0("frozen_N",N,".rds"))
    if(file.exists(ck)) {message("Loaded frozen N=",N); next}
    message("CALIBRATION N=",N," B=",cfg$Bcal)
    st <- streams[[as.character(N)]]; paths <- vector("list",J)
    for(j in seq_len(J)) {
      message("  ",scen_names[j])
      paths[[j]] <- simulate_paths(cfg$Bcal,N,eta,scen[[j]],FALSE,batch,tol,st$cal[[j]])
    }
    fits <- lapply(seq_len(E),function(e)
      fit_one(paths,e,look_schedule(N),cfg$alpha_fit,cfg$gamma_fit,scen_names))
    bmat <- do.call(rbind,lapply(fits,function(z)z$b))
    aud <- do.call(rbind,lapply(seq_len(E),function(e) {
      x<-fits[[e]]$audit; x$N<-N; x$eta<-eta[e]; x
    }))
    cfails <- do.call(rbind,lapply(seq_len(E),function(e)
      do.call(rbind,lapply(seq_len(J),function(j) {
        z<-crossings(matrix(paths[[j]][,,e],nrow=cfg$Bcal,ncol=3),bmat[e,],look_schedule(N))
        data.frame(N=N,eta=eta[e],scenario=scen_names[j],B=cfg$Bcal,
          reached_failures=sum(z$any_bad),unresolved=sum(z$unresolved))
      }))))
    atomic_rds(list(N=N,eta=eta,b=bmat,audit=aud,failures=cfails,settings=cfg),
               ck)
    rm(paths,fits); gc(verbose=FALSE)
  }

  # Prevalidation snapshot with exact double precision RDS vectors.
  frozen <- lapply(n_grid,function(N)readRDS(file.path(out_dir,paste0("frozen_N",N,".rds"))))
  names(frozen)<-as.character(n_grid)
  stopifnot(all(vapply(frozen,function(x) identical(x$settings,cfg),logical(1))))
  boundary_path <- file.path(out_dir,"frozen_boundaries.rds")
  b_only <- lapply(frozen,function(x)x$b)
  if(!file.exists(boundary_path)) atomic_rds(b_only,boundary_path)
  stopifnot(identical(readRDS(boundary_path),b_only))
  boundary_hash <- unname(tools::md5sum(boundary_path))
  write.csv(do.call(rbind,lapply(frozen,function(x)
    data.frame(N=x$N,eta=x$eta,epsilon=privacy_epsilon(x$eta),
      b1=x$b[,1],b2=x$b[,2],b3=x$b[,3]))),
    file.path(out_dir,"frozen_boundaries.csv"),row.names=FALSE)
  write.csv(do.call(rbind,lapply(frozen,function(x)x$audit)),
    file.path(out_dir,"calibration_audit.csv"),row.names=FALSE)
  write.csv(do.call(rbind,lapply(frozen,function(x)x$failures)),
    file.path(out_dir,"calibration_failures.csv"),row.names=FALSE)

  # PHASE B: independent validation, without refitting anything.
  for(N in n_grid) {
    ck <- file.path(out_dir,paste0("validation_N",N,".rds"))
    if(file.exists(ck)) {message("Loaded validation N=",N);next}
    message("VALIDATION N=",N," M=",cfg$M)
    st <- streams[[as.character(N)]]; bmat <- frozen[[as.character(N)]]$b
    results <- vector("list",J+1L)
    for(j in seq_len(J)) {
      message("  null ",scen_names[j])
      W <- simulate_paths(cfg$M,N,eta,scen[[j]],FALSE,batch,tol,st$nul[[j]])
      results[[j]]<-evaluate_paths(W,bmat,N,eta,scen_names[j],"null",gamma_null,gamma_power)
      rm(W)
    }
    message("  matched alternative")
    W <- simulate_paths(cfg$M,N,eta,scen[[1]],TRUE,batch,tol,st$alt)
    results[[J+1L]]<-evaluate_paths(W,bmat,N,eta,scen_names[1],"alternative",gamma_null,gamma_power)
    rm(W)
    atomic_rds(list(settings=cfg,boundary_hash=boundary_hash,
      comparison=do.call(rbind,lapply(results,function(z)z$comparison)),
      validation=do.call(rbind,lapply(results,function(z)z$validation)),
      first=do.call(rbind,lapply(results,function(z)z$first))),ck)
    rm(results); gc(verbose=FALSE)
  }
  res<-lapply(n_grid,function(N)readRDS(file.path(out_dir,paste0("validation_N",N,".rds"))))
  stopifnot(all(vapply(res,function(x) identical(x$settings,cfg)&&
    identical(x$boundary_hash,boundary_hash),logical(1))))
  vv<-do.call(rbind,lapply(res,function(z)z$validation))
  pp<-do.call(rbind,lapply(res,function(z)z$comparison))
  ff<-do.call(rbind,lapply(res,function(z)z$first))
  nul<-vv[vv$phase=="null",]; alt<-vv[vv$phase=="alternative",]
  nn<-length(n_grid)*E
  stopifnot(nrow(nul)==nn*J,nrow(alt)==nn,
    !anyDuplicated(nul[c("N","eta","scenario")]),!anyDuplicated(alt[c("N","eta")]),
    all(nul$M==cfg$M),all(alt$M==cfg$M),
    all(pp$GRD_only+pp$Original_only+pp$both_reject+pp$neither_reject==pp$M),
    all(abs(pp$power_loss-(pp$Original_only_rate-pp$GRD_only_rate))<1e-12))
  calfail<-do.call(rbind,lapply(frozen,function(x)x$failures))
  # Same overall criterion as the main manuscript: every scenario upper
  # limit <= alpha, with no reached failures or unresolved cases.
  grid<-do.call(rbind,lapply(n_grid,function(N)
    do.call(rbind,lapply(eta,function(e) {
      a<-alt[alt$N==N & alt$eta==e,]; z<-nul[nul$N==N & nul$eta==e,]
      f<-calfail[calfail$N==N & calfail$eta==e,]
      stopifnot(nrow(a)==1L,nrow(z)==J,nrow(f)==J)
      pass_null<-all(z$null_simul_upper<=cfg$alpha) &&
        all(z$reached_failures==0 & z$unresolved==0) &&
        all(f$reached_failures==0 & f$unresolved==0)
      pass_numerics<-a$reached_failures==0 && a$unresolved==0
      data.frame(N=N,eta=e,epsilon=a$epsilon,
        min_TypeI=min(z$rate),max_TypeI=max(z$rate),
        max_simultaneous_upper=max(z$null_simul_upper),
        null_pass=pass_null,alternative_numerics_pass=pass_numerics,
        eligible=pass_null && pass_numerics,
        power=a$rate,power_MCSE=a$MCSE,
        power_simultaneous_lower=a$power_simul_lower,ESS=a$ESS,
        output_status=if(mode=="full") "formal_simulation" else "diagnostic_only")
    }))))
  # Smallest qualifying TESTED sample size, not a guaranteed continuous
  # optimum; never extrapolate when the target is not reached.
  select_n <- function(e,target,use_lower=FALSE) {
    z<-grid[grid$eta==e & grid$eligible,]
    metric<-if(use_lower) z$power_simultaneous_lower else z$power
    z<-z[metric>=target,]
    if(!nrow(z)) return(NA_integer_)
    as.integer(min(z$N))
  }
  sizes<-do.call(rbind,lapply(c(.80,.90),function(target)
    do.call(rbind,lapply(eta,function(e) {
      a<-select_n(e,target,FALSE); b<-select_n(e,target,TRUE)
      a0<-select_n(0,target,FALSE); b0<-select_n(0,target,TRUE)
      data.frame(eta=e,epsilon=privacy_epsilon(e),power_target=target,
        min_tested_N_point=a,min_tested_N_lower=b,
        SIF_point=if(is.na(a)||is.na(a0)) NA_real_ else a/a0,
        SIF_lower=if(is.na(b)||is.na(b0)) NA_real_ else b/b0,
        point_status=if(is.na(a)) "not reached on validated grid" else "met",
        lower_status=if(is.na(b)) "not reached on validated grid" else "met",
        output_status=if(mode=="full") "formal_simulation" else "diagnostic_only")
    }))))
  write.csv(vv,file.path(out_dir,"validation_all.csv"),row.names=FALSE)
  write.csv(nul,file.path(out_dir,"null_validation.csv"),row.names=FALSE)
  write.csv(pp,file.path(out_dir,"paired_all.csv"),row.names=FALSE)
  write.csv(ff,file.path(out_dir,"first_crossings.csv"),row.names=FALSE)
  write.csv(pp[pp$N==360 & pp$phase=="alternative",],
    file.path(out_dir,"paired_N360_matched_alternative.csv"),row.names=FALSE)
  write.csv(grid,file.path(out_dir,"power_grid.csv"),row.names=FALSE)
  write.csv(sizes,file.path(out_dir,"sample_size_targets.csv"),row.names=FALSE)
  # A companion concise percentage table, with explicit decision denominators.
  p360<-pp[pp$N==360 & pp$phase=="alternative",]
  table360<-data.frame(eta=p360$eta,epsilon=p360$epsilon,M=p360$M,
    GRD_power_pct=100*p360$GRD_rate,Original_power_pct=100*p360$Original_rate,
    loss_pp=100*p360$power_loss,GRD_only_pct=100*p360$GRD_only_rate,
    Original_only_pct=100*p360$Original_only_rate,
    disagreement_pct=100*p360$disagreement,GRD_ESS=p360$ESS_G,
    Original_ESS=p360$ESS_O,ESS_difference=p360$ESS_difference)
  write.csv(table360,file.path(out_dir,"manuscript_paired_table_N360.csv"),row.names=FALSE)
  # Plot achieved power; distinguish eligible (filled) and rejected grid cells.
  grDevices::pdf(file.path(out_dir,"power_vs_N.pdf"),width=8,height=5)
  cols<-seq_along(eta)
  plot(range(n_grid),c(0,1),type="n",xlab="Maximum sample size N",
       ylab="Matched-alternative power",main=paste("GRD power:",mode))
  abline(h=c(.8,.9),lty=2,col="gray60")
  for(e in seq_along(eta)) {
    z<-grid[grid$eta==eta[e],]
    lines(z$N,z$power,col=cols[e],lwd=1.4)
    points(z$N,z$power,col=cols[e],pch=ifelse(z$eligible,19,1))
    lines(z$N,z$power_simultaneous_lower,col=cols[e],lty=3)
  }
  legend("bottomright",legend=paste("eta =",eta),col=cols,lwd=1.5,bty="n")
  mtext("Open points: failed audit; dotted: simultaneous power lower limits",
        side=1,line=3,cex=.7)
  grDevices::dev.off()
  # Save checksum manifest without a self-reference or temporary checkpoints.
  paths<-list.files(out_dir,full.names=TRUE)
  paths<-paths[!grepl("(checksums[.]csv|[.]tmp)$",paths) & !dir.exists(paths)]
  write.csv(data.frame(file=basename(paths),MD5=unname(tools::md5sum(paths))),
    file.path(out_dir,"checksums.csv"),row.names=FALSE)
  message("Completed. Output: ",normalizePath(out_dir))
  print(table360); print(sizes)
  invisible(list(grid=grid,targets=sizes,paired_N360=table360,
                 validation=vv,paired=pp,config=cfg))
}

# ---- 7. Command-line interface ---------------------------------------------
main_cli <- function() {
  raw_args<-commandArgs(trailingOnly=TRUE)
  # Explicit values only; reject misspelled options.
  keys<-c("mode","study","n-grid","out","seed","batch")
  if(any(!grepl("^--([a-z-]+=.+|resume|help)$",raw_args)))
    stop("Use --key=value (or --resume / --help)")
  if("--help" %in% raw_args) {
    cat("Rscript GRD_Conservative_Paired_Sample_Size.R\n",
        " --mode=quick|pilot|full --study=paired|size|both\n",
        " --n-grid=360,450,540,720,900,1200 --out=directory\n",
        " --seed=3055302 --batch=512 --resume\n",sep="")
    return(invisible(NULL))
  }
  pairs<-raw_args[grepl("=",raw_args,fixed=TRUE)]
  kk<-sub("=.*","",sub("^--","",pairs))
  if(any(!kk%in%keys)||anyDuplicated(kk)) stop("Unknown or duplicate switch")
  vv<-sub("^[^=]*=","",pairs); names(vv)<-kk
  getarg<-function(k,default=NULL) if(k%in%names(vv)) unname(vv[[k]]) else default
  ng<-getarg("n-grid")
  if(!is.null(ng)) ng<-as.numeric(strsplit(ng,",",fixed=TRUE)[[1]])
  filearg<-grep("^--file=",commandArgs(trailingOnly=FALSE),value=TRUE)
  src<-if(length(filearg)) sub("^--file=","",filearg[1]) else NULL
  run_grd(mode=getarg("mode","quick"),study=getarg("study","both"),
          n_grid=ng,out_dir=getarg("out"),seed=as.integer(getarg("seed","3055302")),
          batch=as.integer(getarg("batch","512")),
          resume="--resume"%in%raw_args,source_file=src)
}
if (sys.nframe()==0L && !interactive()) main_cli()
