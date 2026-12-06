Sys.setenv(OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
cohort <- args[[1]]
root <- normalizePath(args[[2]], mustWork = TRUE)
audit_root <- normalizePath(args[[3]], mustWork = TRUE)
archive_library <- file.path(audit_root, "r_robust")
if (dir.exists(archive_library)) .libPaths(c(archive_library, .libPaths()))
suppressPackageStartupMessages({library(susieR); library(jsonlite); library(parallel)})
stopifnot(as.character(packageVersion("susieR")) == "2.0.0")
stopifnot(fromJSON(file.path(audit_root, "robust_source.json"))$commit == "30aac059e81eeb3f79e04e5db44620b27fdc232d")
stopifnot(cohort %in% c("MDD", "OneK1K", "MDD_nonFIN"))
f <- switch(cohort, MDD=file.path(root,"major2_mdd_loci.json"), OneK1K=file.path(root,"onek1k_loci.json"), MDD_nonFIN="mdd_nonfin_inputs.json")
loci <- fromJSON(f, simplifyVector=FALSE)
model_dir <- paste0("models_",cohort)
dir.create(model_dir,showWarnings=FALSE)
cat("Replay", cohort, length(loci), "loci/panels\n", flush=TRUE)
fit_one <- function(z, R, n_z, n_ref, robust=FALSE, use_srss=FALSE, seed=1L, owns_model=FALSE, outfile=NULL) {
  K <- length(z)
  s_hat <- tryCatch(estimate_s_rss(z, R, n=n_z, method='null-mle'), error=function(e) NA_real_)
  R_in <- R
  if (use_srss) {
    s_use <- if (is.na(s_hat) || !is.finite(s_hat)) 0.0 else min(max(as.numeric(s_hat), 0.0), 0.999)
    R_in <- (1.0 - s_use) * R + s_use * diag(K)
    R_in <- 0.5 * (R_in + t(R_in))
    diag(R_in) <- 1.0
  }
  args <- list(z=z, R=R_in, n=n_z, L=5, coverage=0.95, min_abs_corr=0.5, max_iter=200,
               estimate_residual_variance=FALSE)
  if (robust) {
    args$R_finite <- n_ref
    args$R_mismatch <- 'eb_mix'
  }
  set.seed(seed)
  flags <- character()
  t0 <- proc.time()[['elapsed']]
  fit <- tryCatch(withCallingHandlers(do.call(susie_rss, args), warning=function(w) { flags <<- c(flags,conditionMessage(w)); invokeRestart('muffleWarning') }), error=function(e) e)
  dt <- proc.time()[['elapsed']] - t0
  base_ok <- !inherits(fit, 'error') && isTRUE(fit$converged)
  fallback <- !inherits(fit, 'error') && isTRUE(fit$R_finite_diagnostics$SER_fallback)
  selected <- if (fallback) fit$R_finite_diagnostics$ser_model else fit
  ok <- if (fallback) !is.null(selected) else base_ok
  returned <- if (ok) selected$sets$cs else list()
  pip <- if (ok && !is.null(selected$pip)) selected$pip else if (ok && !is.null(selected$alpha)) as.numeric(selected$alpha[1L,]) else numeric()
  sets <- lapply(seq_along(returned), function(k) {
    members <- sort(unique(as.integer(returned[[k]])))
    list(members=I(members - 1L), score=max(pip[members]), size=length(members), i=k)
  })
  diag <- if (!inherits(fit,'error')) fit$R_finite_diagnostics else NULL
  values <- list()
  for (name in names(diag)) {
    item <- diag[[name]]
    if (is.atomic(item) && length(item)>0 && length(item)<=12) values[[name]] <- item
  }
  if (owns_model) saveRDS(list(full=if (!inherits(fit,'error')) fit else NULL, SER=if (!is.null(diag)) diag$ser_model else NULL,
       official=if (fallback) "SER" else "full", warnings=flags, error=if (inherits(fit,'error')) conditionMessage(fit) else NULL),
       outfile, compress="gzip")
  list(pip=I(as.numeric(pip)), diagnosis=values, warnings=unique(flags), full_iter=if (!inherits(fit,'error')) fit$niter else NA,
       error=if (inherits(fit,'error')) conditionMessage(fit) else NULL, converged=ok, base_converged=base_ok, SER_fallback=fallback, s_hat=s_hat, fit_sec=dt,
       n_cs=length(sets), sets=sets)
}

worker <- function(i) {
  loc <- loci[[i]]
  z <- as.numeric(unlist(loc$z))
  K <- as.integer(loc$K)
  R_raw  <- matrix(as.numeric(unlist(loc$raw)), nrow=K, byrow=TRUE)
  R_shr  <- matrix(as.numeric(unlist(loc$shrink)), nrow=K, byrow=TRUE)
  R_proj <- matrix(as.numeric(unlist(loc$proj)), nrow=K, byrow=TRUE)
  arms <- list(
    list(name='raw', R=R_raw, robust=FALSE, srss=FALSE),
    list(name='shrink', R=R_shr, robust=FALSE, srss=FALSE),
    list(name='s_rss', R=R_raw, robust=FALSE, srss=TRUE),
    list(name='projection', R=R_proj, robust=FALSE, srss=FALSE),
    list(name='robust', R=R_raw, robust=TRUE, srss=FALSE),
    list(name='robust_projection', R=R_proj, robust=TRUE, srss=FALSE)
  )
  if (cohort=="OneK1K") {
    R_target <- matrix(as.numeric(unlist(loc$target)), nrow=K, byrow=TRUE)
    arms <- c(list(list(name="oracle", R=R_target, robust=FALSE, srss=FALSE)), arms)
  }
  lapply(arms, function(ad) {
    r <- fit_one(z, ad$R, loc$n_z, loc$n_reference, robust=ad$robust, use_srss=ad$srss, seed=20261202L + if (is.null(loc$seed_index)) i else loc$seed_index,
                 owns_model=(cohort!='OneK1K'), outfile=file.path(model_dir,paste0(loc$locus_id,'_',ad$name,'.rds')))
    c(list(locus_id=loc$locus_id, lead_idx=loc$lead_idx, K=K, arm=ad$name), r)
  })
}

results <- unlist(mclapply(seq_along(loci), worker, mc.cores=12L, mc.preschedule=FALSE),recursive=FALSE)
stopifnot(length(results)==length(loci)*if (cohort=="OneK1K") 7L else 6L)
write_json(results, paste0("replay_",cohort,".json"),auto_unbox=TRUE,digits=16,null="null",na="null")
writeLines(capture.output(sessionInfo()), paste0("replay_",cohort,"_Rsession.txt"))
cat("Completed", length(results), cohort, "fits\n")

