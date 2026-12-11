# install.packages(c("nloptr","gbm","CBPS"))
# Run: Rscript Cardio_Application.R, or open this file in RStudio and click Source.
# PROJECT_DIR=NULL uses the script folder; all relative paths start there.
# To use another folder, set PROJECT_DIR <- "C:/your/project".
# Put CardioRiskFactors_full.csv in PROJECT_DIR, or set DATA_FILE.
# Output: results/application/cardio_results.csv

if(.Platform$OS.type=="windows")invisible(try(Sys.setlocale("LC_CTYPE","English_United States.utf8"),silent=TRUE))

MODE <- "run_and_summarize"
PROJECT_DIR <- NULL
SEED <- 123L
B <- 1000L
N_CORES <- 100L
DATA_FILE <- NULL
OUTPUT_DIR <- NULL
SUMMARY_ROOTS <- NULL

STAT_CONFIG <- list(
  expected_n=277L,
  covariates=c("age","bmi","waisthip","smok","choles","trig","hdl","ldl","dia","Uric","sex","apoa"),
  dose_range=c(10,300),target_doses=c(10,20,50,100,200),
  contrast_pairs=data.frame(Dose0=c(10,50,100),Dose1=c(20,100,200)),
  methods=c("Unweighted","CBGPS","npCBGPS","AiET","GBM","DKBW","GBKBW"),
  grid_length=400L,diagnostic_grid_length=25L,
  anchor_probs=seq(.15,.90,by=.15),
  local_bandwidth_multiplier=1.0,outcome_bandwidth_multiplier=.75,
  kernel_scales=c(.25,.5,1,2),scale_binary=FALSE,
  local_maxeval=5000L,local_xtol=1e-6,local_ftol=1e-9,local_constraint_tol=1e-5,
  gbm_max_trees=20000L,gbm_shrinkage=.01,gbm_depth=3L,gbm_bag_fraction=.5,gbm_min_obs=10L,
  tree_opt_tol=1,aacc_bootstrap=25L,aacc_criterion="pearson",
  npcbps_rho_numerator=.1,cbps_iterations=1000L,
  ai_treatment_degree=1L,ai_covariate_degree=2L,ai_maxiter=200L,
  ai_moment_tolerance=1e-7,ai_rank_tolerance=1e-10,minimum_success_fraction=.90
)

script_path <- function(default_name) {
  paths <- unlist(lapply(sys.frames(), function(x) x$ofile))
  if(length(paths)) return(normalizePath(tail(paths,1),winslash="/",mustWork=TRUE))
  args <- grep("^--file=",commandArgs(FALSE),value=TRUE)
  if(length(args)) return(normalizePath(sub("^--file=","",args[1]),winslash="/",mustWork=TRUE))
  normalizePath(file.path(getwd(),default_name),winslash="/",mustWork=FALSE)
}
use_user_library <- function() {
  if(.Platform$OS.type=="windows") {
    rv <- paste(R.version$major,strsplit(R.version$minor,".",fixed=TRUE)[[1]][1],sep=".")
    lib <- file.path(Sys.getenv("USERPROFILE"),"AppData","Local","R","win-library",rv)
    if(dir.exists(lib)) .libPaths(c(lib,.libPaths()))
  }
}
check_packages <- function() {
  use_user_library()
  pkgs <- c("nloptr","gbm","CBPS")
  absent <- pkgs[!vapply(pkgs,requireNamespace,logical(1),quietly=TRUE)]
  if(length(absent)) stop("Install required packages first: install.packages(c(",
    paste(sprintf('"%s"',absent),collapse=","),"))")
  setNames(vapply(pkgs,function(p)as.character(utils::packageVersion(p)),""),pkgs)
}
set_single_thread <- function() {
  Sys.setenv(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",
             VECLIB_MAXIMUM_THREADS="1",BLIS_NUM_THREADS="1")
  if(requireNamespace("RhpcBLASctl",quietly=TRUE)) {
    RhpcBLASctl::blas_set_num_threads(1L); RhpcBLASctl::omp_set_num_threads(1L)
  }
}
hash_object <- function(x) {
  f <- tempfile(fileext=".rds");on.exit(unlink(f),add=TRUE)
  saveRDS(x,f,version=3,compress=FALSE);unname(tools::md5sum(f))
}
engine_hash <- function(names) {
  hash_object(lapply(names,function(nm)paste(deparse(get(nm,mode="function")),collapse="\n")))
}
positive_integer <- function(x,name) {
  if(length(x)!=1L||!is.finite(x)||x<1||x!=as.integer(x))stop(name," must be a positive integer.")
  as.integer(x)
}
save_new <- function(x,path) {
  if(file.exists(path))stop("Refusing to overwrite completed result: ",path)
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  tmp <- tempfile(".pending_",tmpdir=dirname(path));on.exit(unlink(tmp),add=TRUE)
  saveRDS(x,tmp,version=3,compress=FALSE)
  if(file.exists(path)||!file.rename(tmp,path))stop("Cannot commit result: ",path)
  invisible(path)
}
get_or_create_meta <- function(path,meta,script_file) {
  dir.create(dirname(path),recursive=TRUE,showWarnings=FALSE)
  if(file.exists(path)) {
    previous <- readRDS(path)
    if(!identical(previous$signature,meta$signature))
      stop("This output directory contains different settings/data/code/package versions. Use a new OUTPUT_DIR, or restore the original settings.")
    return(previous)
  }
  save_new(meta,path)
  if(file.exists(script_file))file.copy(script_file,file.path(dirname(path),basename(script_file)),overwrite=FALSE)
  writeLines(capture.output(sessionInfo()),file.path(dirname(path),"sessionInfo.txt"))
  meta
}
valid_saved <- function(path,signature) {
  if(!file.exists(path))return(FALSE)
  x <- tryCatch(readRDS(path),error=function(e)stop("Unreadable result; inspect before resuming: ",path))
  if(!identical(x$signature,signature))stop("Incompatible result: ",path)
  TRUE
}
parallel_jobs <- function(jobs,worker_name,context_name,context,n_cores,script_file) {
  if(!length(jobs)){cat("All requested results already saved.\n");return(invisible(NULL))}
  physical <- parallel::detectCores(logical=FALSE)
  if(!is.finite(physical))physical<-1L
  workers <- min(positive_integer(n_cores,"N_CORES"),physical,length(jobs))
  set_single_thread()
  cat("Pending tasks: ",length(jobs),"; parallel workers: ",workers,"\n",sep="")
  cl <- parallel::makePSOCKcluster(workers,outfile=if(.Platform$OS.type=="windows")"NUL" else "/dev/null",setup_timeout=300)
  on.exit(try(parallel::stopCluster(cl),silent=TRUE),add=TRUE)
  parallel::clusterCall(cl,function(script_file,libs,context_name,context){
    options(jce.definitions_only=TRUE)
    .libPaths(libs)
    source(script_file,local=.GlobalEnv,encoding="UTF-8")
    set_single_thread()
    assign(context_name,context,envir=.GlobalEnv)
    NULL
  },normalizePath(script_file,winslash="/",mustWork=TRUE),.libPaths(),context_name,context)
  invisible(parallel::parLapplyLB(cl,jobs,function(job,nm)get(nm,mode="function")(job),nm=worker_name,chunk.size=1L))
}

find_metadata <- function(roots,schema) {
  roots <- unique(normalizePath(roots,winslash="/",mustWork=TRUE))
  files <- unique(unlist(lapply(roots,list.files,pattern="^jce_meta\\.rds$",recursive=TRUE,full.names=TRUE)))
  if(!length(files))stop("No jce_meta.rds found in SUMMARY_ROOTS.")
  ans <- lapply(sort(files),function(f){x<-readRDS(f);x$meta_file<-f;x})
  ans <- Filter(function(x)identical(x$schema,schema),ans)
  if(!length(ans))stop("No compatible results found for ",schema)
  first <- ans[[1]]$compatibility
  if(!all(vapply(ans,function(x)identical(x$compatibility,first),logical(1))))
    stop("Different data, statistical settings, code or package versions in SUMMARY_ROOTS; do not pool these runs.")
  ans
}
write_csv <- function(x,path) utils::write.csv(x,path,row.names=FALSE,na="",fileEncoding="UTF-8")
resolve_project_path <- function(path,base) {
  if(length(path)!=1L||is.na(path)||!is.character(path)||!nzchar(path))
    stop("Each path must be one non-empty character string.")
  path<-path.expand(path)
  portable<-gsub("\\", "/",path,fixed=TRUE)
  if(startsWith(portable,"/")||grepl("^[A-Za-z]:/",portable))path else file.path(base,path)
}
bind_result_blocks <- function(blocks) {
  blocks<-Filter(function(x)!is.null(x)&&nrow(x)>0L,blocks)
  if(!length(blocks))return(data.frame())
  columns<-unique(unlist(lapply(blocks,names),use.names=FALSE))
  blocks<-lapply(blocks,function(x){
    for(nm in setdiff(columns,names(x)))x[[nm]]<-NA
    x[columns]
  })
  result<-do.call(rbind,blocks);rownames(result)<-NULL;result
}


use_user_library()
SCRIPT_FILE <- script_path("JCE_Cardio_Application.R")
SCRIPT_DIR <- dirname(SCRIPT_FILE)
if(is.null(PROJECT_DIR))PROJECT_DIR<-SCRIPT_DIR
PROJECT_DIR<-normalizePath(path.expand(PROJECT_DIR),winslash="/",mustWork=TRUE)
if(!file.exists(SCRIPT_FILE))stop("Save this script and use RStudio Source or Rscript; see the path instructions at the top.")
if(is.null(OUTPUT_DIR))OUTPUT_DIR<-file.path("results","application")
OUTPUT_DIR<-resolve_project_path(OUTPUT_DIR,PROJECT_DIR)
if(!is.null(SUMMARY_ROOTS))SUMMARY_ROOTS<-vapply(SUMMARY_ROOTS,resolve_project_path,character(1),base=PROJECT_DIR)

if(is.null(DATA_FILE))DATA_FILE<-"CardioRiskFactors_full.csv"
DATA_FILE<-resolve_project_path(DATA_FILE,PROJECT_DIR)
scale_covariates <- function(X, scale_binary = FALSE) {
  X <- as.matrix(X)
  out <- scale(X)
  s <- attr(out, "scaled:scale")
  out[, !is.finite(s) | s == 0] <- 0
  if (!scale_binary) {
    binary <- colSums(X == 0 | X == 1) == nrow(X)
    out[, binary] <- X[, binary, drop = FALSE]
  }
  out
}

active_covariates <- function(X) {
  X <- as.matrix(X)
  keep <- apply(X, 2, function(z) length(unique(z)) > 1L)
  if (!any(keep)) stop("No variable covariates in this resample.")
  X[, keep, drop = FALSE]
}

independent_covariates <- function(X) {
  X <- active_covariates(X)
  Z <- scale_covariates(X, TRUE)
  qrX <- qr(cbind(1, Z), tol = 1e-9)
  selected <- qrX$pivot[seq_len(qrX$rank)]
  selected <- selected[selected != 1L] - 1L
  X[, selected, drop = FALSE]
}

bandwidth <- function(A, multiplier) {
  h <- multiplier * stats::bw.nrd0(A)
  if (length(h) != 1L || !is.finite(h) || h <= 0) stop("Invalid bandwidth.")
  h
}

prepare_local <- function(X, A, cfg) {
  Xs <- scale_covariates(X, cfg$scale_binary)
  distance <- stats::dist(Xs)
  sigma <- median(distance[distance > 0])
  if (!is.finite(sigma) || sigma <= 0) stop("Degenerate covariate kernel.")
  D2 <- as.matrix(distance)^2
  K <- matrix(0, length(A), length(A))
  for (s in cfg$kernel_scales) K <- K + exp(-D2 / (2 * (s * sigma)^2))
  K <- K / length(cfg$kernel_scales)
  anchors <- as.numeric(quantile(A, cfg$anchor_probs, names = FALSE, type = 8))
  h <- bandwidth(A, cfg$local_bandwidth_multiplier)
  H <- exp(-0.5 * (outer(A, anchors, "-") / h)^2)
  q <- colSums(H)
  list(n = length(A), K = K, Ku = rowMeans(K), constant = mean(K),
    H = H, L = sweep(H, 2, q, "/"), q = q,
    anchors = anchors, h = h)
}

local_value_gradient <- function(w, sys) {
  P <- sys$L * w; KP <- sys$K %*% P
  list(value = colSums(P * (KP - 2 * sys$Ku)) + sys$constant,
       gradient = t(2 * sys$L * (KP - sys$Ku)))
}

local_mmd <- function(w, sys, H = sys$H) {
  P <- H * w; mass <- colSums(P)
  if (any(mass <= 0) || any(!is.finite(mass))) return(rep(Inf, ncol(P)))
  P <- sweep(P, 2, mass, "/")
  pmax(colSums(P * (sys$K %*% P - 2 * sys$Ku)) + sys$constant, 0)
}

solve_local <- function(sys, cfg) {
  n <- sys$n; J <- ncol(sys$H); last_w <- last <- NULL
  at <- function(w) {
    if (!identical(w, last_w)) { last <<- local_value_gradient(w, sys); last_w <<- w }
    last
  }
  eq_full <- rbind(rep(1 / n, n), t(sys$L))
  eq_qr <- qr(t(eq_full), tol = 1e-10)
  eq_keep <- sort(eq_qr$pivot[seq_len(eq_qr$rank)])
  eq_jac <- cbind(eq_full[eq_keep, , drop = FALSE], 0)
  inequality <- function(x) {
    w <- x[seq_len(n)]; v <- at(w)$value - x[n + 1L]
    v
  }
  jacobian <- function(x) {
    w <- x[seq_len(n)]; g <- cbind(at(w)$gradient, -1)
    g
  }
  equality_full <- function(x) as.numeric(eq_full %*% x[seq_len(n)]) - 1
  equality <- function(x) equality_full(x)[eq_keep]
  fit <- nloptr::nloptr(x0 = c(rep(1, n), max(at(rep(1, n))$value) + 1e-7),
    eval_f = function(x) x[n + 1L], eval_grad_f = function(x) c(rep(0, n), 1),
    eval_g_ineq = inequality, eval_jac_g_ineq = jacobian,
    eval_g_eq = equality, eval_jac_g_eq = function(x) eq_jac,
    lb = c(rep(0, n), 0), ub = rep(Inf, n + 1L),
    opts = list(algorithm = "NLOPT_LD_SLSQP", maxeval = cfg$local_maxeval,
      xtol_rel = cfg$local_xtol, ftol_rel = cfg$local_ftol, print_level = 0,
      tol_constraints_eq = rep(cfg$local_constraint_tol, length(eq_keep)),
      tol_constraints_ineq = rep(cfg$local_constraint_tol, J)))
  error <- max(abs(equality_full(fit$solution)), pmax(inequality(fit$solution), 0))
  if ((fit$status < 0L && fit$status != -4L) || error > 20 * cfg$local_constraint_tol)
    stop("Local optimizer failed: status=", fit$status, ", constraint error=", signif(error, 3))
  if (fit$status %in% c(-4L, 5L, 6L)) warning("Local optimizer ended with status ", fit$status,
    "; constraints passed, optimality is not certified.")
  list(weights = fit$solution[seq_len(n)], status = fit$status, constraint_error = error)
}

marginal_log_density <- function(A) {
  d <- stats::density(A, n = max(512L, min(2048L, 2L * length(A))))
  z <- approx(d$x, d$y, xout = A, rule = 2)$y
  if (any(!is.finite(z) | z <= 0)) stop("Invalid marginal KDE.")
  log(z)
}

make_gbm_candidates <- function(X, A, cfg) {
  fit <- gbm::gbm(A ~ ., data = data.frame(A, X), distribution = "gaussian",
    n.trees = cfg$gbm_max_trees, interaction.depth = cfg$gbm_depth,
    shrinkage = cfg$gbm_shrinkage, bag.fraction = cfg$gbm_bag_fraction,
    n.minobsinnode = cfg$gbm_min_obs, train.fraction = 1, keep.data = FALSE,
    n.cores = 1L, verbose = FALSE)
  normal_num <- dnorm(A, mean(A), sd(A), log = TRUE)
  kde_num <- marginal_log_density(A)
  cache <- new.env(parent = emptyenv())
  function(m) {
    m <- as.integer(round(m)); key <- as.character(m)
    if (!exists(key, cache, inherits = FALSE)) {
      pred <- as.numeric(predict(fit, newdata = as.data.frame(X), n.trees = m))
      sigma <- sd(A - pred)
      if (!is.finite(sigma) || sigma <= 0) stop("Degenerate GBM residual SD.")
      log_den <- dnorm(A, pred, sigma, log = TRUE)
      assign(key, list(normal = exp(normal_num - log_den), kde = exp(kde_num - log_den)), cache)
    }
    get(key, cache, inherits = FALSE)
  }
}

aacc <- function(A, X, w, cfg, rng_state) {
  assign(".Random.seed", rng_state, envir = .GlobalEnv)
  correlations <- vapply(seq_len(cfg$aacc_bootstrap), function(b) {
    i <- sample.int(length(A), replace = TRUE, prob = w)
    as.numeric(suppressWarnings(cor(A[i], X[i, , drop = FALSE], method = cfg$aacc_criterion)))
  }, numeric(ncol(X)))
  correlations <- matrix(correlations, nrow = ncol(X), ncol = cfg$aacc_bootstrap)
  r <- rowMeans(correlations, na.rm = TRUE)
  if (any(!is.finite(r))) return(Inf)
  mean(abs(atanh(pmax(-1 + 1e-12, pmin(1 - 1e-12, r)))))
}

select_gbm <- function(candidates, score, weight_type, cfg) {
  scores <- new.env(parent = emptyenv())
  objective <- function(m) {
    k <- as.integer(round(m)); key <- as.character(k)
    if (!exists(key, scores, inherits = FALSE)) {
      w <- candidates(k)[[weight_type]]
      value <- if (all(is.finite(w)) && all(w >= 0) && is.finite(sum(w)) && sum(w) > 0) score(w) else Inf
      assign(key, value, scores)
    }
    get(key, scores, inherits = FALSE)
  }
  opt <- stats::optimize(objective, interval = c(1, cfg$gbm_max_trees), tol = cfg$tree_opt_tol)
  boundary_check <- c(1L, as.integer(round(opt$minimum)), cfg$gbm_max_trees)
  m <- boundary_check[which.min(vapply(boundary_check, objective, numeric(1)))]
  if (!is.finite(objective(m))) stop("No finite GBM selection score.")
  list(weights = candidates(m)[[weight_type]], tree = m, selection_score = objective(m),
    evaluated_trees = as.integer(ls(scores)))
}

cbps_weights <- function(X, A, cfg, nonparametric) {
  original_columns <- colnames(X)
  X <- independent_covariates(X)
  dat <- data.frame(A, X)
  fit <- if (nonparametric) CBPS::npCBPS(A ~ ., data = dat,
    corprior = cfg$npcbps_rho_numerator / length(A)) else
    CBPS::CBPS(A ~ ., data = dat, ATT = 0, method = "exact",
      iterations = cfg$cbps_iterations, standardize = FALSE)
  if (!is.null(fit$converged) &&
      ((is.logical(fit$converged) && !isTRUE(fit$converged)) ||
       (is.numeric(fit$converged) && fit$converged != 0)))
    stop("CBPS optimizer did not converge: code ", fit$converged)
  if (nonparametric && !is.null(fit$sumw0) && abs(fit$sumw0 - 1) > 1e-5)
    warning("npCBPS pre-normalization mass differs from 1: ", signif(fit$sumw0, 7))
  list(weights = as.numeric(fit$weights), status = fit$converged,
       corprior = if (nonparametric) cfg$npcbps_rho_numerator / length(A) else NULL,
       sumw0 = fit$sumw0, dropped_alias_columns = setdiff(original_columns, colnames(X)))
}

ai2021_et_weights <- function(X, A, cfg = list()) {
  setting <- function(name, default) {
    value <- cfg[[name]]
    if (is.null(value)) default else value
  }
  degree_a <- as.integer(setting("ai_treatment_degree", 1L))
  degree_x <- as.integer(setting("ai_covariate_degree", 2L))
  maxiter <- as.integer(setting("ai_maxiter", 200L))
  tolerance <- as.numeric(setting("ai_moment_tolerance", 1e-7))
  rank_tolerance <- as.numeric(setting("ai_rank_tolerance", 1e-10))
  if (!degree_a %in% 1:2 || !degree_x %in% 1:2)
    stop("Ai2021_ET polynomial degrees must be 1 or 2.")
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  A <- as.numeric(A)
  n <- length(A)
  if (nrow(X) != n || n < 5L || any(!is.finite(A)) ||
      any(!is.finite(X)) || !is.finite(sd(A)) || sd(A) <= 0)
    stop("Ai2021_ET requires finite numeric inputs and variable treatment.")

  a <- (A - mean(A)) / sd(A)
  U <- matrix(a, ncol = 1L, dimnames = list(NULL, "A"))
  if (degree_a == 2L) U <- cbind(U, A_squared = a^2)
  U <- sweep(U, 2L, colMeans(U), "-")
  sx <- if (ncol(X)) apply(X, 2L, sd) else numeric()
  keep_x <- is.finite(sx) & sx > sqrt(.Machine$double.eps)
  dropped_constant_x <- which(!keep_x)
  V <- X[, keep_x, drop = FALSE]
  if (ncol(V)) {
    V <- sweep(sweep(V, 2L, colMeans(V), "-"), 2L, sx[keep_x], "/")
    original <- X[, keep_x, drop = FALSE]
    has_three_levels <- vapply(seq_len(ncol(original)), function(j)
      length(unique(original[, j])) > 2L, logical(1L))
    if (degree_x == 2L && any(has_three_levels))
      V <- cbind(V, V[, has_three_levels, drop = FALSE]^2)
    V <- sweep(V, 2L, colMeans(V), "-")
  }
  interaction <- do.call(cbind, lapply(seq_len(ncol(U)), function(k) V * U[, k]))
  G <- cbind(U, V, interaction)
  column_scale <- sqrt(colMeans(G^2))
  active <- is.finite(column_scale) & column_scale > sqrt(.Machine$double.eps)
  G <- G[, active, drop = FALSE]
  column_scale <- column_scale[active]
  G_scaled <- sweep(G, 2L, column_scale, "/")
  qg <- qr(G_scaled, tol = rank_tolerance, LAPACK = FALSE)
  rank <- qg$rank
  if (!rank) stop("Ai2021_ET has no identifiable nonconstant moments.")
  F <- qr.Q(qg)[, seq_len(rank), drop = FALSE] * sqrt(n)
  target_count <- ncol(G_scaled) + 1L

  evaluate <- function(theta, hessian = FALSE) {
    eta <- as.numeric(F %*% theta)
    eta_max <- max(eta)
    exp_shift <- exp(eta - eta_max)
    sum_exp <- sum(exp_shift)
    probability <- exp_shift / sum_exp
    log_mean_exp <- eta_max + log(sum_exp) - log(n)
    gradient <- as.numeric(crossprod(F, probability))
    ans <- list(value = log_mean_exp, gradient = gradient,
                probability = probability, eta = eta)
    if (hessian) {
      ans$hessian <- crossprod(F, F * probability) - tcrossprod(gradient)
      ans$hessian <- (ans$hessian + t(ans$hessian)) / 2
    }
    ans
  }

  theta <- numeric(rank)
  fit <- evaluate(theta, hessian = TRUE)
  converged <- FALSE
  for (iteration in seq_len(maxiter)) {
    if (max(abs(fit$gradient)) <= tolerance / 10) {
      converged <- TRUE
      break
    }
    direction <- NULL
    for (ridge in c(0, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2)) {
      chol_h <- tryCatch(chol(fit$hessian + diag(ridge, rank)),
                         error = function(e) NULL)
      if (!is.null(chol_h)) {
        direction <- backsolve(chol_h, forwardsolve(t(chol_h), fit$gradient))
        if (all(is.finite(direction)) && sum(direction * fit$gradient) > 0)
          break
      }
      direction <- NULL
    }
    if (is.null(direction)) break
    decrement <- sum(direction * fit$gradient)
    step <- 1
    accepted <- FALSE
    for (line_search in seq_len(60L)) {
      proposed <- theta - step * direction
      candidate <- evaluate(proposed)
      if (is.finite(candidate$value) &&
          candidate$value <= fit$value - 1e-4 * step * decrement) {
        theta <- proposed
        fit <- evaluate(theta, hessian = TRUE)
        accepted <- TRUE
        break
      }
      step <- step / 2
    }
    if (!accepted) break
  }

  eta_0 <- -fit$value
  w <- exp(eta_0 + fit$eta)
  normalized_moment_error <- max(abs(mean(w) - 1),
    abs(as.numeric(crossprod(w, G_scaled)) / n))
  raw_moment_error <- max(abs(mean(w) - 1),
    abs(as.numeric(crossprod(w, G)) / n))
  if (any(!is.finite(w)) || any(w < 0) || !is.finite(normalized_moment_error) ||
      normalized_moment_error > tolerance)
    stop("Ai2021_ET failed exact moment feasibility: standardized residual=",
         signif(normalized_moment_error, 5L), "; iteration=", iteration,
         "; rank=", rank, "/", ncol(G_scaled),
         ". No fallback or weight modification was applied.")
  list(weights = w, status = if (converged) 1L else 2L,
       iterations = iteration, moment_error = normalized_moment_error,
       raw_moment_error = raw_moment_error, moment_rank = rank,
       moment_count = target_count, treatment_degree = degree_a,
       covariate_degree = degree_x, dropped_constant_covariates = dropped_constant_x,
       entropy_objective = sum(ifelse(w > 0, w * log(w), 0)) / n,
       intercept_multiplier = eta_0, dual_coefficients = theta)
}

prepare_outcome <- function(Y, A, grid, cfg) {
  h <- bandwidth(A, cfg$outcome_bandwidth_multiplier)
  U <- outer(A, grid, "-"); K <- exp(-0.5 * (U / h)^2); KU <- K * U
  list(G = length(grid), h = h, moments = cbind(K, KU, KU * U, K * Y, KU * Y))
}

estimate_curve <- function(w, cache) {
  m <- matrix(as.numeric(crossprod(w, cache$moments)), cache$G, 5L)
  r <- m[, 2:5, drop = FALSE] / m[, 1]
  den <- r[, 2] - r[, 1]^2
  ans <- (r[, 2] * r[, 3] - r[, 1] * r[, 4]) / den
  ans[den <= .Machine$double.eps * pmax(abs(r[, 2]), .Machine$double.xmin)] <- NA_real_
  ans
}

read_cardio <- function(path, cfg) {
  if(!file.exists(path))stop("Cannot find CSV: ",path)
  d<-read.csv(path,check.names=FALSE,fileEncoding="UTF-8-BOM")
  needed<-c("sys","alco",cfg$covariates)
  if(!length(cfg$covariates)||anyDuplicated(needed))stop("Invalid covariate set.")
  if(!all(needed %in% names(d)))stop("Missing columns: ",paste(setdiff(needed,names(d)),collapse=", "))
  if(!all(vapply(d[needed],is.numeric,logical(1))))stop("All model variables must be numeric; encode categories explicitly.")
  ok<-apply(as.matrix(d[needed]),1,function(x)all(is.finite(x)))
  rows<-which(ok);z<-d[ok,,drop=FALSE]
  if(nrow(z)<30||any(z$alco<0)||length(unique(z$alco))<10)stop("Check complete-case size/treatment.")
  if(!is.null(cfg$expected_n)&&nrow(z)!=cfg$expected_n)stop("Unexpected sample size.")
  if(length(cfg$dose_range)!=2||diff(cfg$dose_range)<=0||any(cfg$target_doses<cfg$dose_range[1]|cfg$target_doses>cfg$dose_range[2]))stop("Invalid dose range/targets.")
  if(any(cfg$dose_range<min(z$alco)|cfg$dose_range>max(z$alco)))stop("Dose range outside observed support.")
  if(!all(unlist(cfg$contrast_pairs) %in% cfg$target_doses))stop("Contrast endpoints must be in target_doses.")
  cat("CSV rows: ",nrow(d),"; complete cases: ",nrow(z),"; excluded: ",sum(!ok),"\n",sep="")
  list(Y=z$sys,A=z$alco,X=as.matrix(z[cfg$covariates]),source_rows=rows,
    n_raw=nrow(d),n_excluded=sum(!ok),covariates=cfg$covariates)
}

diagnose_weights <- function(w,sys,A,diag_grid) {
  H <- exp(-.5*(outer(A,diag_grid,"-")/sys$h)^2)
  Q <- H*w; mass <- colSums(Q)
  if (any(!is.finite(mass)|mass<=0)) stop("Invalid local diagnostic mass.")
  mmd <- local_mmd(w,sys,H)
  anchor_mmd <- local_mmd(w,sys)
  metrics <- c(AnchorMaxLocalMMD2=max(anchor_mmd),
    RangeMaxLocalMMD2=max(mmd),RangeMeanLocalMMD2=mean(mmd),
    MaxWeight=max(w),MaxWeightShare=max(w)/sum(w))
  list(metrics=metrics,local=data.frame(Dose=diag_grid,LocalMMD2=mmd),
    anchor=data.frame(Dose=sys$anchors,LocalMMD2=anchor_mmd))
}

fit_sample <- function(Y,A,X,cfg,grid,diag_grid) {
  t0 <- proc.time()[[3]];X <- active_covariates(X)
  sys <- prepare_local(X,A,cfg);outcome <- prepare_outcome(Y,A,grid,cfg)
  methods <- cfg$methods;M <- length(methods)
  curves <- matrix(NA_real_,M,length(grid),dimnames=list(methods,NULL))
  weights <- details <- diagnostics <- setNames(vector("list",M),methods)
  errors <- warnings <- setNames(rep("",M),methods)
  seconds <- setNames(rep(NA_real_,M),methods)
  shared_notes <- "";tg <- proc.time()[[3]]
  candidates <- tryCatch(withCallingHandlers(make_gbm_candidates(X,A,cfg),warning=function(w){
    shared_notes <<- paste(shared_notes,conditionMessage(w),sep=" | ");invokeRestart("muffleWarning")
  }),error=identity)
  shared_seconds <- proc.time()[[3]]-tg
  aacc_state <- get(".Random.seed",envir=.GlobalEnv)
  for(nm in methods) {
    tm <- proc.time()[[3]]
    tryCatch(withCallingHandlers({
      if(nm %in% c("GBM","GBKBW")) {
        warnings[nm] <- shared_notes
        if(inherits(candidates,"error"))stop(conditionMessage(candidates))
      }
      fit <- switch(nm,
        Unweighted=list(weights=rep(1,length(A))),
        CBGPS=cbps_weights(X,A,cfg,FALSE),npCBGPS=cbps_weights(X,A,cfg,TRUE),
        AiET=ai2021_et_weights(X,A,cfg),
        GBM=select_gbm(candidates,function(w)aacc(A,X,w,cfg,aacc_state),"normal",cfg),
        DKBW=solve_local(sys,cfg),
        GBKBW=select_gbm(candidates,function(w)max(local_mmd(w,sys)),"kde",cfg))
      w <- fit$weights
      if(length(w)!=length(A)||any(!is.finite(w))||any(w<0)||!is.finite(sum(w))||sum(w)<=0)
        stop("Invalid raw weights.")
      pred <- estimate_curve(w,outcome)
      if(any(!is.finite(pred)))stop("Non-finite dose-response curve.")
      dg <- diagnose_weights(w,sys,A,diag_grid)
      curves[nm,] <- pred;weights[[nm]] <- w;details[[nm]] <- fit[setdiff(names(fit),"weights")]
      diagnostics[[nm]] <- dg
    },warning=function(w){
      warnings[nm] <<- paste(warnings[nm],conditionMessage(w),sep=" | ");invokeRestart("muffleWarning")
    }),error=function(e){errors[nm] <<- conditionMessage(e)})
    seconds[nm] <- proc.time()[[3]]-tm
  }
  list(curves=curves,weights=weights,details=details,diagnostics=diagnostics,errors=errors,
    warnings=warnings,seconds=seconds,shared_gbm_seconds=shared_seconds,
    outcome_bandwidth=outcome$h,local_bandwidth=sys$h,active_columns=colnames(X),
    elapsed=proc.time()[[3]]-t0)
}

worker_job <- function(job) {
  ctx <- get(".cardio_context",envir=.GlobalEnv)
  RNGkind("L'Ecuyer-CMRG","Inversion","Rejection")
  assign(".Random.seed",job$state,envir=.GlobalEnv)
  index <- NULL
  tryCatch({
    index <- if(job$id==0L)seq_along(ctx$input$Y) else sample.int(length(ctx$input$Y),replace=TRUE)
    z <- fit_sample(ctx$input$Y[index],ctx$input$A[index],ctx$input$X[index,,drop=FALSE],
      ctx$cfg,ctx$grid,ctx$diag_grid)
    z$index <- index;z$replicate <- job$id;z$rng_state <- job$state;z
  },error=function(e)list(replicate=job$id,rng_state=job$state,index=index,fatal_error=conditionMessage(e)))
}
CARDIO_ENGINE <- c("scale_covariates","active_covariates","independent_covariates","bandwidth","prepare_local","local_value_gradient","local_mmd","solve_local","marginal_log_density","make_gbm_candidates","aacc","select_gbm","cbps_weights","ai2021_et_weights","prepare_outcome","estimate_curve","read_cardio","diagnose_weights","fit_sample","worker_job")
cardio_file_job <- function(job) {
  ctx<-get(".cardio_context",envir=.GlobalEnv)
  if(file.exists(job$path))return(invisible(NULL))
  z<-worker_job(job);z$signature<-ctx$signature
  save_new(z,job$path)
  invisible(NULL)
}
run_cardio <- function(data_file,seed,B,n_cores,output_dir,cfg,script_file) {
  versions<-check_packages();set_single_thread()
  seed<-positive_integer(seed,"SEED");B<-positive_integer(B,"B")
  input<-read_cardio(data_file,cfg)
  grid<-sort(unique(c(seq(cfg$dose_range[1],cfg$dose_range[2],length.out=cfg$grid_length),cfg$target_doses)))
  diag_grid<-sort(unique(c(seq(cfg$dose_range[1],cfg$dose_range[2],length.out=cfg$diagnostic_grid_length),cfg$target_doses)))
  compatibility<-list(config=cfg,input_md5=unname(tools::md5sum(data_file)),grid=grid,diag_grid=diag_grid,
    engine=engine_hash(CARDIO_ENGINE),R=as.character(getRversion()),platform=R.version$platform,packages=versions,
    rng=c("L'Ecuyer-CMRG","Inversion","Rejection"),point_seed=123L)
  signature<-hash_object(list(compatibility=compatibility,seed=seed,B=B))
  run_dir<-file.path(output_dir,sprintf("seed%d_B%d",seed,B))
  meta<-list(schema="JCE_CARDIO_V1",signature=signature,compatibility=compatibility,seed=seed,B=B,
    cfg=cfg,input=input,grid=grid,diag_grid=diag_grid)
  meta<-get_or_create_meta(file.path(run_dir,"jce_meta.rds"),meta,script_file)
  RNGkind("L'Ecuyer-CMRG","Inversion","Rejection");set.seed(seed)
  streams<-vector("list",B);state<-get(".Random.seed",envir=.GlobalEnv)
  for(i in seq_len(B)){state<-parallel::nextRNGStream(state);streams[[i]]<-state}
  set.seed(123);point_state<-get(".Random.seed",envir=.GlobalEnv)
  jobs<-list();point_path<-file.path(run_dir,"point.rds")
  if(!valid_saved(point_path,signature))jobs[[1]]<-list(id=0L,state=point_state,path=point_path)
  for(i in seq_len(B)) {
    p<-file.path(run_dir,sprintf("bootstrap_%06d.rds",i))
    if(!valid_saved(p,signature))jobs[[length(jobs)+1L]]<-list(id=i,state=streams[[i]],path=p)
  }
  parallel_jobs(jobs,"cardio_file_job",".cardio_context",
    list(input=input,cfg=cfg,grid=grid,diag_grid=diag_grid,signature=signature),n_cores,script_file)
  cat("Application results: ",normalizePath(run_dir,winslash="/"),"\n",sep="")
  invisible(run_dir)
}
scientific_result <- function(z) {
  z[c("signature","elapsed","seconds","shared_gbm_seconds","replicate")]<-NULL
  z
}
summarize_cardio <- function(roots,output_dir) {
  metas<-find_metadata(roots,"JCE_CARDIO_V1")
  cfg<-metas[[1]]$cfg;grid<-metas[[1]]$grid;G<-length(grid);methods<-cfg$methods
  seen<-new.env(parent=emptyenv())
  # Separate environments: planned RNG streams and observed results have different roles.
  planned<-new.env(parent=emptyenv())
  point<-NULL;point_hash<-NULL;available<-0L;duplicates<-messages<-list()
  boot<-setNames(lapply(methods,function(nm)list()),methods)
  for(meta in metas) {
    p<-file.path(dirname(meta$meta_file),"point.rds")
    if(file.exists(p)) {
      z<-readRDS(p);if(!identical(z$signature,meta$signature))stop("Point signature mismatch: ",p)
      for(nm in names(z$diagnostics)) {
        dg<-z$diagnostics[[nm]]
        if(is.null(dg))next
        keep<-c("AnchorMaxLocalMMD2","RangeMaxLocalMMD2","RangeMeanLocalMMD2","MaxWeight","MaxWeightShare")
        dg$metrics<-dg$metrics[intersect(keep,names(dg$metrics))]
        dg$local<-dg$local[c("Dose","LocalMMD2")]
        z$diagnostics[[nm]]<-dg
      }
      h<-hash_object(scientific_result(z))
      if(is.null(point)){point<-z;point_hash<-h} else if(!identical(h,point_hash))
        stop("Original-sample fits differ across batches; do not pool them.")
    }
    RNGkind("L'Ecuyer-CMRG","Inversion","Rejection");set.seed(meta$seed)
    state<-get(".Random.seed",envir=.GlobalEnv)
    for(i in seq_len(meta$B)) {
      state<-parallel::nextRNGStream(state);key<-hash_object(state);assign(key,TRUE,planned)
      path<-file.path(dirname(meta$meta_file),sprintf("bootstrap_%06d.rds",i))
      if(!file.exists(path))next
      z<-readRDS(path)
      if(!identical(z$signature,meta$signature)||!identical(z$rng_state,state))stop("Bootstrap signature/state mismatch: ",path)
      digest<-hash_object(scientific_result(z))
      if(exists(key,seen,inherits=FALSE)) {
        if(!identical(get(key,seen),digest))stop("Conflicting results for the same bootstrap RNG stream: ",path)
        duplicates[[length(duplicates)+1L]]<-data.frame(Seed=meta$seed,Replicate=i,File=path)
        next
      }
      assign(key,digest,seen);available<-available+1L
      for(nm in methods) {
        error<-if(!is.null(z$fatal_error))z$fatal_error else z$errors[[nm]]
        if(is.null(error))error<-""
        valid<-!nzchar(error)&&!is.null(z$curves)&&nm %in% rownames(z$curves)&&all(is.finite(z$curves[nm,]))
        if(valid)boot[[nm]][[length(boot[[nm]])+1L]]<-as.numeric(z$curves[nm,])
        note<-if(!is.null(z$warnings))z$warnings[[nm]] else ""
        if(nzchar(error)||(!is.null(note)&&nzchar(note)))messages[[length(messages)+1L]]<-
          data.frame(Seed=meta$seed,Replicate=i,Method=nm,Error=error,Warning=if(is.null(note))"" else note)
      }
    }
  }
  if(is.null(point)||!is.null(point$fatal_error))stop("No usable original-sample fit. Inspect point.rds.")
  expected<-length(ls(planned));rows<-targets<-contrasts<-status<-balance<-weights<-local<-list()
  for(nm in methods) {
    b<-if(length(boot[[nm]]))do.call(rbind,boot[[nm]]) else matrix(numeric(),0,G)
    valid<-nrow(b);ci_ok<-valid>=ceiling(cfg$minimum_success_fraction*expected)
    lo<-hi<-rep(NA_real_,G)
    if(ci_ok){lo<-apply(b,2,quantile,probs=.025,names=FALSE);hi<-apply(b,2,quantile,probs=.975,names=FALSE)}
    estimate<-point$curves[nm,]
    curve<-data.frame(Method=nm,Dose=grid,Estimate=as.numeric(estimate),Lower95=lo,Upper95=hi,ValidBootstrap=valid,CIAvailable=ci_ok)
    rows[[nm]]<-curve;targets[[nm]]<-curve[match(cfg$target_doses,grid),]
    for(j in seq_len(nrow(cfg$contrast_pairs))) {
      a<-cfg$contrast_pairs$Dose0[j];d<-cfg$contrast_pairs$Dose1[j];ia<-match(a,grid);id<-match(d,grid)
      bd<-if(valid)b[,id]-b[,ia] else numeric()
      ci<-if(ci_ok)quantile(bd,c(.025,.975),names=FALSE) else c(NA_real_,NA_real_)
      contrasts[[length(contrasts)+1L]]<-data.frame(Method=nm,Dose0=a,Dose1=d,Estimate=estimate[id]-estimate[ia],
        Lower95=ci[1],Upper95=ci[2],ValidBootstrap=valid,CIAvailable=ci_ok)
    }
    status[[nm]]<-data.frame(Method=nm,Expected=expected,Available=available,Valid=valid,
      Failed=available-valid,Missing=expected-available,SuccessFraction=valid/expected,CIAvailable=ci_ok,
      OriginalFitError=point$errors[[nm]],OriginalFitWarning=point$warnings[[nm]])
    dg<-point$diagnostics[[nm]]
    if(!is.null(dg)) {
      balance[[nm]]<-cbind(data.frame(Method=nm),as.data.frame(as.list(dg$metrics)))
      local[[nm]]<-cbind(data.frame(Method=nm),dg$local)
    }
    if(!is.null(point$weights[[nm]]))weights[[nm]]<-data.frame(Method=nm,SourceRow=metas[[1]]$input$source_rows,Weight=point$weights[[nm]])
  }
  out<-output_dir
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  method_table<-do.call(rbind,status)
  if(length(balance))method_table<-merge(method_table,do.call(rbind,balance),by="Method",all.x=TRUE,sort=FALSE)
  method_table<-method_table[match(methods,method_table$Method),]
  method_table$OmittedDuplicateCopies<-length(duplicates)
  method_table$BootstrapErrorMessages<-method_table$BootstrapWarningMessages<-""
  if(length(messages)) {
    mm<-do.call(rbind,messages)
    for(i in seq_len(nrow(method_table))) {
      ix<-mm$Method==method_table$Method[i]
      method_table$BootstrapErrorMessages[i]<-paste(unique(mm$Error[ix&nzchar(mm$Error)]),collapse=" | ")
      method_table$BootstrapWarningMessages[i]<-paste(unique(mm$Warning[ix&nzchar(mm$Warning)]),collapse=" | ")
    }
  }
  method_table<-cbind(ResultType="method_summary",method_table)
  curve_table<-do.call(rbind,rows)
  curve_table$IsTargetDose<-curve_table$Dose %in% cfg$target_doses
  curve_table<-cbind(ResultType="dose_response",curve_table)
  contrast_table<-cbind(ResultType="dose_contrast",do.call(rbind,contrasts))
  local_table<-if(length(local))cbind(ResultType="local_balance",do.call(rbind,local)) else NULL
  result<-bind_result_blocks(list(method_table,curve_table,contrast_table,local_table))
  result_file<-file.path(out,"cardio_results.csv")
  write_csv(result,result_file)
  saveRDS(list(point=point,config=cfg,grid=grid,expected=expected,available=available,
    method_summary=method_table,dose_response=curve_table,target_doses=do.call(rbind,targets),
    dose_contrasts=contrast_table,local_balance=local_table,weights=weights,
    messages=messages,duplicates=duplicates),file.path(out,"cardio_summary.rds"),version=3)
  draw_cardio_figures(metas[[1]]$input,rows,local,cfg,out)
  if(any(!vapply(status,function(x)x$CIAvailable,logical(1))))
    warning("Some confidence limits are NA because too few bootstrap fits succeeded. See method_summary rows in cardio_results.csv.")
  cat("Result CSV: ",normalizePath(result_file,winslash="/"),"\n",sep="")
  invisible(result_file)
}
draw_cardio_figures <- function(input,curves,local,cfg,out) {
  colors<-setNames(grDevices::hcl.colors(length(cfg$methods),"Dark 3"),cfg$methods)
  grDevices::pdf(file.path(out,"unadjusted_data.pdf"),width=7,height=5)
  plot(input$A,input$Y,pch=16,col=grDevices::adjustcolor("black",.55),
    xlab="Daily alcohol intake (mL/day)",ylab="Systolic blood pressure (mmHg)")
  grDevices::dev.off()
  grDevices::pdf(file.path(out,"dose_response.pdf"),width=12,height=7)
  old<-par(mfrow=c(2,4),mar=c(4,4,2,1))
  for(nm in cfg$methods) {
    z<-curves[[nm]];ylim<-range(c(z$Estimate,z$Lower95,z$Upper95),finite=TRUE)
    if(!all(is.finite(ylim)))ylim<-range(input$Y)
    plot(z$Dose,z$Estimate,type="n",xlim=cfg$dose_range,ylim=ylim,main=nm,
      xlab="Daily alcohol intake (mL/day)",ylab="Systolic blood pressure (mmHg)")
    if(all(is.finite(z$Lower95))&&all(is.finite(z$Upper95)))
      polygon(c(z$Dose,rev(z$Dose)),c(z$Lower95,rev(z$Upper95)),col=grDevices::adjustcolor(colors[nm],.2),border=NA)
    lines(z$Dose,z$Estimate,col=colors[nm],lwd=2)
  }
  par(old);grDevices::dev.off()
  if(length(local)) {
    grDevices::pdf(file.path(out,"local_balance.pdf"),width=8,height=5)
    ymax<-max(vapply(local,function(z)max(z$LocalMMD2),numeric(1)),na.rm=TRUE)
    plot(cfg$dose_range,c(0,max(ymax,1e-8)),type="n",xlab="Daily alcohol intake (mL/day)",ylab="Local squared maximum mean discrepancy")
    for(nm in names(local))lines(local[[nm]]$Dose,local[[nm]]$LocalMMD2,col=colors[nm],lwd=2)
    legend("topleft",legend=names(local),col=colors[names(local)],lwd=2,bty="n",cex=.8)
    grDevices::dev.off()
  }
}

if(!isTRUE(getOption("jce.definitions_only",FALSE))) {
  stopifnot(MODE %in% c("run_and_summarize","run","summarize"))
  RUN_DIR <- NULL
  if(MODE!="summarize")RUN_DIR <- run_cardio(DATA_FILE,SEED,B,N_CORES,OUTPUT_DIR,STAT_CONFIG,SCRIPT_FILE)
  if(MODE!="run") {
    roots <- if(!is.null(SUMMARY_ROOTS))SUMMARY_ROOTS else if(!is.null(RUN_DIR))RUN_DIR else OUTPUT_DIR
    RESULT_CSV <- summarize_cardio(roots,OUTPUT_DIR)
  }
}
