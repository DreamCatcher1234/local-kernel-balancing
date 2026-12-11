# install.packages(c("nloptr","gbm","CBPS"))
# Run: Rscript Simulation.R, or open this file in RStudio and click Source.
# PROJECT_DIR=NULL uses the script folder; all relative paths start there.
# To use another folder, set PROJECT_DIR <- "C:/your/project".
# Output: results/simulation/simulation_results.csv.

if(.Platform$OS.type=="windows")invisible(try(Sys.setlocale("LC_CTYPE","English_United States.utf8"),silent=TRUE))

MODE <- "run_and_summarize"
PROJECT_DIR <- NULL
SEED <- 123L
N_REP <- 1000L
REP_START <- 1L
N_CORES <- 100L
SAMPLE_SIZES <- c(200L,500L,1000L)
OUTPUT_DIR <- NULL
SUMMARY_ROOTS <- NULL

CONFIG <- list(
  methods=c("Unweighted","CBGPS","npCBGPS","AiET","GBM","DKBW","GBKBW"),
  seed=SEED,save_weights=TRUE,
  dose_probs=c(.05,.95),grid_length=400L,reference_n=20000L,reference_seed=123L,
  anchor_probs=seq(.15,.90,by=.15),
  local_bandwidth=c(original=12,local_confounding=3),
  kernel_scales=c(.25,.5,1,2),scale_binary=FALSE,
  local_maxeval=5000L,local_xtol=1e-6,local_ftol=1e-9,local_constraint_tol=1e-5,
  gbm_max_trees=20000L,gbm_shrinkage=.01,gbm_depth=3L,gbm_bag_fraction=.5,gbm_min_obs=10L,
  tree_opt_tol=1,aacc_bootstrap=25L,aacc_criterion="pearson",
  npcbps_rho_numerator=.1,cbps_iterations=1000L,
  ai_treatment_degree=1L,ai_covariate_degree=2L,ai_maxiter=200L,
  ai_moment_tolerance=1e-7,ai_rank_tolerance=1e-10,
  outcome_bandwidth_multiplier=.75,
  local_dgp_rho=.80,local_dgp_scale=50,local_dgp_centers=c(.60,.85),
  local_dgp_halfwidth=.10,local_dgp_outcome_strength=4,local_dgp_noise_sd=1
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
SCRIPT_FILE <- script_path("JCE_Simulation.R")
SCRIPT_DIR <- dirname(SCRIPT_FILE)
if(is.null(PROJECT_DIR))PROJECT_DIR<-SCRIPT_DIR
PROJECT_DIR<-normalizePath(path.expand(PROJECT_DIR),winslash="/",mustWork=TRUE)
if(!file.exists(SCRIPT_FILE))stop("Save this script and use RStudio Source or Rscript; see the path instructions at the top.")
if(is.null(OUTPUT_DIR))OUTPUT_DIR<-file.path("results","simulation")
OUTPUT_DIR<-resolve_project_path(OUTPUT_DIR,PROJECT_DIR)
if(!is.null(SUMMARY_ROOTS))SUMMARY_ROOTS<-vapply(SUMMARY_ROOTS,resolve_project_path,character(1),base=PROJECT_DIR)
generate_original <- function(n) {
  X1 <- rnorm(n, -0.5, 1); X2 <- rnorm(n, 1, 1)
  X3 <- rnorm(n); X4 <- rnorm(n, 1, 1); X5 <- rbinom(n, 1, 0.3)
  A <- rchisq(n, df = 3, ncp = 5 * abs(X1) + 6 * abs(X2) + abs(X4) + 3 * abs(X5))
  C0 <- (1 + (-0.5 + 3)^2) + 2 * (1 + (1 - 25)^2)
  Y <- (-0.15 * A^2 + A * (X1^2 + X2^2) - 15 +
    (X1 + 3)^2 + 2 * (X2 - 25)^2 + X3 - C0 + rnorm(n)) / 50
  data.frame(Y, A, Z1 = exp(X1 / 2), Z2 = X2 / (1 + exp(X1)) + 10,
             Z3 = X1 * X3 / 25 + 0.6, Z4 = (X4 - 1)^2, Z5 = X5)
}

local_contrast <- function(a, cfg) {
  u <- a / cfg$local_dgp_scale
  pmax(1 - abs(u - cfg$local_dgp_centers[1]) / cfg$local_dgp_halfwidth, 0) -
    pmax(1 - abs(u - cfg$local_dgp_centers[2]) / cfg$local_dgp_halfwidth, 0)
}

true_curve <- function(a, scenario) {
  if (scenario == "original") (-0.15 * a^2 + 3.25 * a - 15) / 50 else
    1 + 0.04 * a - 0.001 * a^2
}

generate_data <- function(n, scenario, cfg, seed) {
  set.seed(seed)
  if (scenario == "original") return(generate_original(n))
  X <- cbind(matrix(rnorm(n * 4), n, 4), rbinom(n, 1, 0.5))
  g <- tanh(0.8 * X[, 1] + 0.6 * X[, 2] * X[, 3] + 0.4 * (2 * X[, 5] - 1))
  A <- numeric(n)
  remaining <- seq_len(n)
  # Rejection sampling from a known, positive conditional density.
  while (length(remaining)) {
    proposal <- runif(length(remaining), 0, cfg$local_dgp_scale)
    accept <- runif(length(remaining)) <=
      (1 + cfg$local_dgp_rho * g[remaining] * local_contrast(proposal, cfg)) / (1 + cfg$local_dgp_rho)
    A[remaining[accept]] <- proposal[accept]
    remaining <- remaining[!accept]
  }
  Y <- true_curve(A, scenario) + cfg$local_dgp_outcome_strength * local_contrast(A, cfg) * g +
    0.5 * X[, 1] + 0.3 * (X[, 4]^2 - 1) + 0.4 * (X[, 5] - 0.5) +
    rnorm(n, sd = cfg$local_dgp_noise_sd)
  colnames(X) <- paste0("Z", 1:5)
  data.frame(Y, A, X)
}

scale_covariates <- function(X, scale_binary) {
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

prepare_local <- function(X, A, scenario, cfg) {
  Xs <- scale_covariates(X, cfg$scale_binary)
  distance <- stats::dist(Xs)
  sigma <- median(distance[distance > 0])
  D2 <- as.matrix(distance)^2
  K <- matrix(0, length(A), length(A))
  # A handful of full matrices: a loop avoids retaining a 3D array in memory.
  for (s in cfg$kernel_scales) K <- K + exp(-D2 / (2 * (s * sigma)^2))
  K <- K / length(cfg$kernel_scales)
  anchors <- as.numeric(quantile(A, cfg$anchor_probs, names = FALSE, type = 8))
  H <- exp(-0.5 * (outer(A, anchors, "-") / cfg$local_bandwidth[[scenario]])^2)
  q <- colSums(H)
  list(n = length(A), K = K, Ku = rowMeans(K), constant = mean(K),
       H = H, L = sweep(H, 2, q, "/"), q = q,
       anchors = anchors)
}

local_value_gradient <- function(w, sys) {
  P <- sys$L * w
  KP <- sys$K %*% P
  list(value = colSums(P * (KP - 2 * sys$Ku)) + sys$constant,
       gradient = t(2 * sys$L * (KP - sys$Ku)))
}

local_mmd <- function(w, sys) {
  P <- sys$H * w
  mass <- colSums(P)
  if (any(mass <= 0) || any(!is.finite(mass))) return(rep(Inf, ncol(P)))
  # Conditional empirical distributions used ONLY inside the balance statistic.
  # The input w is not modified or returned as a new normalized weight vector.
  P <- sweep(P, 2, mass, "/")
  pmax(colSums(P * (sys$K %*% P - 2 * sys$Ku)) + sys$constant, 0)
}

solve_local <- function(sys, cfg) {
  n <- sys$n; J <- ncol(sys$H)
  last_w <- last <- NULL
  at <- function(w) {
    if (!identical(w, last_w)) {
      last <<- local_value_gradient(w, sys)
      last_w <<- w
    }
    last
  }
  eq_jac <- cbind(rbind(rep(1 / n, n), t(sys$L)), 0)
  inequality <- function(x) {
    w <- x[seq_len(n)]
    v <- at(w)$value - x[n + 1L]
    v
  }
  jacobian <- function(x) {
    w <- x[seq_len(n)]
    g <- cbind(at(w)$gradient, -1)
    g
  }
  equality <- function(x) c(mean(x[seq_len(n)]) - 1, colSums(sys$L * x[seq_len(n)]) - 1)
  fit <- nloptr::nloptr(
    x0 = c(rep(1, n), max(at(rep(1, n))$value) + 1e-7),
    eval_f = function(x) x[n + 1L], eval_grad_f = function(x) c(rep(0, n), 1),
    eval_g_ineq = inequality, eval_jac_g_ineq = jacobian,
    eval_g_eq = equality, eval_jac_g_eq = function(x) eq_jac,
    lb = c(rep(0, n), 0), ub = rep(Inf, n + 1L),
    opts = list(algorithm = "NLOPT_LD_SLSQP", maxeval = cfg$local_maxeval,
      xtol_rel = cfg$local_xtol, ftol_rel = cfg$local_ftol, print_level = 0,
      tol_constraints_eq = rep(cfg$local_constraint_tol, J + 1L),
      tol_constraints_ineq = rep(cfg$local_constraint_tol, J)))
  # Keep feasibility checks at the solver boundary, not inside every objective call.
  error <- max(abs(equality(fit$solution)), pmax(inequality(fit$solution), 0))
  if (fit$status < 0L && fit$status != -4L || error > 20 * cfg$local_constraint_tol)
    stop("Local optimizer failed: status=", fit$status, ", constraint error=", signif(error, 3))
  list(weights = fit$solution[seq_len(n)], status = fit$status)
}

marginal_log_density <- function(A) {
  d <- density(A, n = max(512L, min(2048L, 2L * length(A))))
  log(approx(d$x, d$y, xout = A, rule = 2)$y)
}

make_gbm_candidates <- function(X, A, cfg) {
  fit <- gbm::gbm(A ~ ., data = data.frame(A, X), distribution = "gaussian",
    n.trees = cfg$gbm_max_trees, interaction.depth = cfg$gbm_depth,
    shrinkage = cfg$gbm_shrinkage, bag.fraction = cfg$gbm_bag_fraction,
    n.minobsinnode = cfg$gbm_min_obs, train.fraction = 1, keep.data = FALSE, verbose = FALSE)
  normal_num <- dnorm(A, mean(A), sd(A), log = TRUE)
  kde_num <- marginal_log_density(A)
  cache <- new.env(parent = emptyenv())
  function(m) {
    m <- as.integer(round(m)); key <- as.character(m)
    if (!exists(key, cache, inherits = FALSE)) {
      pred <- as.numeric(predict(fit, newdata = X, n.trees = m))
      log_den <- dnorm(A, pred, sd(A - pred), log = TRUE)
      # Direct GPS ratios: no shifting by max(log w), no weight normalization.
      assign(key, list(normal = exp(normal_num - log_den), kde = exp(kde_num - log_den)), cache)
    }
    get(key, cache, inherits = FALSE)
  }
}

aacc <- function(A, X, w, cfg, seed) {
  set.seed(seed)
  correlations <- vapply(seq_len(cfg$aacc_bootstrap), function(b) {
    i <- sample.int(length(A), replace = TRUE, prob = w)
    # Matrix cor() handles all covariates together; no loop over covariates.
    as.numeric(suppressWarnings(cor(A[i], X[i, , drop = FALSE], method = cfg$aacc_criterion)))
  }, numeric(ncol(X)))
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
      value <- if (all(is.finite(w)) && sum(w) > 0) score(w) else Inf
      assign(key, value, scores)
    }
    get(key, scores, inherits = FALSE)
  }
  opt <- stats::optimize(objective, interval = c(1, cfg$gbm_max_trees), tol = cfg$tree_opt_tol)
  # optimize() does not evaluate interval boundaries; check only these two too.
  boundary_check <- c(1L, as.integer(round(opt$minimum)), cfg$gbm_max_trees)
  m <- boundary_check[which.min(vapply(boundary_check, objective, numeric(1)))]
  if (!is.finite(objective(m))) stop("No finite GBM selection score.")
  list(weights = candidates(m)[[weight_type]], tree = m)
}

cbps_weights <- function(X, A, cfg, nonparametric) {
  dat <- data.frame(A, X)
  fit <- if (nonparametric) {
    CBPS::npCBPS(A ~ ., data = dat, corprior = cfg$npcbps_rho_numerator / length(A))
  } else {
    CBPS::CBPS(A ~ ., data = dat, ATT = 0, method = "exact",
               iterations = cfg$cbps_iterations, standardize = FALSE)
  }
  list(weights = fit$weights)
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

  # Centering each marginal sieve is an invertible reparameterization of
  # the original marginal and tensor-product restrictions, not a new target.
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
    # A binary dummy's square is linearly dependent on its constant and
    # linear term; omit that mathematically redundant polynomial only.
    original <- X[, keep_x, drop = FALSE]
    has_three_levels <- vapply(seq_len(ncol(original)), function(j)
      length(unique(original[, j])) > 2L, logical(1L))
    if (degree_x == 2L && any(has_three_levels))
      V <- cbind(V, V[, has_three_levels, drop = FALSE]^2)
    V <- sweep(V, 2L, colMeans(V), "-")
  }
  interaction <- do.call(cbind, lapply(seq_len(ncol(U)), function(k) V * U[, k]))
  G <- cbind(U, V, interaction)
  # Every target for these centered marginal and joint moments is zero.
  # Scale columns solely to make convergence diagnostics comparable.
  column_scale <- sqrt(colMeans(G^2))
  active <- is.finite(column_scale) & column_scale > sqrt(.Machine$double.eps)
  G <- G[, active, drop = FALSE]
  column_scale <- column_scale[active]
  G_scaled <- sweep(G, 2L, column_scale, "/")
  qg <- qr(G_scaled, tol = rank_tolerance, LAPACK = FALSE)
  rank <- qg$rank
  if (!rank) stop("Ai2021_ET has no identifiable nonconstant moments.")
  # Remove only numerical linear redundancy. All original moment residuals
  # are checked below, including any columns removed by this decomposition.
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

  # Profiling out the constant multiplier solves the total-mass constraint
  # analytically: eta_0 = -log(mean(exp(F theta))). This is part of solving
  # the ET dual, not rescaling an already estimated weight vector.
  theta <- numeric(rank)
  fit <- evaluate(theta, hessian = TRUE)
  converged <- FALSE
  for (iteration in seq_len(maxiter)) {
    if (max(abs(fit$gradient)) <= tolerance / 10) {
      converged <- TRUE
      break
    }
    direction <- NULL
    # A small diagonal adjustment only stabilizes the Newton search
    # direction. Neither the objective nor any moment restriction changes.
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
  # Use the actual original constraints as the acceptance criterion, rather
  # than an optimizer's reported status or a small parameter step.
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
  h <- cfg$outcome_bandwidth_multiplier * bw.nrd0(A)
  U <- outer(A, grid, "-")
  K <- exp(-0.5 * (U / h)^2); KU <- K * U
  list(G = length(grid), moments = cbind(K, KU, KU * U, K * Y, KU * Y))
}

estimate_curve <- function(w, cache) {
  m <- matrix(as.numeric(crossprod(w, cache$moments)), cache$G, 5L)
  # Algebraic ratios of raw weighted moments avoid scale-dependent determinant
  # thresholds. This does not rescale or overwrite the supplied model weights.
  r <- m[, 2:5, drop = FALSE] / m[, 1]
  den <- r[, 2] - r[, 1]^2
  ans <- (r[, 2] * r[, 3] - r[, 1] * r[, 4]) / den
  ans[den <= .Machine$double.eps * pmax(abs(r[, 2]), .Machine$double.xmin)] <- NA_real_
  ans
}

balance_metrics <- function(w, sys) {
  c(MaxLocalMMD2 = max(local_mmd(w, sys)))
}

simulation_seed <- function(cfg, scenario, n, rep_id, offset = 0) {
  scenario_offset <- if (scenario == "original") 0 else 100000000
  as.integer((cfg$seed + as.double(n) * 10000 + rep_id + scenario_offset + offset) %% 2147483646)
}

run_replication <- function(n, rep_id, scenario, cfg, grid) {
  dat <- generate_data(n, scenario, cfg, simulation_seed(cfg, scenario, n, rep_id))
  A <- dat$A; Y <- dat$Y; X <- dat[, paste0("Z", 1:5)]
  sys <- prepare_local(X, A, scenario, cfg)
  outcome <- prepare_outcome(Y, A, grid, cfg)
  methods <- cfg$methods
  curves <- matrix(NA_real_, length(methods), length(grid), dimnames = list(methods, NULL))
  metrics <- matrix(NA_real_, length(methods), 1L,
                    dimnames = list(methods, "MaxLocalMMD2"))
  weights <- details <- setNames(vector("list", length(methods)), methods)
  errors <- notes <- setNames(rep("", length(methods)), methods)
  candidates <- NULL
  if (any(c("GBM", "GBKBW") %in% methods)) {
    set.seed(simulation_seed(cfg, scenario, n, rep_id, 4000000))
    candidates <- tryCatch(make_gbm_candidates(X, A, cfg), error = identity)
  }
  # Different estimators have different algorithms. One loop over methods keeps
  # this dispatch readable; matrices are reused rather than rebuilt inside it.
  for (nm in methods) {
    tryCatch(withCallingHandlers({
      method_seed <- simulation_seed(cfg, scenario, n, rep_id,
        switch(nm, npCBGPS = 2000000, CBGPS = 1000000, 5000000))
      set.seed(method_seed)
      if (nm %in% c("GBM", "GBKBW") && inherits(candidates, "error"))
        stop(conditionMessage(candidates))
      fit <- switch(nm,
        Unweighted = list(weights = rep(1, n)),
        DKBW = solve_local(sys, cfg),
        AiET = ai2021_et_weights(X, A, cfg),
        GBKBW = select_gbm(candidates, function(w) max(local_mmd(w, sys)), "kde", cfg),
        GBM = select_gbm(candidates, function(w) aacc(A, X, w, cfg, method_seed), "normal", cfg),
        CBGPS = cbps_weights(X, A, cfg, FALSE),
        npCBGPS = cbps_weights(X, A, cfg, TRUE))
      w <- fit$weights
      # Do not repair a failed model by changing its weights.
      if (length(w) != n || any(!is.finite(w)) || any(w < 0) || sum(w) <= 0)
        stop("Model returned invalid weights.")
      if (cfg$save_weights) weights[[nm]] <- w
      details[[nm]] <- fit[setdiff(names(fit), "weights")]
      curve <- estimate_curve(w, outcome)
      if (any(!is.finite(curve))) stop("Non-finite dose-response estimate.")
      curves[nm, ] <- curve
      metrics[nm, ] <- balance_metrics(w, sys)
    }, warning = function(w) {
      notes[nm] <<- paste(notes[nm], conditionMessage(w), sep = " | ")
      invokeRestart("muffleWarning")
    }), error = function(e) errors[nm] <<- conditionMessage(e))
  }
  list(n = n, rep = rep_id, scenario = scenario, curves = curves, metrics = metrics,
       weights = if (cfg$save_weights) weights else NULL, details = details,
       errors = errors, notes = notes)
}
SIM_ENGINE <- c("generate_original","local_contrast","true_curve","generate_data","scale_covariates","prepare_local","local_value_gradient","local_mmd","solve_local","marginal_log_density","make_gbm_candidates","aacc","select_gbm","cbps_weights","prepare_outcome","estimate_curve","balance_metrics","simulation_seed","run_replication","ai2021_et_weights")
simulation_file_job <- function(job) {
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  ctx<-get(".simulation_context",envir=.GlobalEnv)
  if(file.exists(job$path))return(invisible(NULL))
  result<-tryCatch(run_replication(job$n,job$rep,job$scenario,ctx$cfg,ctx$grids[[job$scenario]]),
    error=function(e)list(n=job$n,rep=job$rep,scenario=job$scenario,fatal_error=conditionMessage(e)))
  result$data_seed<-simulation_seed(ctx$cfg,job$scenario,job$n,job$rep)
  result$signature<-ctx$signature
  save_new(result,job$path)
  invisible(NULL)
}
run_simulation <- function(cfg,sample_sizes,n_rep,rep_start,n_cores,output_dir,script_file) {
  versions<-check_packages();set_single_thread()
  n_rep<-positive_integer(n_rep,"N_REP");rep_start<-positive_integer(rep_start,"REP_START")
  stopifnot(all(sample_sizes>=20),!anyDuplicated(sample_sizes),all(sample_sizes==as.integer(sample_sizes)))
  if(rep_start+n_rep-1L>10000L)stop("REP_START + N_REP - 1 must not exceed 10000 with the retained seed formula.")
  stopifnot(all(cfg$methods %in% c("Unweighted","CBGPS","npCBGPS","AiET","GBM","DKBW","GBKBW")))
  RNGkind("Mersenne-Twister","Inversion","Rejection")
  grids<-lapply(c("original","local_confounding"),function(sc){
    endpoints<-if(sc=="local_confounding")cfg$dose_probs*cfg$local_dgp_scale else
      quantile(generate_data(cfg$reference_n,sc,cfg,cfg$reference_seed)$A,cfg$dose_probs,names=FALSE,type=8)
    seq(endpoints[1],endpoints[2],length.out=cfg$grid_length)
  });names(grids)<-c("original","local_confounding")
  cfg_compatible<-cfg;cfg_compatible$seed<-NULL
  compatibility<-list(config=cfg_compatible,grids=grids,engine=engine_hash(SIM_ENGINE),
    R=as.character(getRversion()),platform=R.version$platform,packages=versions,rng=c("Mersenne-Twister","Inversion","Rejection"))
  signature<-hash_object(list(compatibility=compatibility,seed=cfg$seed,sample_sizes=sample_sizes,n_rep=n_rep,rep_start=rep_start))
  run_dir<-file.path(output_dir,sprintf("seed%d_rep%d_to%d",cfg$seed,rep_start,rep_start+n_rep-1L))
  meta<-list(schema="JCE_SIMULATION_V1",signature=signature,compatibility=compatibility,cfg=cfg,
    sample_sizes=sample_sizes,n_rep=n_rep,rep_start=rep_start,grids=grids)
  meta<-get_or_create_meta(file.path(run_dir,"jce_meta.rds"),meta,script_file)
  jobs<-list()
  for(sc in names(grids))for(n in sample_sizes)for(r in seq.int(rep_start,length.out=n_rep)) {
    p<-file.path(run_dir,sc,sprintf("sim_n%d_rep%06d.rds",n,r))
    if(!valid_saved(p,signature))jobs[[length(jobs)+1L]]<-list(n=n,rep=r,scenario=sc,path=p)
  }
  parallel_jobs(jobs,"simulation_file_job",".simulation_context",
    list(cfg=cfg,grids=grids,signature=signature),n_cores,script_file)
  cat("Simulation results: ",normalizePath(run_dir,winslash="/"),"\n",sep="")
  invisible(run_dir)
}
summarize_simulation <- function(roots,output_dir) {
  metas<-find_metadata(roots,"JCE_SIMULATION_V1")
  cfg<-metas[[1]]$cfg;grids<-metas[[1]]$grids
  seen<-new.env(parent=emptyenv());acc<-new.env(parent=emptyenv())
  expected<-list();available<-list();messages<-duplicates<-list()
  for(meta in metas)for(sc in names(grids))for(n in meta$sample_sizes) {
    pair<-paste(sc,n,sep="|")
    seeds<-vapply(seq.int(meta$rep_start,length.out=meta$n_rep),function(r)simulation_seed(meta$cfg,sc,n,r),integer(1))
    expected[[pair]]<-unique(c(expected[[pair]],seeds))
    for(r in seq.int(meta$rep_start,length.out=meta$n_rep)) {
      path<-file.path(dirname(meta$meta_file),sc,sprintf("sim_n%d_rep%06d.rds",n,r))
      if(!file.exists(path))next
      z<-readRDS(path)
      if(!identical(z$signature,meta$signature))stop("Signature mismatch: ",path)
      key<-paste(pair,z$data_seed,sep="|")
      digest<-hash_object(z[setdiff(names(z),c("signature","rep"))])
      if(exists(key,seen,inherits=FALSE)) {
        if(!identical(get(key,seen),digest))stop("Conflicting results for the same generated data: ",key)
        duplicates[[length(duplicates)+1L]]<-data.frame(Scenario=sc,n=n,DataSeed=z$data_seed,File=path)
        next
      }
      assign(key,digest,seen);available[[pair]]<-c(available[[pair]],z$data_seed)
      truth<-true_curve(grids[[sc]],sc)
      for(nm in cfg$methods) {
        k<-paste(pair,nm,sep="|")
        if(!exists(k,acc,inherits=FALSE))assign(k,list(valid=0L,error=numeric(length(truth)),squared=numeric(length(truth)),absolute=0,
          curve=numeric(length(truth)),metrics=c(MaxLocalMMD2=0)),acc)
        error<-if(!is.null(z$fatal_error))z$fatal_error else z$errors[[nm]]
        if(is.null(error))error<-""
        valid<-!nzchar(error)&&!is.null(z$curves)&&nm %in% rownames(z$curves)&&all(is.finite(z$curves[nm,]))
        if(valid) {
          a<-get(k,acc);e<-z$curves[nm,]-truth
          a$valid<-a$valid+1L;a$error<-a$error+e;a$squared<-a$squared+e^2
          a$absolute<-a$absolute+sum(abs(e));a$curve<-a$curve+z$curves[nm,]
          a$metrics<-a$metrics+z$metrics[nm,"MaxLocalMMD2"];assign(k,a,acc)
        }
        note<-if(!is.null(z$notes))z$notes[[nm]] else ""
        if(nzchar(error)||(!is.null(note)&&nzchar(note)))messages[[length(messages)+1L]]<-
          data.frame(Scenario=sc,n=n,DataSeed=z$data_seed,Method=nm,Error=error,Warning=if(is.null(note))"" else note)
      }
    }
  }
  rows<-status<-curves<-list()
  for(pair in names(expected)) {
    bits<-strsplit(pair,"|",fixed=TRUE)[[1]];sc<-bits[1];n<-as.integer(bits[2]);G<-length(grids[[sc]])
    avail<-length(unique(available[[pair]]));planned<-length(expected[[pair]])
    for(nm in cfg$methods) {
      k<-paste(pair,nm,sep="|");a<-if(exists(k,acc,inherits=FALSE))get(k,acc) else NULL
      valid<-if(is.null(a))0L else a$valid
      values<-c(MAE=NA_real_,IRMSE=NA_real_,MaxLocalMMD2=NA_real_)
      if(valid) {
        # Equal-grid approximations retain the original summary definitions.
        values[1:2]<-c(a$absolute/(valid*G),mean(sqrt(a$squared/valid)))
        values["MaxLocalMMD2"]<-a$metrics["MaxLocalMMD2"]/valid
        curves[[length(curves)+1L]]<-data.frame(Scenario=sc,n=n,Method=nm,Dose=grids[[sc]],Truth=true_curve(grids[[sc]],sc),Estimate=a$curve/valid)
      }
      rows[[length(rows)+1L]]<-cbind(data.frame(Scenario=sc,n=n,Method=nm),as.data.frame(as.list(values)))
      status[[length(status)+1L]]<-data.frame(Scenario=sc,n=n,Method=nm,Expected=planned,Available=avail,Valid=valid,Failed=avail-valid,Missing=planned-avail)
    }
  }
  out<-output_dir
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  result<-merge(do.call(rbind,rows),do.call(rbind,status),by=c("Scenario","n","Method"),sort=FALSE)
  result<-result[order(match(result$Scenario,names(grids)),result$n,match(result$Method,cfg$methods)),]
  rownames(result)<-NULL
  result$OmittedDuplicateCopies<-0L
  result$ErrorMessages<-result$WarningMessages<-""
  for(i in seq_len(nrow(result))) {
    if(length(duplicates)) {
      dd<-do.call(rbind,duplicates)
      result$OmittedDuplicateCopies[i]<-sum(dd$Scenario==result$Scenario[i]&dd$n==result$n[i])
    }
    if(length(messages)) {
      mm<-do.call(rbind,messages)
      ix<-mm$Scenario==result$Scenario[i]&mm$n==result$n[i]&mm$Method==result$Method[i]
      result$ErrorMessages[i]<-paste(unique(mm$Error[ix&nzchar(mm$Error)]),collapse=" | ")
      result$WarningMessages[i]<-paste(unique(mm$Warning[ix&nzchar(mm$Warning)]),collapse=" | ")
    }
  }
  result_file<-file.path(out,"simulation_results.csv")
  write_csv(result,result_file)
  saveRDS(list(results=result,mean_curves=if(length(curves))do.call(rbind,curves) else NULL,
    messages=messages,duplicates=duplicates,config=cfg,grids=grids),
    file.path(out,"simulation_summary.rds"),version=3)
  cat("Result CSV: ",normalizePath(result_file,winslash="/"),"\n",sep="")
  invisible(result_file)
}

if(!isTRUE(getOption("jce.definitions_only",FALSE))) {
  stopifnot(MODE %in% c("run_and_summarize","run","summarize"))
  RUN_DIR <- NULL
  if(MODE!="summarize")RUN_DIR <- run_simulation(CONFIG,SAMPLE_SIZES,N_REP,REP_START,N_CORES,OUTPUT_DIR,SCRIPT_FILE)
  if(MODE!="run") {
    roots <- if(!is.null(SUMMARY_ROOTS))SUMMARY_ROOTS else if(!is.null(RUN_DIR))RUN_DIR else OUTPUT_DIR
    RESULT_CSV <- summarize_simulation(roots,OUTPUT_DIR)
  }
}
