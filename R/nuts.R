# Public nuts() method constructor and fit_graph.jaba_method_nuts_tmb() driver

#' Fit a `jaba` graph with RTMB and Stan HMC/NUTS (`tmbstan`)
#'
#' Compiles a [jaba.graph::jaba_graph()] directly into an unconstrained
#' `RTMB::MakeADFun()` objective and samples the posterior using Stan's
#' No-U-Turn Sampler via [tmbstan::tmbstan()].
#'
#' Two inference modes are supported:
#' * `laplace = FALSE` (default): joint HMC/NUTS over all continuous unknowns;
#'   discrete latent variables must be placed in [jaba.graph::integrate_out()] and
#'   are summed out exactly.
#' * `laplace = TRUE`: RTMB sparse Laplace marginalization over continuous
#'   random effects (specified via [jaba.graph::integrate_out()] or `random`),
#'   sampling the remaining hyperparameters and fixed effects with `tmbstan`
#'   and recovering conditional posterior summaries and worlds for the random
#'   effects.
#'
#' @param draws Integer number of post-warmup draws per chain.
#' @param warmup Integer number of warmup (adaptation) iterations per chain.
#' @param chains Integer number of Markov chains.
#' @param seed Optional integer random seed passed directly to `tmbstan`.
#' @param laplace Logical; if `TRUE`, marginalize continuous `random` variables
#'   using RTMB's sparse Laplace approximation inside `tmbstan`.
#' @param random Optional character vector of continuous parameter names to
#'   marginalize via Laplace when `laplace = TRUE`. If `NULL`, continuous
#'   variables marked with [jaba.graph::integrate_out()] are used.
#' @param cores Integer number of CPU cores. Because RTMB `TMBad` external
#'   pointers are not fork-safe, values `> 1` emit a warning and are forced to
#'   `1L`.
#' @param adapt_delta Optional target Metropolis acceptance rate forwarded
#'   inside Stan's `control` list (e.g., `0.9` or `0.95`).
#' @param max_treedepth Optional maximum NUTS tree depth forwarded inside
#'   Stan's `control` list (e.g., `12L`).
#' @param control Named list of Stan HMC control settings (such as
#'   `adapt_delta`, `max_treedepth`, `stepsize`, `stepsize_jitter`, `metric`)
#'   or additional `rstan::sampling()` options.
#' @param init Initialization argument passed to `tmbstan::tmbstan()`
#'   (default `"random"`). Ignored when `start` is supplied.
#' @param start Optional named list of natural-scale starting values for
#'   parameters.
#' @param refresh Integer progress print frequency passed to Stan (default `0L`,
#'   silent).
#' @param align Logical; if `TRUE` (default), automatically aligns draws across
#'   chains for detected graph symmetries (label-switching, sign-flipping, and
#'   orthogonal Procrustes rotation) via [jaba.graph::align_draws()].
#' @param ... Unused; passing `objective` or unknown arguments raises an error.
#' @return A method object of class `c("jaba_method_nuts_tmb", "jaba_method_nuts", "jaba_method")`
#'   for [jaba.graph::fit()].
#' @export
nuts <- function(draws = 1000L, warmup = 1000L, chains = 4L, seed = 1L,
                 laplace = FALSE, random = NULL, cores = 1L,
                 adapt_delta = NULL, max_treedepth = NULL,
                 control = list(), init = "random", start = NULL,
                 refresh = 0L, align = TRUE, ...) {
  jaba.graph::graph_method_dots("nuts", ...)
  if (!is.numeric(draws) || length(draws) != 1L || is.na(draws) || draws < 1) {
    stop("nuts(): `draws` must be a positive integer", call. = FALSE)
  }
  if (!is.numeric(warmup) || length(warmup) != 1L || is.na(warmup) || warmup < 1) {
    stop("nuts(): `warmup` must be a positive integer", call. = FALSE)
  }
  if (!is.numeric(chains) || length(chains) != 1L || is.na(chains) || chains < 1) {
    stop("nuts(): `chains` must be a positive integer", call. = FALSE)
  }
  if (!is.list(control)) {
    stop("nuts(): `control` must be a named list", call. = FALSE)
  }

  m <- jaba.graph::graph_method(
    "nuts",
    args = list(
      draws = as.integer(draws),
      warmup = as.integer(warmup),
      chains = as.integer(chains),
      seed = seed,
      laplace = isTRUE(laplace),
      random = random,
      cores = as.integer(cores),
      adapt_delta = adapt_delta,
      max_treedepth = max_treedepth,
      control = control,
      init = init,
      start = start,
      refresh = as.integer(refresh),
      align = isTRUE(align)
    ),
    capabilities = list(
      mode = "mcmc",
      supports_actions = "integrate_out",
      supports_crossed_mixed = TRUE,
      supports_fix_integrated = TRUE,
      has_marginal_lik = FALSE
    )
  )
  class(m) <- c("jaba_method_nuts_tmb", class(m))
  m
}

# Map an unconstrained draw vector for a list of variables to a flat natural-scale vector
nuts_u_to_nat_vec <- function(u_vec, vars, transforms) {
  out <- vector("list", length(vars))
  off <- 0L
  for (i in seq_along(vars)) {
    v <- vars[i]
    tr <- transforms[[v]]
    u_v <- u_vec[off + seq_len(tr$u_len)]
    off <- off + tr$u_len
    out[[i]] <- as.numeric(tr$backward(u_v)$x)
  }
  unlist(out, use.names = FALSE)
}

# Map a matrix of unconstrained draws (M x p_u) to a matrix of natural-scale draws (M x p_nat)
nuts_u_mat_to_nat_mat <- function(u_mat, vars, transforms) {
  n_draws <- nrow(u_mat)
  nat_names <- unlist(lapply(vars, function(v) transforms[[v]]$nat_names), use.names = FALSE)
  n_nat <- length(nat_names)
  nat_mat <- matrix(NA_real_, nrow = n_draws, ncol = n_nat)
  colnames(nat_mat) <- nat_names

  off_u <- 0L
  off_n <- 0L
  for (v in vars) {
    tr <- transforms[[v]]
    u_len <- tr$u_len
    n_len <- length(tr$nat_names)
    u_cols <- off_u + seq_len(u_len)
    n_cols <- off_n + seq_len(n_len)

    # Fast vectorized path for common elementwise transforms without fix()
    if (!isTRUE(tr$has_fix) && tr$kind == "identity") {
      nat_mat[, n_cols] <- u_mat[, u_cols, drop = FALSE]
    } else if (!isTRUE(tr$has_fix) && tr$kind == "log") {
      nat_mat[, n_cols] <- exp(u_mat[, u_cols, drop = FALSE])
    } else if (!isTRUE(tr$has_fix) && tr$kind == "logit") {
      nat_mat[, n_cols] <- stats::plogis(u_mat[, u_cols, drop = FALSE])
    } else {
      for (m in seq_len(n_draws)) {
        nat_mat[m, n_cols] <- as.numeric(tr$backward(u_mat[m, u_cols])$x)
      }
    }
    off_u <- off_u + u_len
    off_n <- off_n + n_len
  }
  nat_mat
}

# Inverse map: natural-scale draws (M x p_nat, e.g. post-alignment) -> unconstrained matrix (M x p_u)
nuts_nat_mat_to_u_mat <- function(nat_mat, vars, transforms) {
  n_draws <- nrow(nat_mat)
  p_u <- sum(vapply(vars, function(v) transforms[[v]]$u_len, integer(1)))
  u_mat <- matrix(NA_real_, nrow = n_draws, ncol = p_u)
  off_u <- 0L
  off_n <- 0L
  for (v in vars) {
    tr <- transforms[[v]]
    u_len <- tr$u_len
    n_len <- length(tr$nat_names)
    u_cols <- off_u + seq_len(u_len)
    n_cols <- off_n + seq_len(n_len)
    if (u_len > 0L) {
      if (!isTRUE(tr$has_fix) && tr$kind == "identity") {
        u_mat[, u_cols] <- nat_mat[, n_cols, drop = FALSE]
      } else if (!isTRUE(tr$has_fix) && tr$kind == "log") {
        u_mat[, u_cols] <- log(pmax(nat_mat[, n_cols, drop = FALSE], 1e-12))
      } else if (!isTRUE(tr$has_fix) && tr$kind == "logit") {
        p_cl <- pmin(pmax(nat_mat[, n_cols, drop = FALSE], 1e-12), 1 - 1e-12)
        u_mat[, u_cols] <- stats::qlogis(p_cl)
      } else {
        for (m in seq_len(n_draws)) {
          u_mat[m, u_cols] <- tr$forward(nat_mat[m, n_cols])
        }
      }
    }
    off_u <- off_u + u_len
    off_n <- off_n + n_len
  }
  u_mat
}

# Compute split-Rhat and bulk/tail ESS on a 3D array [iter, chain, par]
nuts_convergence_stats <- function(nat_arr) {
  n_par <- dim(nat_arr)[3L]
  p_names <- dimnames(nat_arr)[[3L]]
  use_posterior <- requireNamespace("posterior", quietly = TRUE)

  rhat <- rep(NA_real_, n_par)
  ess_bulk <- rep(NA_real_, n_par)
  ess_tail <- rep(NA_real_, n_par)

  for (j in seq_len(n_par)) {
    mat_j <- nat_arr[, , j, drop = TRUE]
    if (is.null(dim(mat_j))) mat_j <- matrix(mat_j, ncol = 1L)
    if (all(!is.finite(mat_j)) || stats::sd(as.numeric(mat_j), na.rm = TRUE) == 0) {
      next
    }
    if (use_posterior) {
      rhat[j] <- tryCatch(suppressWarnings(as.numeric(posterior::rhat(mat_j))), error = function(e) NA_real_)
      ess_bulk[j] <- tryCatch(suppressWarnings(as.numeric(posterior::ess_bulk(mat_j))), error = function(e) NA_real_)
      ess_tail[j] <- tryCatch(suppressWarnings(as.numeric(posterior::ess_tail(mat_j))), error = function(e) NA_real_)
    } else {
      mon <- tryCatch(
        suppressWarnings(rstan::monitor(array(mat_j, dim = c(nrow(mat_j), ncol(mat_j), 1L)),
                                        warmup = 0L, print = FALSE)),
        error = function(e) NULL
      )
      if (!is.null(mon)) {
        rhat[j] <- as.numeric(mon[1L, "Rhat"])
        ess_bulk[j] <- as.numeric(mon[1L, "Bulk_ESS"])
        ess_tail[j] <- as.numeric(mon[1L, "Tail_ESS"])
      }
    }
  }
  list(
    par = p_names,
    rhat = rhat,
    ess_bulk = ess_bulk,
    ess_tail = ess_tail
  )
}

# Extract HMC/NUTS sampler diagnostics from a stanfit
nuts_extract_sampler_diag <- function(stanfit, max_td = 10L) {
  sp <- tryCatch(rstan::get_sampler_params(stanfit, inc_warmup = FALSE), error = function(e) list())
  divergent <- 0L
  max_treedepth_hits <- 0L
  accept_vals <- numeric(0)
  ebfmi <- numeric(length(sp))

  for (ch in seq_along(sp)) {
    mat <- sp[[ch]]
    if ("divergent__" %in% colnames(mat)) {
      divergent <- divergent + as.integer(sum(mat[, "divergent__"] > 0))
    }
    if ("treedepth__" %in% colnames(mat)) {
      max_treedepth_hits <- max_treedepth_hits + as.integer(sum(mat[, "treedepth__"] >= max_td))
    }
    if ("accept_stat__" %in% colnames(mat)) {
      accept_vals <- c(accept_vals, mat[, "accept_stat__"])
    }
    if ("energy__" %in% colnames(mat)) {
      en <- mat[, "energy__"]
      en <- en[is.finite(en)]
      denom <- if (length(en) >= 2L) sum((en - mean(en))^2) else 0
      ebfmi[ch] <- if (is.finite(denom) && denom > 0) sum(diff(en)^2) / denom else NA_real_
    } else {
      ebfmi[ch] <- NA_real_
    }
  }

  list(
    divergent = divergent,
    max_treedepth_hits = max_treedepth_hits,
    ebfmi = ebfmi,
    mean_accept_stat = if (length(accept_vals) > 0L) mean(accept_vals, na.rm = TRUE) else NA_real_
  )
}

# Recover conditional posterior modes, SDs, and world draws for Laplace-marginalized random effects
nuts_recover_laplace_random <- function(comp, u_outer_draws, max_worlds = 400L) {
  obj <- comp$obj
  rnd_vars <- comp$random_vars
  transforms <- comp$transforms
  rnd_idx <- obj$env$random
  n_r <- length(rnd_idx)
  n_draws <- nrow(u_outer_draws)

  # Evaluate conditional mode & sparse Hessian at the posterior mean of outer parameters
  u_mean <- colMeans(u_outer_draws)
  obj$fn(u_mean)
  full_mean <- as.numeric(obj$env$last.par)
  r_mode_u <- full_mean[rnd_idx]
  r_mode_nat <- nuts_u_to_nat_vec(r_mode_u, rnd_vars, transforms)

  H_base <- tryCatch(obj$env$spHess(full_mean, random = TRUE), error = function(e) NULL)
  L_base <- if (!is.null(H_base)) {
    tryCatch(Matrix::Cholesky(H_base, LDL = FALSE), error = function(e) NULL)
  } else {
    NULL
  }

  # Subsample evenly spaced outer draws for conditional world draws (up to max_worlds)
  n_w <- min(as.integer(max_worlds), n_draws)
  worlds_idx <- unique(as.integer(round(seq(1, n_draws, length.out = n_w))))
  n_w <- length(worlds_idx)

  r_u_draws <- matrix(NA_real_, nrow = n_w, ncol = n_r)
  per_world_chol <- (n_r <= 200L)

  for (w in seq_len(n_w)) {
    u_w <- u_outer_draws[worlds_idx[w], ]
    ok_fn <- tryCatch({
      obj$fn(u_w)
      TRUE
    }, error = function(e) FALSE)
    if (ok_fn) {
      full_w <- as.numeric(obj$env$last.par)
      r_mu_w <- full_w[rnd_idx]
    } else {
      full_w <- full_mean
      r_mu_w <- r_mode_u
    }

    L_w <- L_base
    if (per_world_chol && ok_fn) {
      H_w <- tryCatch(obj$env$spHess(full_w, random = TRUE), error = function(e) NULL)
      if (!is.null(H_w)) {
        L_try <- tryCatch(Matrix::Cholesky(H_w, LDL = FALSE), error = function(e) NULL)
        if (!is.null(L_try)) L_w <- L_try
      }
    }

    if (!is.null(L_w)) {
      z <- stats::rnorm(n_r)
      eps <- as.numeric(Matrix::solve(L_w, Matrix::solve(L_w, z, system = "Lt"), system = "Pt"))
      r_u_draws[w, ] <- r_mu_w + eps
    } else {
      r_u_draws[w, ] <- r_mu_w
    }
  }

  r_nat_draws <- nuts_u_mat_to_nat_mat(r_u_draws, rnd_vars, transforms)

  # Build per-variable summary data frames (for fit_scores() / predict(type = v))
  random_summary <- list()
  off_n <- 0L
  for (v in rnd_vars) {
    tr <- transforms[[v]]
    n_len <- length(tr$nat_names)
    cols <- off_n + seq_len(n_len)
    sub_mat <- r_nat_draws[, cols, drop = FALSE]
    random_summary[[v]] <- data.frame(
      mean = colMeans(sub_mat),
      sd = apply(sub_mat, 2L, stats::sd),
      mode = r_mode_nat[cols],
      row.names = tr$nat_names
    )
    off_n <- off_n + n_len
  }

  list(
    worlds_idx = worlds_idx,
    random_draws = r_nat_draws,
    random_summary = random_summary
  )
}

# Build user-provided start list on unconstrained scale
nuts_build_start_inits <- function(start, vars, transforms, chains) {
  if (!is.list(start) || is.null(names(start))) {
    stop("nuts(): `start` must be a named list of natural-scale parameter values", call. = FALSE)
  }
  u0 <- unlist(lapply(vars, function(v) {
    tr <- transforms[[v]]
    if (v %in% names(start)) tr$forward(start[[v]]) else numeric(tr$u_len)
  }), use.names = FALSE)
  if (length(u0) == 1L) {
    # Stan requires array-wrapped scalar or "random" when d == 1
    return("random")
  }
  rep(list(as.numeric(u0)), chains)
}

#' @exportS3Method jaba.graph::fit_graph
fit_graph.jaba_method_nuts_tmb <- function(method, g) {
  a <- method$args

  # Enforce cores = 1L (RTMB TMBad external pointers are not fork-safe)
  if (isTRUE(a$cores > 1L)) {
    warning("jaba.nuts: cores > 1 is not supported for RTMB TMBad external pointers; forcing cores = 1.",
            call. = FALSE)
  }

  t0 <- proc.time()[["elapsed"]]
  comp <- nuts_compile_graph(g, laplace = isTRUE(a$laplace), random = a$random)
  t_compile <- proc.time()[["elapsed"]] - t0

  # Nest Stan HMC control options cleanly inside stan_args$control
  stan_control <- if (is.list(a$control)) a$control else list()
  hmc_keys <- c("adapt_delta", "max_treedepth", "stepsize", "stepsize_jitter", "metric")
  if (!is.null(a$adapt_delta)) stan_control$adapt_delta <- a$adapt_delta
  if (!is.null(a$max_treedepth)) stan_control$max_treedepth <- as.integer(a$max_treedepth)

  hmc_control <- stan_control[intersect(names(stan_control), hmc_keys)]
  extra_stan <- stan_control[setdiff(names(stan_control), hmc_keys)]
  # Remove forbidden flat overrides if user passed cores/laplace in extra control
  extra_stan[c("cores", "laplace", "iter", "warmup", "chains", "seed")] <- NULL

  init_arg <- if (!is.null(a$start)) {
    nuts_build_start_inits(a$start, comp$outer_vars, comp$transforms, a$chains)
  } else {
    a$init %||% "random"
  }

  stan_args <- c(
    list(
      obj = comp$obj,
      chains = a$chains,
      iter = as.integer(a$draws + a$warmup),
      warmup = a$warmup,
      cores = 1L,
      laplace = isTRUE(a$laplace),
      init = init_arg,
      refresh = a$refresh
    ),
    if (!is.null(a$seed)) list(seed = a$seed),
    if (length(hmc_control) > 0L) list(control = hmc_control),
    extra_stan
  )

  t1 <- proc.time()[["elapsed"]]
  stanfit <- do.call(tmbstan::tmbstan, stan_args)
  t_sample <- proc.time()[["elapsed"]] - t1

  # Extract unconstrained draws preserving chain structure: [iter, chain, par]
  raw_arr <- rstan::extract(stanfit, permuted = FALSE, inc_warmup = FALSE)
  p_u <- sum(comp$outer_par_lens)
  n_iter_keep <- dim(raw_arr)[1L]
  n_chains <- dim(raw_arr)[2L]
  u_arr <- raw_arr[, , seq_len(p_u), drop = FALSE]

  # Flatten across chains (chain-major order: chain 1, chain 2, ...)
  u_mat <- matrix(NA_real_, nrow = n_iter_keep * n_chains, ncol = p_u)
  for (ch in seq_len(n_chains)) {
    rows <- (ch - 1L) * n_iter_keep + seq_len(n_iter_keep)
    u_mat[rows, ] <- u_arr[, ch, , drop = TRUE]
  }

  # Transform unconstrained draws -> natural scale
  nat_draws <- nuts_u_mat_to_nat_mat(u_mat, comp$outer_vars, comp$transforms)
  nat_names <- colnames(nat_draws)
  n_nat <- ncol(nat_draws)

  # Automatic multi-chain symmetry alignment (label-switching, sign-flipping, Procrustes)
  align_info <- NULL
  if (isTRUE(a$align) && n_nat > 0L) {
    lp_vec <- NULL
    par_dimnames <- dimnames(raw_arr)[[3L]]
    if (!is.null(par_dimnames) && "lp__" %in% par_dimnames) {
      lp_mat <- raw_arr[, , "lp__", drop = TRUE]
      lp_vec <- if (is.matrix(lp_mat)) as.numeric(lp_mat) else as.numeric(lp_mat)
    }
    aligned <- jaba.graph::align_draws(g, nat_draws, chains = n_chains, log_post = lp_vec)
    align_info <- attr(aligned, "alignment")
    attr(aligned, "alignment") <- NULL
    nat_draws <- aligned
    nat_names <- colnames(nat_draws)
  }

  # Reshape natural draws back to [iter, chain, par] for exact Rhat / bulk ESS / tail ESS
  nat_arr <- array(NA_real_, dim = c(n_iter_keep, n_chains, n_nat),
                   dimnames = list(NULL, NULL, nat_names))
  for (ch in seq_len(n_chains)) {
    rows <- (ch - 1L) * n_iter_keep + seq_len(n_iter_keep)
    nat_arr[, ch, ] <- nat_draws[rows, , drop = FALSE]
  }

  conv <- nuts_convergence_stats(nat_arr)
  max_td <- as.integer(hmc_control$max_treedepth %||% 10L)
  sdiag <- nuts_extract_sampler_diag(stanfit, max_td = max_td)

  est <- colMeans(nat_draws)
  sds <- apply(nat_draws, 2L, stats::sd)
  qs <- apply(nat_draws, 2L, stats::quantile, probs = c(0.025, 0.5, 0.975), names = FALSE, na.rm = TRUE)
  if (n_nat == 1L) qs <- matrix(qs, nrow = 3L, ncol = 1L)

  summary_tab <- data.frame(
    par = nat_names,
    mean = unname(est),
    sd = unname(sds),
    q025 = unname(qs[1L, ]),
    q500 = unname(qs[2L, ]),
    q975 = unname(qs[3L, ]),
    rhat = conv$rhat,
    ess_bulk = conv$ess_bulk,
    ess_tail = conv$ess_tail,
    row.names = NULL
  )

  # Include fixed-only continuous nodes (u_len == 0) in par_shapes for full world reconstruction
  fixed_only_vars <- setdiff(comp$cont_unknowns, c(comp$outer_vars, comp$random_vars))
  fixed_only_vals <- lapply(stats::setNames(fixed_only_vars, fixed_only_vars), function(v) {
    comp$transforms[[v]]$backward(numeric(0))$x
  })

  # Laplace conditional recovery for marginalized random effects
  # Must use ALIGNED outer draws when align = TRUE so random effects match aligned outer parameters!
  laplace_rec <- if (isTRUE(a$laplace)) {
    u_for_laplace <- if (isTRUE(a$align) && n_nat > 0L) {
      nuts_nat_mat_to_u_mat(nat_draws, comp$outer_vars, comp$transforms)
    } else {
      u_mat
    }
    nuts_recover_laplace_random(comp, u_for_laplace, max_worlds = 400L)
  } else {
    NULL
  }

  diagnostics <- list(
    divergent = sdiag$divergent,
    max_treedepth_hits = sdiag$max_treedepth_hits,
    ebfmi = sdiag$ebfmi,
    mean_accept_stat = sdiag$mean_accept_stat,
    max_rhat = if (all(is.na(conv$rhat))) NA_real_ else max(conv$rhat, na.rm = TRUE),
    min_ess_bulk = if (all(is.na(conv$ess_bulk))) NA_real_ else min(conv$ess_bulk, na.rm = TRUE),
    min_ess_tail = if (all(is.na(conv$ess_tail))) NA_real_ else min(conv$ess_tail, na.rm = TRUE),
    rhat = stats::setNames(conv$rhat, nat_names),
    ess_bulk = stats::setNames(conv$ess_bulk, nat_names),
    ess_tail = stats::setNames(conv$ess_tail, nat_names),
    compile_sec = t_compile,
    sample_sec = t_sample,
    chains = n_chains,
    draws_per_chain = n_iter_keep,
    warmup = a$warmup,
    laplace = isTRUE(a$laplace),
    random_vars = comp$random_vars
  )

  vcov_mat <- if (n_nat >= 1L) stats::cov(nat_draws) else matrix(numeric(0), 0L, 0L)
  dimnames(vcov_mat) <- list(nat_names, nat_names)

  structure(
    list(
      method = if (isTRUE(a$laplace)) "nuts (laplace = TRUE)" else "nuts (laplace = FALSE)",
      laplace = isTRUE(a$laplace),
      random_vars = comp$random_vars,
      outer_vars = comp$outer_vars,
      disc_latents = comp$disc_latents,
      estimate = est,
      sd = sds,
      vcov = vcov_mat,
      draws = nat_draws,
      draws_array = nat_arr,
      summary = summary_tab,
      diagnostics = diagnostics,
      stanfit = stanfit,
      obj = comp$obj,
      par_shapes = comp$node_dims,
      fixed_only_vals = fixed_only_vals,
      random_summary = if (!is.null(laplace_rec)) laplace_rec$random_summary else NULL,
      random_draws = if (!is.null(laplace_rec)) laplace_rec$random_draws else NULL,
      worlds_idx = if (!is.null(laplace_rec)) laplace_rec$worlds_idx else NULL,
      alignment = align_info,
      converged = (sdiag$divergent == 0L) && (is.na(diagnostics$max_rhat) || diagnostics$max_rhat < 1.05)
    ),
    class = "jaba_nuts_fit"
  )
}
