# Direct jaba_graph -> RTMB::MakeADFun() compiler for jaba.nuts

# Infer the vector/matrix dimension K of a multivariate node from its arguments
nuts_infer_mv_k <- function(nd, static_env, node_dims) {
  dim_of_expr <- function(e) {
    if (is.null(e)) return(NULL)
    if (is.name(e)) {
      nm <- as.character(e)
      if (nm %in% names(node_dims)) return(node_dims[[nm]])
    }
    val <- tryCatch(eval(e, envir = static_env), error = function(err) NULL)
    if (is.null(val)) return(NULL)
    as.integer(dim(val) %||% length(val))
  }
  dist <- nd$dist
  if (dist == "multi_normal") {
    for (anm in c("mu", "sd")) {
      d <- dim_of_expr(nd$args[[anm]])
      if (!is.null(d)) return(utils::tail(d, 1L))
    }
    for (anm in c("cov", "prec", "corr")) {
      d <- dim_of_expr(nd$args[[anm]])
      if (!is.null(d)) return(if (length(d) >= 2L) d[1L] else as.integer(round(sqrt(prod(d)))))
    }
  } else if (dist == "dirichlet") {
    d <- dim_of_expr(nd$args$alpha)
    if (!is.null(d)) return(utils::tail(d, 1L))
  } else if (dist %in% c("wishart", "inv_wishart")) {
    d <- dim_of_expr(nd$args$Sigma)
    if (!is.null(d)) return(if (length(d) >= 2L) d[1L] else as.integer(round(sqrt(prod(d)))))
  }
  stop(sprintf("jaba.nuts: could not determine dimension K for `%s` (%s)", nd$name, dist), call. = FALSE)
}

# Evaluate a static numeric expression if it does not depend on unknown nodes
nuts_eval_static <- function(expr, static_env, unknown_names) {
  if (is.null(expr)) return(NULL)
  if (any(all.vars(expr) %in% unknown_names)) return(NULL)
  val <- tryCatch(eval(expr, envir = static_env), error = function(e) NULL)
  if (is.numeric(val)) as.numeric(val) else NULL
}

# Subset an evaluated argument to observed non-NA rows when y has missing values
nuts_subset_obs <- function(val, obs_ok, n_all) {
  if (is.null(val)) return(NULL)
  d <- dim(val)
  if (!is.null(d) && length(d) == 2L && d[1L] == n_all) {
    return(val[obs_ok, , drop = FALSE])
  }
  if (is.null(d) && length(val) == n_all) {
    return(val[obs_ok])
  }
  val
}

# Resolve dim_expr to integer vector (handling coords names and named vectors)
nuts_eval_dim_expr <- function(dim_expr, g, static_env) {
  if (is.null(dim_expr)) return(NULL)
  dval <- tryCatch(eval(dim_expr, envir = static_env), error = function(e) NULL)
  if (is.character(dval) && !is.null(g$coords) && all(dval %in% names(g$coords))) {
    return(vapply(dval, function(cn) as.integer(length(g$coords[[cn]])), integer(1), USE.NAMES = FALSE))
  }
  if (is.numeric(dval)) return(as.integer(dval))
  NULL
}

# Extract symbol names appearing unsubscripted (outside `[...]`) in an R expression
nuts_bare_vars <- function(expr) {
  out <- character(0)
  walk <- function(e) {
    if (is.name(e)) {
      nm <- as.character(e)
      if (nzchar(nm)) out <<- c(out, nm)
      return(invisible(NULL))
    }
    if (!is.call(e)) return(invisible(NULL))
    fn <- e[[1L]]
    if (is.name(fn) && identical(as.character(fn), "[")) {
      return(invisible(NULL))
    }
    args <- as.list(e)[-1L]
    for (a in args) {
      if (!missing(a)) walk(a)
    }
  }
  walk(expr)
  unique(out)
}

# Replace the totals sum(v), mean(v), ... by their values, so that they stay totals when v is read one column at a time
nuts_fold_totals <- function(e, env) {
  fn <- nuts_call_name(e)
  if (fn %in% nuts_reducers) return(eval(e, envir = env))
  if (is.call(e) && fn != "[") for (j in seq_along(e)[-1L]) e[[j]] <- nuts_fold_totals(e[[j]], env)
  e
}

# Analyze whether an expression needs column-wise broadcasting against a (n_u, K) layout
nuts_analyze_col_broadcast <- function(expr, probe_env, n_u, K_known = NULL) {
  expr <- nuts_fold_totals(expr, probe_env)
  bvars <- nuts_bare_vars(expr)
  col_vars <- character(0)
  mat_vars <- character(0)

  if (!is.null(K_known)) {
    for (bv in bvars) {
      if (!exists(bv, envir = probe_env, inherits = TRUE)) next
      val <- get(bv, envir = probe_env, inherits = TRUE)
      if (!is.numeric(val)) next
      d <- dim(val)
      if (!is.null(d) && length(d) == 2L && d[1L] == n_u && d[2L] == K_known) {
        mat_vars <- c(mat_vars, bv)
      } else if (is.null(d) && length(val) == K_known && (K_known != n_u)) {
        col_vars <- c(col_vars, bv)
      }
    }
    return(list(K = as.integer(K_known), col_vars = col_vars, mat_vars = mat_vars,
                use_broadcast = (length(col_vars) > 0L || length(mat_vars) > 0L)))
  }

  # Unknown K (e.g., 1D categorical p = / logit =): check for bare category-axis vectors in a call
  if (is.call(expr) && length(bvars) > 0L) {
    cand_vars <- character(0)
    cand_lens <- integer(0)
    for (bv in bvars) {
      if (!exists(bv, envir = probe_env, inherits = TRUE)) next
      val <- get(bv, envir = probe_env, inherits = TRUE)
      if (!is.numeric(val)) next
      d <- dim(val)
      if (is.null(d) && length(val) > 1L && length(val) != n_u) {
        cand_vars <- c(cand_vars, bv)
        cand_lens <- c(cand_lens, length(val))
      }
    }
    if (length(cand_vars) > 0L && length(unique(cand_lens)) == 1L && cand_lens[1L] >= 2L) {
      K_c <- as.integer(cand_lens[1L])
      for (bv in bvars) {
        if (!exists(bv, envir = probe_env, inherits = TRUE)) next
        val <- get(bv, envir = probe_env, inherits = TRUE)
        d <- dim(val)
        if (!is.null(d) && length(d) == 2L && d[1L] == n_u && d[2L] == K_c) {
          mat_vars <- c(mat_vars, bv)
        }
      }
      e1 <- new.env(parent = probe_env)
      for (cv in cand_vars) assign(cv, get(cv, envir = probe_env, inherits = TRUE)[1L], envir = e1)
      for (mv in mat_vars) assign(mv, get(mv, envir = probe_env, inherits = TRUE)[, 1L], envir = e1)
      v1 <- tryCatch(eval(expr, envir = e1), error = function(e) NULL)
      if (!is.null(v1) && is.numeric(v1) && length(v1) %in% c(1L, n_u)) {
        return(list(K = K_c, col_vars = cand_vars, mat_vars = mat_vars, use_broadcast = TRUE))
      }
    }
  }

  # Direct evaluation in probe_env (covers 1D simplex vectors, matrix slices like wl[h[school], ], cbind, etc.)
  val_c <- tryCatch(eval(expr, envir = probe_env), error = function(e) NULL)
  K_c <- NULL
  if (!is.null(val_c) && is.numeric(val_c)) {
    d_c <- dim(val_c)
    K_c <- if (!is.null(d_c) && length(d_c) >= 2L) as.integer(utils::tail(d_c, 1L)) else as.integer(length(val_c))
  }
  list(K = K_c, col_vars = character(0), mat_vars = character(0), use_broadcast = FALSE)
}

# Evaluate a column-broadcast expression for a single column k in 1..K (AD-safe)
nuts_eval_col_arg <- function(expr, env, k, col_vars, mat_vars) {
  if (length(col_vars) > 0L || length(mat_vars) > 0L) {
    expr <- nuts_fold_totals(expr, env)
    e_k <- new.env(parent = env)
    for (cv in col_vars) assign(cv, get(cv, envir = env, inherits = TRUE)[k], envir = e_k)
    for (mv in mat_vars) assign(mv, get(mv, envir = env, inherits = TRUE)[, k], envir = e_k)
    return(eval(expr, envir = e_k))
  }
  val <- eval(expr, envir = env)
  d <- dim(val)
  if (!is.null(d) && length(d) == 2L) return(val[, k])
  val
}

# Evaluate a categorical p=/logit= expression, applying column broadcasting if needed (AD-safe)
nuts_eval_cat_arg <- function(expr, env, n_u, bc_info) {
  c <- RTMB::ADoverload("c")
  if (!isTRUE(bc_info$use_broadcast)) {
    return(eval(expr, envir = env))
  }
  K_c <- bc_info$K
  cols <- lapply(seq_len(K_c), function(k) {
    nuts_bcast(nuts_eval_col_arg(expr, env, k, bc_info$col_vars, bc_info$mat_vars), n_u)
  })
  all_v <- do.call(c, cols)
  if (inherits(all_v, "advector")) RTMB::matrix(all_v, n_u, K_c) else matrix(all_v, n_u, K_c)
}

# Find nodes whose value or log-density directly depends on discrete latent `source_var`.
# Propagates transitively through deterministic nodes (`<-`) and other discrete latents,
# and STOPS at continuous stochastic and observed nodes (whose values are fixed on the tape).
nuts_disc_downstream <- function(nodes, topo, source_var, disc_latents) {
  propagators <- source_var
  affected <- character(0)
  for (v in topo) {
    if (identical(v, source_var)) next
    reads_v <- unique(vapply(nodes[[v]]$reads %||% list(), function(r) r$var, character(1)))
    if (any(reads_v %in% propagators)) {
      affected <- c(affected, v)
      if (identical(nodes[[v]]$op, "<-") || (v %in% disc_latents)) {
        propagators <- c(propagators, v)
      }
    }
  }
  affected
}

# Find the index column mapping rows of target node `ov` to units of discrete latent `z`
nuts_find_unit_index <- function(g, z_name, ov_name, n_u, n_ov, data_norm) {
  nodes <- g$nodes
  # BFS upstream from ov_name through deterministic nodes to find how z_name is read
  queue <- ov_name
  visited <- character(0)
  found_col <- NULL
  while (length(queue) > 0L) {
    cur <- queue[1L]
    queue <- queue[-1L]
    if (cur %in% visited) next
    visited <- c(visited, cur)
    nd <- nodes[[cur]]
    for (rd in nd$reads %||% list()) {
      if (identical(rd$var, z_name)) {
        if (length(rd$cols) >= 1L) {
          found_col <- unname(rd$cols[1L])
          break
        }
      } else if (rd$var %in% names(nodes) && identical(nodes[[rd$var]]$op, "<-")) {
        queue <- c(queue, rd$var)
      }
    }
    if (!is.null(found_col)) break
  }

  if (!is.null(found_col) && found_col %in% names(data_norm)) {
    u_idx <- as.integer(data_norm[[found_col]])
    if (length(u_idx) == n_ov) return(u_idx)
  }
  if (n_u == 1L) return(rep.int(1L, n_ov))
  if (n_ov == n_u) return(seq_len(n_u))
  stop(sprintf(
    "jaba.nuts: cannot map observations of `%s` (length %d) to discrete latent `%s` (length %d)",
    ov_name, n_ov, z_name, n_u
  ), call. = FALSE)
}

# Compile a jaba_graph into an RTMB::MakeADFun objective and metadata bundle
nuts_compile_graph <- function(g, laplace = FALSE, random = NULL) {
  if (!inherits(g, "jaba_graph")) {
    stop("jaba.nuts: expected a `jaba_graph` object from jaba.graph::jaba_graph()", call. = FALSE)
  }

  data_norm <- nuts_normalize_data(g)
  decl <- jaba.graph::ir_compile_decls(g)
  nodes <- g$nodes
  topo <- nuts_topo_order(nodes)
  int_vars <- jaba.graph::graph_with(g, "integrate_out")

  # Classify nodes
  determ_vars <- character(0)
  obs_vars <- character(0)
  disc_latents <- character(0)
  cont_unknowns <- character(0)

  for (v in topo) {
    nd <- nodes[[v]]
    if (identical(nd$op, "<-")) {
      determ_vars <- c(determ_vars, v)
    } else if (isTRUE(nd$observed) || (v %in% names(data_norm))) {
      obs_vars <- c(obs_vars, v)
    } else if (isTRUE(nd$dist %in% nuts_discrete_dists)) {
      disc_latents <- c(disc_latents, v)
    } else {
      cont_unknowns <- c(cont_unknowns, v)
    }
  }

  # Validate discrete latents
  unmarg_disc <- setdiff(disc_latents, int_vars)
  if (length(unmarg_disc) > 0L) {
    stop(sprintf("jaba.nuts: discrete latent `%s` must be marginalized via integrate_out(%s)",
                 unmarg_disc[1L], unmarg_disc[1L]), call. = FALSE)
  }

  # Resolve random variables for laplace = TRUE
  random_vars <- character(0)
  if (isTRUE(laplace)) {
    if (!is.null(random)) {
      if (!is.character(random) || length(random) == 0L || anyNA(random)) {
        stop("jaba.nuts: `random` must be a non-empty character vector of continuous parameter names",
             call. = FALSE)
      }
      bad <- setdiff(random, cont_unknowns)
      if (length(bad) > 0L) {
        stop(sprintf("jaba.nuts: `random` variable `%s` is not a continuous unknown parameter of this graph",
                     bad[1L]), call. = FALSE)
      }
      random_vars <- unique(random)
    } else {
      random_vars <- intersect(int_vars, cont_unknowns)
    }
    if (length(random_vars) == 0L) {
      stop("jaba.nuts: laplace = TRUE requires at least one continuous random effect (via integrate_out() or random = ...)",
           call. = FALSE)
    }
  } else if (!is.null(random)) {
    warning("jaba.nuts: `random` is ignored when laplace = FALSE", call. = FALSE)
  }

  static_env <- nuts_make_eval_env(data_norm, g$model$env)
  all_unknowns <- c(cont_unknowns, disc_latents)

  # Resolve exact node shapes & peel modifiers in topological order
  node_dims <- list()
  node_peeled <- list()
  transforms <- list()
  par_init <- list()
  fixed_info <- list()

  # Every node as numbers in its shape: the graph rewrites and the discrete plans read sizes from here
  probe_env <- new.env(parent = static_env)
  rewrite <- function(e) nuts_rewrite_rows(e, probe_env)
  bounds <- c("lower_expr", "upper_expr")
  axes <- list()

  for (v in topo) {
    nd <- nodes[[v]]
    peeled <- if (identical(nd$op, "~")) nuts_peel_node_rhs(nd$rhs, nd$dist) else NULL
    if (is.null(peeled)) {
      nd$rhs <- rewrite(nd$rhs)
    } else {
      nd$args <- lapply(nd$args, rewrite)
      peeled[bounds] <- lapply(peeled[bounds], rewrite)
      if (!is.null(peeled$censor)) peeled$censor <- lapply(peeled$censor, rewrite)
    }
    if (!identical(nd, nodes[[v]])) {
      # jaba.graph's own check of what a row may contain (sizes, whole-vector functions, sum(a[row]))
      jaba.graph::dsl_translate(jaba.graph::graph_marked_model(g), g$data, coords = g$coords, strict = FALSE)
      nodes[[v]] <- nd
    }
    node_peeled[[v]] <- peeled
    if (!is.null(peeled)) {
      if (!is.null(peeled$tie)) {
        stop(sprintf("jaba.nuts: tie() modifier on `%s` is not supported", v), call. = FALSE)
      }
      if (isTRUE(peeled$cut)) {
        stop(sprintf("jaba.nuts: cut() modifier on `%s` is not supported", v), call. = FALSE)
      }
    }

    if (v %in% obs_vars) {
      val <- data_norm[[v]]
      node_dims[[v]] <- as.integer(dim(val) %||% length(val))
      next
    }
    if (v %in% determ_vars) {
      node_dims[[v]] <- as.integer(decl$dims[[v]] %||% 1L)
      val_d <- tryCatch(eval(nd$rhs, envir = probe_env), error = function(e) NULL)
      if (!is.null(val_d)) assign(v, val_d, envir = probe_env)
      next
    }
    if (v %in% disc_latents) {
      dm <- decl$dims[[v]]
      if (is.null(dm) || anyNA(dm)) dm <- nuts_eval_dim_expr(nd$dim_expr, g, static_env) %||% 1L
      node_dims[[v]] <- as.integer(dm)
      assign(v, if (length(dm) >= 2L) array(1L, dim = dm) else rep.int(1L, dm[1L]), envir = probe_env)
      next
    }

    # Continuous unknown stochastic node
    dist <- nd$dist
    dm <- decl$dims[[v]]
    if (is.null(dm) || anyNA(dm)) dm <- nuts_eval_dim_expr(nd$dim_expr, g, static_env)

    if (identical(dist, "lkj_corr")) {
      K <- if (!is.null(dm) && length(dm) == 2L && dm[1L] == dm[2L]) dm[1L] else as.integer(prod(dm %||% 2L))
      dims <- c(K, K)
    } else if (dist %in% c("wishart", "inv_wishart")) {
      K <- nuts_infer_mv_k(nd, static_env, node_dims)
      dims <- c(K, K)
    } else if (identical(dist, "multi_normal")) {
      K <- nuts_infer_mv_k(nd, static_env, node_dims)
      if (is.null(nd$dim_expr)) {
        dims <- as.integer(K)
      } else {
        d_raw <- nuts_eval_dim_expr(nd$dim_expr, g, static_env)
        if (length(d_raw) == 2L && d_raw[2L] == K) dims <- as.integer(d_raw)
        else dims <- c(as.integer(d_raw), as.integer(K))
      }
    } else if (identical(dist, "dirichlet")) {
      K <- nuts_infer_mv_k(nd, static_env, node_dims)
      if (is.null(nd$dim_expr)) {
        dims <- as.integer(K)
      } else {
        d_raw <- nuts_eval_dim_expr(nd$dim_expr, g, static_env)
        dims <- c(as.integer(d_raw), as.integer(K))
      }
    } else {
      dims <- as.integer(dm %||% 1L)
    }
    node_dims[[v]] <- dims
    axes[[v]] <- if (!is.null(nd$dim_expr)) names(eval(nd$dim_expr, envir = static_env))
    if (length(dims) > 1L && !dist %in% nuts_array_dists) {
      align <- function(e) nuts_align_axes(e, probe_env, v, dims, axes)
      nd$args <- lapply(nd$args, align)
      peeled[bounds] <- lapply(peeled[bounds], align)
      nodes[[v]] <- nd
      node_peeled[[v]] <- peeled
    }

    # Bounds (uniform parameters vs truncation lower/upper)
    lo_expr <- if (identical(dist, "uniform")) nd$args$lower else peeled$lower_expr
    hi_expr <- if (identical(dist, "uniform")) nd$args$upper else peeled$upper_expr
    lo_static <- nuts_eval_static(lo_expr, static_env, all_unknowns)
    hi_static <- nuts_eval_static(hi_expr, static_env, all_unknowns)
    if (!is.null(lo_expr) && is.null(lo_static)) {
      stop(sprintf("jaba.nuts: dynamic or non-static lower bound `%s` on `%s` is not supported",
                   deparse1(lo_expr), v), call. = FALSE)
    }
    if (!is.null(hi_expr) && is.null(hi_static)) {
      stop(sprintf("jaba.nuts: dynamic or non-static upper bound `%s` on `%s` is not supported",
                   deparse1(hi_expr), v), call. = FALSE)
    }

    # Ordered modifier
    ord_axis <- NULL
    if (!is.null(peeled$ordered)) {
      ord_axis <- if (is.null(peeled$ordered$axis_expr)) {
        "default"
      } else {
        as.integer(eval(peeled$ordered$axis_expr, envir = static_env))
      }
    }

    # fix() modifier
    fix_vals <- NULL
    fix_as_data <- FALSE
    if (!is.null(peeled$fix)) {
      fix_vals <- eval(peeled$fix$values_expr, envir = static_env)
      fix_as_data <- isTRUE(peeled$fix$as_data)
    }
    fixed_info[[v]] <- list(has_fix = !is.null(fix_vals), as_data = fix_as_data)

    tr <- nuts_build_transform(
      name = v, dims = dims, dist = dist,
      lower = lo_static, upper = hi_static,
      ordered_axis = ord_axis, fix_vals = fix_vals
    )
    transforms[[v]] <- tr
    assign(v, tr$backward(numeric(tr$u_len))$x, envir = probe_env)
    if (tr$u_len > 0L) {
      par_init[[v]] <- numeric(tr$u_len)
    } else if (fixed_info[[v]]$has_fix && !fix_as_data) {
      # Graph rewrite: a fully fixed node is a constant; its prior term and the edges into it leave the graph
      nodes[[v]][c("dist", "args", "reads")] <- list("flat", list(), list())
      node_peeled[[v]][c("lower_expr", "upper_expr")] <- NULL
    }
  }

  if (length(par_init) == 0L) {
    stop("jaba.nuts: model has no free continuous parameters to sample", call. = FALSE)
  }

  # Keep only random_vars that actually have free unconstrained parameters
  random_vars <- intersect(random_vars, names(par_init))
  outer_vars <- setdiff(names(par_init), random_vars)
  if (isTRUE(laplace) && length(outer_vars) == 0L) {
    stop("jaba.nuts: laplace = TRUE leaves no outer parameters to sample with NUTS; use laplace = FALSE or integrate out fewer variables",
         call. = FALSE)
  }

  # Precompute missing-value and censoring masks for observed nodes
  obs_masks <- list()
  censor_masks <- list()
  for (v in obs_vars) {
    y_raw <- data_norm[[v]]
    if (anyNA(y_raw)) {
      ok <- which(!is.na(y_raw))
      obs_masks[[v]] <- list(has_na = TRUE, ok = ok, n_all = length(y_raw), y_obs = y_raw[ok])
    } else {
      obs_masks[[v]] <- list(has_na = FALSE, ok = seq_along(y_raw), n_all = length(y_raw), y_obs = y_raw)
    }
    peeled_v <- node_peeled[[v]]
    if (!is.null(peeled_v$censor)) {
      om <- obs_masks[[v]]
      y_o <- as.numeric(om$y_obs)
      n_all <- om$n_all
      lo_raw <- if (!is.null(peeled_v$censor$lower_expr)) {
        as.numeric(eval(peeled_v$censor$lower_expr, envir = static_env))
      } else {
        -Inf
      }
      hi_raw <- if (!is.null(peeled_v$censor$upper_expr)) {
        as.numeric(eval(peeled_v$censor$upper_expr, envir = static_env))
      } else {
        Inf
      }
      lo_vec <- rep_len(lo_raw, n_all)[om$ok]
      hi_vec <- rep_len(hi_raw, n_all)[om$ok]
      if (any(lo_vec >= hi_vec)) {
        stop(sprintf("jaba.nuts: censor() for `%s` requires lower < upper", v), call. = FALSE)
      }
      censor_masks[[v]] <- list(
        lo = lo_vec,
        hi = hi_vec,
        idx_lo = which(y_o <= lo_vec),
        idx_hi = which(y_o >= hi_vec),
        idx_unc = which(y_o > lo_vec & y_o < hi_vec),
        n_obs = length(y_o)
      )
    }
  }

  # Precompute discrete marginalization plans with sparse aggregation matrices S_ov
  disc_plans <- list()
  disc_covered <- character(0)

  if (length(disc_latents) > 0L) {
    # Helper to build metadata for a single discrete latent node z
    build_z_info <- function(z) {
      nd_z <- nodes[[z]]
      dm_z <- as.integer(node_dims[[z]])
      if (length(dm_z) > 2L) {
        stop(sprintf("jaba.nuts: discrete latent `%s` with >2 dimensions is not supported", z),
             call. = FALSE)
      }
      is_2d <- (length(dm_z) == 2L && dm_z[2L] > 1L)
      n_u <- if (is_2d) dm_z[1L] else as.integer(prod(dm_z))

      if (nd_z$dist %in% c("bernoulli", "bern")) {
        if (is_2d) {
          K_cols <- dm_z[2L]
          if (K_cols > 12L) {
            stop(sprintf("jaba.nuts: 2D binary discrete latent `%s` has K = %d columns (2^%d states exceeds limit)",
                         z, K_cols, K_cols), call. = FALSE)
          }
          state_mat <- as.matrix(expand.grid(rep(list(c(0L, 1L)), K_cols), KEEP.OUT.ATTRS = FALSE))
          arg_bc <- lapply(nd_z$args, function(ae) {
            nuts_analyze_col_broadcast(ae, probe_env, n_u = n_u, K_known = K_cols)
          })
          return(list(
            name = z, dist = nd_z$dist, n_u = n_u, is_2d = TRUE, K_cols = K_cols,
            n_states = nrow(state_mat), state_mat = state_mat, arg_bc = arg_bc
          ))
        }
        return(list(
          name = z, dist = nd_z$dist, n_u = n_u, is_2d = FALSE, K_cols = 1L,
          n_states = 2L, states = c(0L, 1L), arg_bc = NULL
        ))
      }

      if (nd_z$dist %in% c("categorical", "cat")) {
        if (is_2d) {
          stop(sprintf("jaba.nuts: 2D categorical discrete latent `%s` is not supported", z),
               call. = FALSE)
        }
        arg_nm <- if (!is.null(nd_z$args$p)) "p" else "logit"
        prob_e <- nd_z$args[[arg_nm]]
        bc_info <- nuts_analyze_col_broadcast(prob_e, probe_env, n_u = n_u, K_known = NULL)
        K_c <- bc_info$K
        if (is.null(K_c) || is.na(K_c) || K_c < 2L) {
          stop(sprintf("jaba.nuts: could not determine number of categories for discrete latent `%s`", z),
               call. = FALSE)
        }
        return(list(
          name = z, dist = nd_z$dist, n_u = n_u, is_2d = FALSE, K_cols = 1L,
          n_states = as.integer(K_c), states = seq_len(as.integer(K_c)),
          cat_arg_nm = arg_nm, cat_bc = bc_info
        ))
      }

      stop(sprintf("jaba.nuts: discrete marginalization of `%s` (%s) is not supported; use categorical() or bernoulli()",
                   z, nd_z$dist), call. = FALSE)
    }

    # Helper to compute expected log-density row count of stochastic node `ov`
    stoch_row_count <- function(ov) {
      dm <- as.integer(node_dims[[ov]])
      if (identical(nodes[[ov]]$dist, "multi_normal") && length(dm) == 2L) return(dm[1L])
      as.integer(prod(dm))
    }

    # Helper to build sparse aggregation matrices S_ov for a list of stochastic nodes
    build_S_list <- function(z_ref, dep_stoch, n_u) {
      S_list <- list()
      for (ov in dep_stoch) {
        n_ov_all <- stoch_row_count(ov)
        u_idx <- nuts_find_unit_index(g, z_ref, ov, n_u, n_ov_all, data_norm)
        if (ov %in% obs_vars && obs_masks[[ov]]$has_na) {
          u_idx <- u_idx[obs_masks[[ov]]$ok]
        }
        S_list[[ov]] <- Matrix::sparseMatrix(
          i = u_idx, j = seq_along(u_idx), x = 1,
          dims = c(n_u, length(u_idx))
        )
      }
      S_list
    }

    # Map each discrete latent to its Markov-blanket downstream nodes
    down_map <- lapply(stats::setNames(disc_latents, disc_latents), function(z) {
      nuts_disc_downstream(nodes, topo, z, disc_latents)
    })

    # Group discrete latents that share any downstream node or directly feed each other
    assigned <- stats::setNames(rep(FALSE, length(disc_latents)), disc_latents)
    for (z0 in disc_latents) {
      if (assigned[[z0]]) next
      comp <- z0
      assigned[[z0]] <- TRUE
      changed <- TRUE
      while (changed) {
        changed <- FALSE
        comp_reach <- unique(c(comp, unlist(down_map[comp], use.names = FALSE)))
        for (z1 in disc_latents) {
          if (assigned[[z1]]) next
          z1_reach <- unique(c(z1, down_map[[z1]]))
          if (length(intersect(comp_reach, z1_reach)) > 0L) {
            comp <- c(comp, z1)
            assigned[[z1]] <- TRUE
            changed <- TRUE
          }
        }
      }
      comp <- intersect(topo, comp)
      z_info <- lapply(stats::setNames(comp, comp), build_z_info)
      n_u_vals <- unique(vapply(z_info, function(zi) zi$n_u, integer(1)))
      comp_down_all <- intersect(topo, unique(unlist(down_map[comp], use.names = FALSE)))
      comp_down_non_disc <- setdiff(comp_down_all, comp)

      if (length(n_u_vals) == 1L) {
        # Flat single-level marginalization (including coupled same-unit and 2D [N, K] binary)
        n_u <- n_u_vals[1L]
        dep_determ <- intersect(comp_down_non_disc, determ_vars)
        dep_stoch <- setdiff(comp_down_non_disc, determ_vars)
        S_list <- build_S_list(comp[1L], dep_stoch, n_u)
        state_grid <- expand.grid(
          lapply(z_info, function(zi) seq_len(zi$n_states)),
          KEEP.OUT.ATTRS = FALSE
        )
        disc_plans[[length(disc_plans) + 1L]] <- list(
          kind = "flat",
          vars = comp,
          z_info = z_info,
          n_u = n_u,
          state_grid = state_grid,
          dep_determ = dep_determ,
          dep_stoch = dep_stoch,
          S_list = S_list
        )
      } else {
        # Check for clean 2-level nested hierarchy (e.g., multilevel LCA: school h -> student z -> y)
        outer_d <- Filter(function(z) {
          !any(vapply(setdiff(comp, z), function(other) z %in% down_map[[other]], logical(1)))
        }, comp)
        inner_d <- setdiff(comp, outer_d)
        n_out_vals <- unique(vapply(z_info[outer_d], function(zi) zi$n_u, integer(1)))
        n_in_vals <- unique(vapply(z_info[inner_d], function(zi) zi$n_u, integer(1)))

        if (length(outer_d) == 0L || length(inner_d) == 0L ||
            length(n_out_vals) != 1L || length(n_in_vals) != 1L) {
          stop(sprintf(
            "jaba.nuts: coupled discrete latents (%s) must share one unit dimension or form a 2-level nested hierarchy",
            paste(comp, collapse = ", ")
          ), call. = FALSE)
        }
        n_out <- n_out_vals[1L]
        n_in <- n_in_vals[1L]

        # Map each inner discrete latent to the outer discrete unit level
        in_to_out_list <- lapply(inner_d, function(zi_nm) {
          nuts_find_unit_index(g, outer_d[1L], zi_nm, n_out, n_in, data_norm)
        })
        in_to_out <- in_to_out_list[[1L]]
        if (length(in_to_out_list) > 1L &&
            !all(vapply(in_to_out_list[-1L], identical, logical(1), in_to_out))) {
          stop(sprintf(
            "jaba.nuts: inner discrete latents (%s) must share the same parent unit index",
            paste(inner_d, collapse = ", ")
          ), call. = FALSE)
        }
        S_in_to_out <- Matrix::sparseMatrix(
          i = in_to_out, j = seq_len(n_in), x = 1,
          dims = c(n_out, n_in)
        )

        # Partition downstream non-discrete nodes into inner-dependent vs outer-only
        inner_down <- intersect(topo, unique(unlist(down_map[inner_d], use.names = FALSE)))
        inner_down <- setdiff(inner_down, comp)
        outer_only <- setdiff(comp_down_non_disc, inner_down)

        outer_determ <- intersect(outer_only, determ_vars)
        outer_stoch <- setdiff(outer_only, determ_vars)
        inner_determ <- intersect(inner_down, determ_vars)
        inner_stoch <- setdiff(inner_down, determ_vars)

        S_outer <- build_S_list(outer_d[1L], outer_stoch, n_out)
        S_inner <- build_S_list(inner_d[1L], inner_stoch, n_in)

        outer_grid <- expand.grid(
          lapply(z_info[outer_d], function(zi) seq_len(zi$n_states)),
          KEEP.OUT.ATTRS = FALSE
        )
        inner_grid <- expand.grid(
          lapply(z_info[inner_d], function(zi) seq_len(zi$n_states)),
          KEEP.OUT.ATTRS = FALSE
        )

        disc_plans[[length(disc_plans) + 1L]] <- list(
          kind = "nested2",
          outer_vars = outer_d,
          inner_vars = inner_d,
          outer_z_info = z_info[outer_d],
          inner_z_info = z_info[inner_d],
          n_out = n_out,
          n_in = n_in,
          outer_state_grid = outer_grid,
          inner_state_grid = inner_grid,
          outer_determ = outer_determ,
          outer_stoch = outer_stoch,
          inner_determ = inner_determ,
          inner_stoch = inner_stoch,
          S_outer = S_outer,
          S_inner = S_inner,
          S_in_to_out = S_in_to_out
        )
      }
      disc_covered <- c(disc_covered, comp, comp_down_non_disc)
    }
  }

  # Nodes evaluated outside discrete marginalization loops
  base_topo <- setdiff(topo, disc_covered)

  # Helper to evaluate a stochastic node's elementwise log-density inside nll_fn
  eval_stoch_node <- function(v, env, extra_map) {
    nd <- nodes[[v]]
    peeled <- node_peeled[[v]]
    args_val <- lapply(nd$args, function(e) eval(e, envir = env))
    lo_val <- if (!is.null(peeled$lower_expr)) eval(peeled$lower_expr, envir = env) else NULL
    hi_val <- if (!is.null(peeled$upper_expr)) eval(peeled$upper_expr, envir = env) else NULL

    # Collect exact Cholesky extra info when multi_normal references an lkj_corr or pd node
    extra_v <- extra_map[[v]] %||% list()
    if (identical(nd$dist, "multi_normal")) {
      if (is.name(nd$args$corr)) {
        cnm <- as.character(nd$args$corr)
        if (!is.null(extra_map[[cnm]]$L)) {
          extra_v$corr_L <- extra_map[[cnm]]$L
          extra_v$corr_log_det <- extra_map[[cnm]]$log_det
        }
      }
      if (is.name(nd$args$cov)) {
        cnm <- as.character(nd$args$cov)
        if (!is.null(extra_map[[cnm]]$L)) {
          extra_v$cov_L <- extra_map[[cnm]]$L
          extra_v$cov_log_det <- extra_map[[cnm]]$log_det
        }
      }
      if (is.name(nd$args$prec)) {
        cnm <- as.character(nd$args$prec)
        if (!is.null(extra_map[[cnm]]$L)) {
          extra_v$prec_L <- extra_map[[cnm]]$L
          extra_v$prec_log_det <- extra_map[[cnm]]$log_det
        }
      }
    }

    if (v %in% obs_vars) {
      om <- obs_masks[[v]]
      y_val <- om$y_obs
      if (om$has_na) {
        args_val <- lapply(args_val, nuts_subset_obs, obs_ok = om$ok, n_all = om$n_all)
        lo_val <- nuts_subset_obs(lo_val, om$ok, om$n_all)
        hi_val <- nuts_subset_obs(hi_val, om$ok, om$n_all)
      }
      cm <- censor_masks[[v]]
      if (!is.null(cm)) {
        `[<-` <- RTMB::ADoverload("[<-")
        is_ad <- any(vapply(args_val, inherits, logical(1), "advector"))
        lp_c <- if (is_ad) RTMB::AD(numeric(cm$n_obs)) else numeric(cm$n_obs)
        if (length(cm$idx_unc) > 0L) {
          a_u <- lapply(args_val, nuts_subset_obs, obs_ok = cm$idx_unc, n_all = cm$n_obs)
          lo_u <- nuts_subset_obs(lo_val, cm$idx_unc, cm$n_obs)
          hi_u <- nuts_subset_obs(hi_val, cm$idx_unc, cm$n_obs)
          lp_c[cm$idx_unc] <- nuts_eval_lpdf(nd$dist, y_val[cm$idx_unc], a_u,
                                             lower = lo_u, upper = hi_u, extra = extra_v)
        }
        if (length(cm$idx_lo) > 0L) {
          a_l <- lapply(args_val, nuts_subset_obs, obs_ok = cm$idx_lo, n_all = cm$n_obs)
          lp_c[cm$idx_lo] <- nuts_eval_lcdf(nd$dist, cm$lo[cm$idx_lo], a_l)
        }
        if (length(cm$idx_hi) > 0L) {
          a_h <- lapply(args_val, nuts_subset_obs, obs_ok = cm$idx_hi, n_all = cm$n_obs)
          lp_c[cm$idx_hi] <- nuts_eval_lccdf(nd$dist, cm$hi[cm$idx_hi], a_h)
        }
        return(lp_c)
      }
      return(nuts_eval_lpdf(nd$dist, y_val, args_val, lower = lo_val, upper = hi_val, extra = extra_v))
    }

    x_val <- env[[v]]
    lp <- nuts_eval_lpdf(nd$dist, x_val, args_val, lower = lo_val, upper = hi_val,
                         extra = extra_v)
    fi <- fixed_info[[v]]
    if (!is.null(fi) && isTRUE(fi$has_fix) && !isTRUE(fi$as_data)) {
      tr <- transforms[[v]]
      if (!is.null(tr$free_idx) && length(lp) == prod(tr$dims)) {
        lp <- lp[tr$free_idx]
      }
    }
    lp
  }

  # Helper to assign discrete state `state_idx` for discrete latent `zi` and return per-unit log-prior
  eval_disc_assign_and_lp <- function(zi, state_idx, env) {
    z <- zi$name
    nd_z <- nodes[[z]]
    n_u <- zi$n_u
    if (isTRUE(zi$is_2d)) {
      a_s <- zi$state_mat[state_idx, ]
      assign(z, matrix(rep(a_s, each = n_u), nrow = n_u, ncol = zi$K_cols), envir = env)
      lp_acc <- RTMB::AD(rep(0, n_u))
      for (k in seq_len(zi$K_cols)) {
        args_k <- stats::setNames(lapply(names(nd_z$args), function(anm) {
          bc <- zi$arg_bc[[anm]]
          nuts_eval_col_arg(nd_z$args[[anm]], env, k, bc$col_vars, bc$mat_vars)
        }), names(nd_z$args))
        lp_k <- nuts_eval_lpdf(nd_z$dist, rep.int(a_s[k], n_u), args_k)
        lp_acc <- lp_acc + nuts_bcast(lp_k, n_u)
      }
      return(lp_acc)
    }
    val_z <- rep.int(zi$states[state_idx], n_u)
    assign(z, val_z, envir = env)
    if (nd_z$dist %in% c("categorical", "cat")) {
      anm <- zi$cat_arg_nm
      args_z <- stats::setNames(list(nuts_eval_cat_arg(nd_z$args[[anm]], env, n_u, zi$cat_bc)), anm)
    } else {
      args_z <- lapply(nd_z$args, function(e) eval(e, envir = env))
    }
    lp_z <- nuts_eval_lpdf(nd_z$dist, val_z, args_z)
    nuts_bcast(lp_z, n_u)
  }

  # Base evaluation environment (read-only parent; nll_fn creates a fresh child env per call)
  base_eval_env <- nuts_make_eval_env(data_norm, g$model$env)

  # RTMB objective function (negative log-posterior in unconstrained space, with exact Jacobians)
  nll_fn <- function(par) {
    `[<-` <- RTMB::ADoverload("[<-")
    c <- RTMB::ADoverload("c")
    `diag<-` <- RTMB::ADoverload("diag<-")

    env <- new.env(parent = base_eval_env)
    extra_map <- list()
    lp_total <- RTMB::AD(0)

    # 1. Transform all continuous unknowns from unconstrained -> natural scale + accumulate Jacobians
    for (v in cont_unknowns) {
      tr <- transforms[[v]]
      u_v <- if (tr$u_len > 0L) par[[v]] else numeric(0)
      res <- tr$backward(u_v)
      assign(v, res$x, envir = env)
      extra_map[[v]] <- res$extra
      lp_total <- lp_total + res$log_jac
    }

    # 2. Evaluate base (non-discrete-marginalized) nodes in topological order
    for (v in base_topo) {
      nd <- nodes[[v]]
      if (identical(nd$op, "<-")) {
        assign(v, eval(nd$rhs, envir = env), envir = env)
      } else {
        lp_v <- eval_stoch_node(v, env, extra_map)
        lp_total <- lp_total + sum(lp_v)
      }
    }

    # 3. Exact discrete marginalization via sparse unit-aggregation matrices S_ov (O(C) tape)
    for (dp in disc_plans) {
      if (identical(dp$kind, "flat")) {
        n_states <- nrow(dp$state_grid)
        lp_states <- vector("list", n_states)
        for (s in seq_len(n_states)) {
          lp_unit <- RTMB::AD(rep(0, dp$n_u))
          for (z in dp$vars) {
            lp_unit <- lp_unit + eval_disc_assign_and_lp(dp$z_info[[z]], dp$state_grid[[z]][s], env)
          }
          for (dv in dp$dep_determ) {
            assign(dv, eval(nodes[[dv]]$rhs, envir = env), envir = env)
          }
          for (ov in dp$dep_stoch) {
            lp_ov <- eval_stoch_node(ov, env, extra_map)
            lp_unit <- lp_unit + as.vector(dp$S_list[[ov]] %*% lp_ov)
          }
          lp_states[[s]] <- lp_unit
        }
        lp_marg <- lp_states[[1L]]
        if (n_states >= 2L) {
          for (s in 2L:n_states) {
            lp_marg <- RTMB::logspace_add(lp_marg, lp_states[[s]])
          }
        }
        lp_total <- lp_total + sum(lp_marg)
      } else if (identical(dp$kind, "nested2")) {
        n_out_states <- nrow(dp$outer_state_grid)
        n_in_states <- nrow(dp$inner_state_grid)
        lp_out_states <- vector("list", n_out_states)
        for (so in seq_len(n_out_states)) {
          lp_out_u <- RTMB::AD(rep(0, dp$n_out))
          for (z in dp$outer_vars) {
            lp_out_u <- lp_out_u + eval_disc_assign_and_lp(dp$outer_z_info[[z]], dp$outer_state_grid[[z]][so], env)
          }
          for (dv in dp$outer_determ) {
            assign(dv, eval(nodes[[dv]]$rhs, envir = env), envir = env)
          }
          for (ov in dp$outer_stoch) {
            lp_ov <- eval_stoch_node(ov, env, extra_map)
            lp_out_u <- lp_out_u + as.vector(dp$S_outer[[ov]] %*% lp_ov)
          }
          lp_in_states <- vector("list", n_in_states)
          for (si in seq_len(n_in_states)) {
            lp_in_u <- RTMB::AD(rep(0, dp$n_in))
            for (z in dp$inner_vars) {
              lp_in_u <- lp_in_u + eval_disc_assign_and_lp(dp$inner_z_info[[z]], dp$inner_state_grid[[z]][si], env)
            }
            for (dv in dp$inner_determ) {
              assign(dv, eval(nodes[[dv]]$rhs, envir = env), envir = env)
            }
            for (ov in dp$inner_stoch) {
              lp_ov <- eval_stoch_node(ov, env, extra_map)
              lp_in_u <- lp_in_u + as.vector(dp$S_inner[[ov]] %*% lp_ov)
            }
            lp_in_states[[si]] <- lp_in_u
          }
          lp_in_marg <- lp_in_states[[1L]]
          if (n_in_states >= 2L) {
            for (si in 2L:n_in_states) {
              lp_in_marg <- RTMB::logspace_add(lp_in_marg, lp_in_states[[si]])
            }
          }
          lp_out_u <- lp_out_u + as.vector(dp$S_in_to_out %*% lp_in_marg)
          lp_out_states[[so]] <- lp_out_u
        }
        lp_marg <- lp_out_states[[1L]]
        if (n_out_states >= 2L) {
          for (so in 2L:n_out_states) {
            lp_marg <- RTMB::logspace_add(lp_marg, lp_out_states[[so]])
          }
        }
        lp_total <- lp_total + sum(lp_marg)
      }
    }

    -lp_total
  }

  obj <- RTMB::MakeADFun(
    func = nll_fn,
    parameters = par_init,
    random = if (length(random_vars) > 0L) random_vars else NULL,
    silent = TRUE
  )

  # Sanity check that the compiled objective is finite at the default starting point
  val0 <- tryCatch(as.numeric(obj$fn(obj$par)), error = function(e) NA_real_)
  if (!is.finite(val0)) {
    warning("jaba.nuts: compiled RTMB objective is non-finite at the default starting point (0); Stan will initialize randomly.",
            call. = FALSE)
  }

  # Compute slices of unconstrained vector for outer and random parameters
  outer_par_lens <- vapply(outer_vars, function(v) transforms[[v]]$u_len, integer(1))
  random_par_lens <- vapply(random_vars, function(v) transforms[[v]]$u_len, integer(1))

  list(
    obj = obj,
    graph = g,
    topo = topo,
    cont_unknowns = cont_unknowns,
    disc_latents = disc_latents,
    outer_vars = outer_vars,
    random_vars = random_vars,
    outer_par_lens = outer_par_lens,
    random_par_lens = random_par_lens,
    transforms = transforms,
    node_dims = node_dims,
    par_init = par_init,
    laplace = isTRUE(laplace)
  )
}
