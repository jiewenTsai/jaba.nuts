# Utility helpers for jaba.nuts (graph inspection, topological sort, AD evaluation env)

`%||%` <- function(a, b) if (is.null(a)) b else a

# Discrete DSL distribution names (avoid calling jaba.graph::ir_discrete_dists as a function)
nuts_array_dists <- c("multi_normal", "dirichlet", "lkj_corr", "wishart", "inv_wishart", "ar1", "random_walk")
nuts_discrete_dists <- c(
  "categorical", "cat", "bernoulli", "bern", "markov",
  "binomial", "poisson", "negative_binomial", "neg_binomial",
  "zero_inflated_poisson", "ordered_logistic", "ordered_probit", "partial_credit"
)

# Strictly positive continuous DSL distributions
nuts_positive_dists <- c(
  "lognormal", "half_normal", "half_t", "half_cauchy",
  "exponential", "gamma", "inv_gamma", "weibull",
  "pc_sd", "pc_prec", "half_flat"
)

# Unit-interval (0, 1) continuous DSL distributions
nuts_unit_dists <- c("beta", "beta_proportion")

# Peel pipe modifiers (fix / ordered / tie / censor / cut) and truncation bounds from node$rhs
nuts_peel_node_rhs <- function(rhs, dist = NULL) {
  out <- list(
    base = rhs,
    ordered = NULL,
    fix = NULL,
    tie = NULL,
    censor = NULL,
    cut = FALSE,
    lower_expr = NULL,
    upper_expr = NULL
  )
  cur <- rhs
  while (is.call(cur) && is.name(cur[[1L]])) {
    fn <- as.character(cur[[1L]])
    if (fn == "ordered") {
      oargs <- as.list(cur)[-(1:2)]
      ax <- if (length(oargs) >= 1L) oargs[[1L]] else NULL
      out$ordered <- list(axis_expr = ax)
      cur <- cur[[2L]]
    } else if (fn == "fix") {
      fargs <- as.list(cur)[-(1:2)]
      fnm <- names(fargs) %||% rep("", length(fargs))
      as_data <- if ("as_data" %in% fnm) isTRUE(fargs[["as_data"]]) else FALSE
      val_idx <- which(fnm != "as_data")
      out$fix <- list(values_expr = fargs[[val_idx[1L]]], as_data = as_data)
      cur <- cur[[2L]]
    } else if (fn == "tie") {
      out$tie <- cur[[3L]]
      cur <- cur[[2L]]
    } else if (fn == "censor") {
      cargs <- as.list(cur)[-(1:2)]
      out$censor <- list(lower_expr = cargs[["lower"]], upper_expr = cargs[["upper"]])
      cur <- cur[[2L]]
    } else if (fn == "manifest") {
      cur <- cur[[2L]]
    } else if (fn == "cut") {
      out$cut <- TRUE
      cur <- cur[[2L]]
    } else {
      break
    }
  }
  out$base <- cur
  # Extract lower / upper truncation bounds (preserved in rhs for truncatable dists;
  # uniform's lower/upper are distribution parameters in nd$args, NOT truncation)
  if (is.call(cur) && !identical(dist, "uniform")) {
    nms <- names(cur) %||% rep("", length(cur))
    if ("lower" %in% nms) out$lower_expr <- cur[["lower"]]
    if ("upper" %in% nms) out$upper_expr <- cur[["upper"]]
  }
  out
}

# Topological sort (DFS) over graph nodes so every parent is evaluated before its children
nuts_topo_order <- function(nodes) {
  nms <- names(nodes)
  state <- stats::setNames(integer(length(nms)), nms) # 0 = unvisited, 1 = visiting, 2 = done
  order_out <- character()

  visit <- function(v) {
    st <- state[[v]]
    if (st == 2L) return(invisible(NULL))
    if (st == 1L) {
      stop(sprintf("jaba.nuts: cyclic dependency detected involving node `%s`", v), call. = FALSE)
    }
    state[[v]] <<- 1L
    nd <- nodes[[v]]
    deps <- unique(vapply(nd$reads %||% list(), function(r) r$var, character(1)))
    deps <- setdiff(intersect(deps, nms), v)
    for (p in deps) visit(p)
    state[[v]] <<- 2L
    order_out <<- c(order_out, v)
  }

  for (v in nms) visit(v)
  order_out
}

# Row reductions (graph rewrite). A statement is computed row by row, so a reduction that reads a value of the row
# (an index with one value per row) is one value per row: sum(X[row, ] * b) -> Reduce(`+`, list(X[row, 1] * b[1], ...)).
# Any other reduction is the total of a whole vector and stays. `env` holds every node and data column in its shape.
nuts_reducers <- c("sum", "inprod", "mean", "prod", "max", "min")

nuts_call_name <- function(e) if (is.call(e) && is.name(e[[1L]])) as.character(e[[1L]]) else ""
nuts_is_empty <- function(e) identical(e, quote(expr = ))

nuts_reads_row <- function(e, env) {
  fn <- nuts_call_name(e)
  if (fn == "%*%") return(TRUE)
  if (fn == "[") {
    return(any(vapply(as.list(e)[-(1:2)], function(ix) {
      ends <- if (nuts_call_name(ix) == ":") as.list(ix)[-1L] else if (nuts_is_empty(ix)) list() else list(ix)
      any(lengths(lapply(ends, eval, envir = env)) > 1L)
    }, logical(1))))
  }
  is.call(e) && any(vapply(as.list(e)[-1L], nuts_reads_row, logical(1), env = env))
}

nuts_rewrite_rows <- function(e, env, in_red = FALSE) {
  fn <- nuts_call_name(e)
  # Two arguments outside a reduction: the larger / smaller of the two values of the row
  pair <- fn %in% c("max", "min") && length(e) > 2L && !in_red
  red <- fn %in% nuts_reducers && !pair
  by_row <- red && nuts_reads_row(e, env)
  if (is.call(e)) {
    for (j in seq_along(e)[-1L]) {
      if (is.call(e[[j]])) e[[j]] <- nuts_rewrite_rows(e[[j]], env, fn != "[" && (in_red || red))
    }
  }
  if (pair) e[[1L]] <- as.name(paste0("p", fn))
  if (!by_row) return(e)
  args <- if (fn == "inprod") list(call("*", e[[2L]], e[[3L]])) else as.list(e)[-1L]
  terms <- unlist(lapply(unname(args), nuts_row_terms, env = env))
  op <- as.name(switch(fn, prod = "*", max = "pmax", min = "pmin", "+"))
  out <- call("Reduce", op, as.call(c(as.name("list"), terms)))
  if (fn == "mean") call("/", out, length(terms)) else out
}

# One value per row or column of an array parameter (graph rewrite): `s` in normal(0, s, dim = c(P, K)) is indexed by the
# axis it belongs to, found by the name of the axis or else by its length. `axes` holds the axis names of the variables.
nuts_align_axes <- function(e, env, v, dims, axes) {
  if (is.name(e)) {
    nm <- as.character(e)
    x <- get0(nm, envir = env)
    if (!is.atomic(x) || length(x) < 2L || length(dim(x)) > 1L) return(e)
    ax <- if (is.null(axes[[nm]]) || is.null(axes[[v]])) which(dims == length(x)) else match(axes[[nm]], axes[[v]])
    if (length(ax) > 1L) {
      stop(sprintf("jaba.nuts: `%s` has length %d, which fits several axes of `%s` (%s); index it or name the axes", nm, length(x),
                   v, paste(dims, collapse = " x ")), call. = FALSE)
    }
    return(if (length(ax) == 0L || is.na(ax)) e else call("[", e, as.vector(slice.index(array(0L, dims), ax))))
  }
  if (!is.call(e) || nuts_call_name(e) %in% c("[", "%*%", "Reduce", nuts_reducers)) return(e)
  for (j in seq_along(e)[-1L]) if (!nuts_is_empty(e[[j]])) e[[j]] <- nuts_align_axes(e[[j]], env, v, dims, axes)
  e
}

# The elements 1..K of one argument of a row reduction, each an expression with one value per row
nuts_row_terms <- function(e, env) {
  K <- 1L
  at <- function(n) {
    if (n > 1L) K <<- n
    if (n > 1L) quote(.k) else 1L
  }
  walk <- function(e) {
    if (!nuts_reads_row(e, env)) {
      n <- length(eval(e, envir = env))
      return(if (n == 1L) e else call("[", e, at(n)))
    }
    fn <- nuts_call_name(e)
    if (fn %in% c("Reduce", "%*%")) return(e)
    if (fn == "[") {
      ix <- as.list(e)[-(1:2)]
      open <- which(vapply(ix, function(i) nuts_is_empty(i) || nuts_call_name(i) == ":", logical(1)))
      if (length(open) > 1L) {
        stop(sprintf("jaba.nuts: a reduction over two axes in every row is not supported: %s", deparse1(e)), call. = FALSE)
      }
      for (a in open) {
        if (nuts_is_empty(ix[[a]])) {
          e[[a + 2L]] <- at(dim(eval(e[[2L]], envir = env))[a])
        } else {
          if (any(lengths(lapply(as.list(ix[[a]])[-1L], eval, envir = env)) > 1L)) {
            stop(sprintf("jaba.nuts: the range must be the same in every row: %s", deparse1(e)), call. = FALSE)
          }
          e[[a + 2L]] <- call("[", ix[[a]], at(length(eval(ix[[a]], envir = env))))
        }
      }
      return(e)
    }
    f <- get0(fn, envir = env, mode = "function")
    if (is.function(f) && !is.primitive(f) &&
        !environmentName(topenv(environment(f))) %in% c("base", "stats", "RTMB", "jaba.nuts")) {
      stop(sprintf("jaba.nuts: your function `%s()` inside a reduction over a row is not supported; give its result a name first: %s",
                   fn, deparse1(e)), call. = FALSE)
    }
    for (j in seq_along(e)[-1L]) e[[j]] <- walk(e[[j]])
    e
  }
  e <- walk(e)
  lapply(seq_len(K), function(k) do.call(substitute, list(e, list(.k = k))))
}

# Normalize factor/character index columns in g$data to 1-based integer indices
nuts_normalize_data <- function(g) {
  dat <- g$data
  coords <- g$coords %||% list()
  idx_cols <- unique(unlist(lapply(g$nodes, function(nd) {
    unlist(lapply(nd$reads %||% list(), function(r) r$cols), use.names = FALSE)
  }), use.names = FALSE))

  for (cl in idx_cols) {
    if (!cl %in% names(dat)) next
    val <- dat[[cl]]
    if (is.factor(val)) {
      if (cl %in% names(coords)) {
        dat[[cl]] <- as.integer(match(as.character(val), as.character(coords[[cl]])))
      } else {
        dat[[cl]] <- as.integer(val)
      }
    } else if (is.character(val)) {
      if (cl %in% names(coords)) {
        dat[[cl]] <- as.integer(match(val, as.character(coords[[cl]])))
      } else {
        dat[[cl]] <- as.integer(factor(val, levels = unique(val)))
      }
    }
  }
  dat
}

# Natural-scale parameter element names matching jaba.graph column-major conventions
nuts_elem_names <- function(v, dims) {
  dims <- as.integer(dims)
  n <- prod(dims)
  if (n == 1L && length(dims) == 1L) return(v)
  if (length(dims) == 1L) return(sprintf("%s[%d]", v, seq_len(n)))
  idx <- arrayInd(seq_len(n), dims)
  apply(idx, 1L, function(r) sprintf("%s[%s]", v, paste(r, collapse = ", ")))
}

# AD-safe elementwise multi-dimensional bracket using 1D column-major linear indexing
# (avoids base R's n x n outer product and AD-unsafe cbind indexing)
nuts_ad_bracket <- function(x, ...) {
  mc <- match.call(expand.dots = FALSE)$...
  idx <- tryCatch(list(...), error = function(e) NULL)
  d <- dim(x)
  if (!is.null(idx) && !is.null(d) && length(d) > 1L && length(idx) == length(d) &&
      all(vapply(idx, is.numeric, logical(1)))) {
    has_range <- any(vapply(as.list(mc), function(a) {
      !missing(a) && is.call(a) && identical(a[[1L]], as.name(":"))
    }, logical(1)))
    if (!has_range) {
      lens <- lengths(idx)
      n <- max(lens)
      if (n > 1L && sum(lens > 1L) >= 2L && all(lens %in% c(1L, n))) {
        strides <- cumprod(c(1L, d[-length(d)]))
        lin <- rep.int(1L, n)
        for (k in seq_along(idx)) {
          lin <- lin + (as.integer(rep_len(idx[[k]], n)) - 1L) * strides[k]
        }
        return(x[lin])
      }
    }
  }
  base::`[`(x, ...)
}

# AD-safe diag() wrapper
nuts_ad_diag <- function(x) {
  if (length(dim(x)) == 2L) {
    if (inherits(x, "advector")) return(RTMB::diag(x))
    return(base::diag(x))
  }
  if (inherits(x, "advector")) {
    return(RTMB::diag(x))
  }
  base::diag(x)
}

# AD-safe log-determinant for symmetric positive-definite matrices
nuts_ad_logdet <- function(M) {
  p <- nrow(M)
  if (!inherits(M, "advector")) {
    d <- determinant(as.matrix(M), logarithm = TRUE)
    return(as.numeric(d$modulus))
  }
  zero <- rep(0, p)
  -2 * RTMB::dmvnorm(zero, zero, M, log = TRUE) - p * log(2 * pi)
}

# AD-safe plogis / pnorm / qnorm that work seamlessly on both advector and plain numeric
nuts_plogis <- function(x) {
  if (inherits(x, "advector")) RTMB::plogis(x) else stats::plogis(x)
}

nuts_pnorm <- function(x, log.p = FALSE) {
  if (inherits(x, "advector")) RTMB::pnorm(x, log.p = log.p) else stats::pnorm(x, log.p = log.p)
}

nuts_qnorm <- function(p) {
  if (inherits(p, "advector")) RTMB::qnorm(p) else stats::qnorm(p)
}

nuts_logspace_add <- function(a, b) {
  if (inherits(a, "advector") || inherits(b, "advector")) {
    return(RTMB::logspace_add(a, b))
  }
  m <- pmax(a, b)
  ifelse(is.infinite(m) & m < 0, -Inf, m + log1p(exp(-abs(a - b))))
}

nuts_logspace_sub <- function(a, b) {
  if (inherits(a, "advector") || inherits(b, "advector")) {
    return(RTMB::logspace_sub(a, b))
  }
  a + log1p(-exp(pmin(b - a, 0)))
}

# Elementwise maximum (sign = 1) or minimum (sign = -1); RTMB cannot compare advectors
nuts_ad_pick <- function(base_fun, sign, vals, na.rm) {
  if (!any(vapply(vals, inherits, logical(1), "advector"))) return(do.call(base_fun, c(vals, na.rm = na.rm)))
  Reduce(function(a, b) (a + b + sign * abs(a - b)) * 0.5, vals)
}

# Construct the AD-safe expression evaluation environment for a compiled graph
nuts_make_eval_env <- function(data, model_env = NULL) {
  parent_e <- if (is.environment(model_env)) model_env else baseenv()
  env <- new.env(parent = parent_e)

  # Mandatory RTMB AD overloads
  assign("[<-", RTMB::ADoverload("[<-"), envir = env)
  assign("c", RTMB::ADoverload("c"), envir = env)
  assign("diag<-", RTMB::ADoverload("diag<-"), envir = env)
  assign("[", nuts_ad_bracket, envir = env)

  # Link & math functions (canonical R names AND jaba.graph dsl_rename_funs aliases)
  assign("plogis", nuts_plogis, envir = env)
  assign("ilogit", nuts_plogis, envir = env)
  assign("expit", nuts_plogis, envir = env)
  assign("inv_logit", nuts_plogis, envir = env)
  assign("pnorm", nuts_pnorm, envir = env)
  assign("phi", nuts_pnorm, envir = env)
  assign("Phi", nuts_pnorm, envir = env)
  assign("iprobit", nuts_pnorm, envir = env)
  assign("qlogis", function(p) log(p / (1 - p)), envir = env)
  assign("logit", function(p) log(p / (1 - p)), envir = env)
  assign("qnorm", nuts_qnorm, envir = env)
  assign("probit", nuts_qnorm, envir = env)
  assign("icloglog", function(x) 1 - exp(-exp(x)), envir = env)
  assign("cloglog", function(p) log(-log(1 - p)), envir = env)

  assign("matrix", RTMB::matrix, envir = env)
  assign("diag", nuts_ad_diag, envir = env)
  assign("inprod", function(a, b) sum(a * b), envir = env)
  assign("pmax", function(..., na.rm = FALSE) nuts_ad_pick(base::pmax, 1, list(...), na.rm), envir = env)
  assign("pmin", function(..., na.rm = FALSE) nuts_ad_pick(base::pmin, -1, list(...), na.rm), envir = env)
  assign("pow", function(a, b) a^b, envir = env)
  assign("inverse", function(x) solve(x), envir = env)
  assign("logdet", nuts_ad_logdet, envir = env)
  assign("logspace_add", nuts_logspace_add, envir = env)
  assign("logspace_sub", nuts_logspace_sub, envir = env)
  assign("ifelse", function(test, yes, no) {
    if (inherits(test, "advector")) {
      stop("jaba.nuts: ifelse() condition cannot depend on continuous AD parameters", call. = FALSE)
    }
    if (inherits(yes, "advector") || inherits(no, "advector")) {
      # Tape-safe data-driven ifelse: numeric indicator * yes + (1 - indicator) * no
      w <- as.numeric(test)
      return(w * yes + (1 - w) * no)
    }
    base::ifelse(test, yes, no)
  }, envir = env)

  # User-registered custom elementwise functions
  custom_funs <- getOption("jaba.graph.custom_funs", list())
  for (fn_nm in names(custom_funs)) {
    assign(fn_nm, custom_funs[[fn_nm]], envir = env)
  }

  # Populate normalized data
  for (nm in names(data)) {
    assign(nm, data[[nm]], envir = env)
  }

  env
}
