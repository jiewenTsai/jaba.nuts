# Utility helpers for jaba.nuts (graph inspection, topological sort, AD evaluation env)

`%||%` <- function(a, b) if (is.null(a)) b else a

# Discrete DSL distribution names (avoid calling jaba.graph::ir_discrete_dists as a function)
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
  assign("prod", function(x, ..., na.rm = FALSE) {
    if (length(list(...)) == 0L && length(dim(x)) == 2L) {
      nc <- ncol(x)
      out <- x[, 1L]
      if (nc >= 2L) {
        for (k in 2L:nc) out <- out * x[, k]
      }
      return(out)
    }
    base::prod(x, ..., na.rm = na.rm)
  }, envir = env)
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
