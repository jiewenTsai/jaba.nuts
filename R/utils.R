# Utility helpers for jaba.nuts (graph inspection, topological sort, AD evaluation env)

`%||%` <- function(a, b) if (is.null(a)) b else a

# Distributions with arguments that have an axis of their own
nuts_array_dists <- c("multi_normal", "dirichlet", "lkj_corr", "wishart", "inv_wishart", "ar1", "random_walk", "markov",
                      "categorical", "cat", "ordered_logistic", "ordered_probit", "partial_credit")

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

# Row reductions (graph rewrite). A statement is computed row by row, so a reduction that reads a value of the row
# (an index with one value per row) is one value per row: sum(X[row, ] * b) -> Reduce(`+`, list(X[row, 1] * b[1], ...)).
# Any other reduction is the total of a whole vector and stays. `env` is described at nuts_shape().
nuts_reducers <- c("sum", "inprod", "mean", "prod", "max", "min")

nuts_call_name <- function(e) if (is.call(e) && is.name(e[[1L]])) as.character(e[[1L]]) else ""
nuts_is_empty <- function(e) identical(e, quote(expr = ))

# The shape of an expression, read from its form. `env` holds the data as they are, and every unknown as nuts_unknown(dims):
# only its size. An expression of data is evaluated; the rules below say what each function makes of the sizes of its arguments.
nuts_unknown <- function(dims) structure(list(dims = as.integer(dims)), class = "nuts_unknown")
nuts_dims <- function(x) if (inherits(x, "nuts_unknown")) x$dims else as.integer(dim(x) %||% length(x))
nuts_shape <- function(e, env) nuts_dims(nuts_value_or_size(e, env))

# Functions that work element by element: the result has the size of the longest argument
nuts_elementwise <- c(
  "(", "+", "-", "*", "/", "^", "%%", "%/%", "==", "!=", "<", "<=", ">", ">=", "&", "|", "!", "ifelse", "pmin", "pmax", "pow",
  "abs", "sign", "sqrt", "exp", "expm1", "log", "log1p", "log2", "log10", "floor", "ceiling", "trunc", "round", "signif",
  "sin", "cos", "tan", "asin", "acos", "atan", "sinh", "cosh", "tanh", "asinh", "acosh", "atanh", "gamma", "lgamma", "digamma",
  "trigamma", "plogis", "ilogit", "expit", "inv_logit", "qlogis", "logit", "pnorm", "phi", "Phi", "iprobit", "qnorm", "probit",
  "icloglog", "cloglog", "logspace_add", "logspace_sub"
)

# The value of an expression of data, or the size of any other
nuts_value_or_size <- function(e, env) {
  is_open <- function(x) inherits(x, c("nuts_unknown", "error"))
  if (is.name(e)) {
    x <- get(as.character(e), envir = env)
    if (inherits(x, "error")) stop(x)
    return(x)
  }
  if (!any(vapply(all.vars(e), function(v) is_open(get0(v, envir = env)), NA))) return(eval(e, envir = env))

  fn <- nuts_call_name(e)
  args <- as.list(e)[-1L]
  size <- function(k) nuts_shape(args[[k]], env)
  sizes <- function(a = args) lapply(unname(a), nuts_shape, env = env)
  value <- function(a) {
    x <- if (!is.null(a)) nuts_value_or_size(a, env)
    if (is_open(x)) nuts_no_rule(e)
    x
  }
  f <- nuts_user_fun(fn, env)
  if (!is.null(f)) return(nuts_user_size(f, e, env))
  if (fn %in% nuts_elementwise) return(nuts_unknown(nuts_recycle(sizes())))
  if (fn %in% c(nuts_reducers, "length", "nrow", "ncol", "logdet")) return(nuts_unknown(1L))
  dims <- switch(fn,
    `[` = nuts_index_size(e, env),
    `%*%` = {
      a <- size(1L)
      b <- size(2L)
      if (length(a) == 1L) a <- if (a == b[1L]) c(1L, a) else c(a, 1L)
      if (length(b) == 1L) b <- if (b == a[2L]) c(b, 1L) else c(1L, b)
      c(a[1L], b[2L])
    },
    t = if (length(size(1L)) == 1L) c(1L, size(1L)) else rev(size(1L)),
    rowSums = , rowMeans = size(1L)[1L],
    colSums = , colMeans = size(1L)[-1L],
    c = sum(vapply(sizes(), prod, 1)),
    cbind = nuts_bind_size(sizes()),
    rbind = rev(nuts_bind_size(lapply(sizes(), rev))),
    # The other arguments are data: they say how often and in what order the n elements are repeated
    rep = , rep_len = , rep.int = length(do.call(fn, c(list(seq_len(prod(size(1L)))), lapply(args[-1L], value)))),
    matrix = {
      m <- match.call(base::matrix, e)
      n <- if (is.null(m$data)) 1L else prod(nuts_shape(m$data, env))
      nr <- value(m$nrow)
      nc <- value(m$ncol)
      c(nr %||% ceiling(n / (nc %||% 1L)), nc %||% ceiling(n / (nr %||% n)))
    },
    array = value(match.call(base::array, e)$dim),
    diag = if (length(size(1L)) == 2L) min(size(1L)) else if (size(1L) > 1L) rep(size(1L), 2L),
    inverse = , solve = if (length(args) == 1L) size(1L),
    as.vector = , as.numeric = , rev = , cumsum = , cumprod = prod(size(1L)),
    # Written by nuts_rewrite_rows(): one value per row from a list of values per row
    Reduce = if (nuts_call_name(args[[2L]]) == "list") nuts_recycle(sizes(as.list(args[[2L]])[-1L])),
    `{` = {
      for (s in args[-length(args)]) {
        if (!nuts_call_name(s) %in% c("<-", "=") || !is.name(s[[2L]])) nuts_no_rule(s)
        nuts_bind(as.character(s[[2L]]), s[[3L]], env)
      }
      return(nuts_value_or_size(args[[length(args)]], env))
    },
    return = return(nuts_value_or_size(args[[1L]], env))
  )
  if (is.null(dims)) nuts_no_rule(e)
  nuts_unknown(dims)
}

nuts_no_rule <- function(e) {
  stop(sprintf("jaba.nuts: the size of `%s` cannot be read from its form: no rule for `%s` with these unknowns", deparse1(e),
               deparse1(e[[1L]])), call. = FALSE)
}

# Give a name its value or size. Not every size is needed: one that cannot be read stops where something asks for it
nuts_bind <- function(name, e, env, from = env) {
  assign(name, tryCatch(nuts_value_or_size(e, from), error = identity), envir = env)
}

nuts_recycle <- function(sizes) {
  n <- vapply(sizes, prod, 1)
  a <- which(lengths(sizes) > 1L & n >= max(n))
  if (length(a) > 0L) sizes[[a[1L]]] else if (any(n == 0)) 0L else max(n)
}

nuts_bind_size <- function(sizes) {
  is_mat <- lengths(sizes) == 2L
  rows <- vapply(if (any(is_mat)) sizes[is_mat] else sizes, `[`, 1L, 1L)
  c(max(rows), sum(vapply(sizes[is_mat], `[`, 1L, 2L)) + sum(!is_mat))
}

# x[i, j]: one length per axis, or one value per row when nuts_ad_bracket() reads the indices in pairs
nuts_index_size <- function(e, env) {
  d <- nuts_shape(e[[2L]], env)
  ix <- as.list(e)[-(1:2)]
  drop <- !isFALSE(ix[["drop"]])
  paired <- is.null(ix[["drop"]]) && !is.primitive(get("[", envir = env, mode = "function"))
  ix <- ix[names(ix) %||% "" != "drop"]
  if (length(ix) == 1L && nuts_is_empty(ix[[1L]])) return(d)
  open <- vapply(ix, nuts_is_empty, NA)
  at <- lapply(seq_along(ix), function(k) if (!open[k]) nuts_value_or_size(ix[[k]], env))
  # b[z == 1] and b[-z]: how many elements are left depends on the value of the unknown
  picks <- vapply(ix, function(i) nuts_call_name(i) %in% c("==", "!=", "<", "<=", ">", ">=", "!", "&", "|") ||
                    nuts_call_name(i) == "-" && length(i) == 2L, NA)
  if (any(picks & vapply(at, inherits, NA, "nuts_unknown"))) nuts_no_rule(e)
  if (length(ix) == 1L) {
    if (length(d) > 1L && identical(nuts_dims(at[[1L]])[2L], length(d))) return(nuts_dims(at[[1L]])[1L])
    d <- prod(d)
  }
  if (length(ix) != length(d)) {
    stop(sprintf("jaba.nuts: `%s` has %d axes and %d indices", deparse1(e), length(d), length(ix)), call. = FALSE)
  }
  n <- vapply(at, function(i) prod(nuts_dims(i)), 1)
  paired <- paired && !any(open) && !any(vapply(ix, nuts_call_name, "") == ":")
  if (paired && sum(n > 1) > 1L && all(n %in% c(1, max(n)))) return(max(n))
  for (k in seq_along(ix)) {
    if (open[k]) n[k] <- d[k] else if (is.numeric(at[[k]]) || is.logical(at[[k]])) n[k] <- length(seq_len(d[k])[at[[k]]])
  }
  if (drop) n <- n[n != 1]
  if (length(n) > 1L) n else prod(n)
}

# A function the user wrote or registered, not one of R's or ours
nuts_user_fun <- function(fn, env) {
  f <- if (nzchar(fn)) get0(fn, envir = env, mode = "function")
  if (is.function(f) && !is.primitive(f) &&
      !environmentName(topenv(environment(f))) %in% c("base", "stats", "RTMB", "jaba.nuts")) f
}

# The shape of a call of the user's function is read from its body, with the arguments under their names
nuts_user_size <- function(f, e, env) {
  if ("..." %in% names(formals(f))) nuts_no_rule(e)
  inner <- new.env(parent = environment(f))
  given <- as.list(match.call(f, e))[-1L]
  for (a in setdiff(names(formals(f)), names(given))) if (!nuts_is_empty(formals(f)[[a]])) nuts_bind(a, formals(f)[[a]], inner)
  for (a in names(given)) nuts_bind(a, given[[a]], inner, from = env)
  nuts_value_or_size(body(f), inner)
}

# Does any of these indices have one value per row?
nuts_by_row <- function(ix, env) any(vapply(ix, function(i) prod(nuts_shape(i, env)) > 1, NA))

nuts_reads_row <- function(e, env) {
  fn <- nuts_call_name(e)
  if (fn == "%*%") return(TRUE)
  if (fn == "[") {
    return(any(vapply(as.list(e)[-(1:2)], function(ix) {
      ends <- if (nuts_call_name(ix) == ":") as.list(ix)[-1L] else if (nuts_is_empty(ix)) list() else list(ix)
      nuts_by_row(ends, env)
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

# Does this call work element by element? So does a user's function whose body has only such calls, on its arguments alone
nuts_is_elementwise <- function(e, env) {
  fn <- nuts_call_name(e)
  f <- nuts_user_fun(fn, env)
  if (is.null(f)) return(fn %in% nuts_elementwise)
  all_calls <- function(b) {
    !is.call(b) || (nuts_call_name(b) %in% c("{", "<-", "=", "return") || nuts_is_elementwise(b, environment(f))) &&
      all(vapply(as.list(b)[-1L], all_calls, NA))
  }
  outside <- lapply(setdiff(all.vars(body(f)), names(formals(f))), get0, envir = environment(f))
  all_calls(body(f)) && all(lengths(outside) <= 1L) && !any(vapply(formals(f), is.call, NA))
}

# One value per row or column of an array (graph rewrite): `s` in normal(0, s, dim = c(P, K)) is indexed by the axis it belongs
# to, found by the name of the axis or else by its length. An elementwise function is aligned inside, any other call as a whole.
# `axes` holds the axis names of the variables.
nuts_align_axes <- function(e, env, v, dims, axes) {
  if (nuts_is_elementwise(e, env)) {
    for (j in seq_along(e)[-1L]) e[[j]] <- nuts_align_axes(e[[j]], env, v, dims, axes)
    return(e)
  }
  if (!is.name(e) && !is.call(e)) return(e)
  d <- nuts_shape(e, env)
  if (prod(d) == 1) return(e)
  from <- if (is.name(e)) axes[[as.character(e)]]
  if (length(from) == length(d) && !is.null(axes[[v]])) {
    at <- match(from, axes[[v]])
  } else {
    if (identical(d, dims)) return(e)
    d <- d[d != 1L]
    at <- if (length(d) == 1L) which(dims == d) else if (identical(d, dims[seq_along(d)])) seq_along(d)
  }
  if (length(at) == 0L && identical(d, as.integer(prod(dims)))) return(e)
  if (length(at) != length(d) || !identical(dims[at], d)) {
    stop(sprintf("jaba.nuts: `%s` has size %s, which fits %s of `%s` (%s); index it or name the axes", deparse1(e),
                 paste(d, collapse = " x "), if (length(at) > length(d)) "several axes" else "no axis", v,
                 paste(dims, collapse = " x ")), call. = FALSE)
  }
  call("[", e, as.vector(slice.index(array(0L, dims), at)))
}

# The names and the calls that are not elementwise in an expression, with their sizes: list(b = 3L, `X %*% w` = c(6L, 1L))
nuts_part_sizes <- function(e, env) {
  if (nuts_is_elementwise(e, env)) return(unlist(lapply(unname(as.list(e)[-1L]), nuts_part_sizes, env = env), recursive = FALSE))
  if (is.name(e) || is.call(e)) stats::setNames(list(nuts_shape(e, env)), deparse1(e))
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
      n <- prod(nuts_shape(e, env))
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
          e[[a + 2L]] <- at(nuts_shape(e[[2L]], env)[a])
        } else {
          if (nuts_by_row(as.list(ix[[a]])[-1L], env)) {
            stop(sprintf("jaba.nuts: the range must be the same in every row: %s", deparse1(e)), call. = FALSE)
          }
          e[[a + 2L]] <- call("[", ix[[a]], at(nuts_shape(ix[[a]], env)))
        }
      }
      return(e)
    }
    if (!is.null(nuts_user_fun(fn, env))) {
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
    # As long as the longest argument, as on the tape
    base::ifelse(if (length(test) == 1L) rep(test, max(length(yes), length(no))) else test, yes, no)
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
