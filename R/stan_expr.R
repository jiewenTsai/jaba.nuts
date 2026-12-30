# Expressions of the model as Stan code.
#
# A value is list(s = code, t = type, p = precedence). The types:
#   int, real   one number
#   ints, col   one number per row of the statement: an array of integers, a vector
#   k           the elements that one row reads, x[i, 1:K], as a vector
#   rows, arows K numbers for every row: a matrix, an array of vectors
#   mat         a matrix that is one argument, such as a covariance matrix
#
# `cx` says where the code will stand:
#   cx$col   NULL inside loops over all indexes. Or the index that is left out, so that the statement is written on whole
#            columns: theta[person[i]] is then theta[person]. What has no such form raises `no_column`, and the caller writes a loop
#   cx$rows  name of an integer array with the rows to use, when some rows are left out
#   cx$d     the statement, for its grid
#   cx$local types of the names that exist only here: inside a function of the user (cx$in_fun), or inside a loop
#   cx$states names that stand for the class in a sum over classes

val <- function(s, t = "real", p = 10) list(s = s, t = t, p = p)
one <- function(x) x$t %in% c("int", "real")
wrap <- function(x, p) if (x$p < p) paste0("(", x$s, ")") else x$s
call_name <- function(e) if (is.call(e) && is.name(e[[1L]])) as.character(e[[1L]]) else ""
is_empty <- function(e) identical(e, quote(expr = ))
is_range <- function(e) call_name(e) == ":"
is_whole <- function(e, n) is_range(e) && is.numeric(e[[2L]]) && is.numeric(e[[3L]]) && e[[2L]] == 1 && e[[3L]] == n
strip <- function(e) if (call_name(e) == "(") strip(e[[2L]]) else e
as_rows <- function(x, p) {
  if (x$t != "arows") return(x)
  p$use("as_rows")
  val(sprintf("as_rows(%s)", x$s), "rows")
}
to_vec <- function(x) if (x$t == "ints") val(sprintf("to_vector(%s)", x$s), "col") else x

# A form that is not there on whole columns, or not at all
fail <- function(cx, ...) {
  why <- sprintf(...)
  if (!is.null(cx$col)) stop(structure(class = c("no_column", "error", "condition"), list(message = why, call = NULL)))
  halt("%s, in `%s`", why, deparse1(cx$d$code))
}

stan_number <- function(x) {
  if (length(x) != 1L || is.na(x)) halt("a number in the model is missing")
  x <- x + 0
  if (is.infinite(x)) return(val(if (x > 0) "positive_infinity()" else "negative_infinity()"))
  if (x == round(x) && abs(x) < 1e9) return(val(sprintf("%d", as.integer(x)), "int", if (x < 0) 7 else 10))
  s <- Filter(function(s) as.numeric(s) == x, sprintf(c("%.6g", "%.15g", "%.17g"), x))[1L]
  val(s, "real", if (x < 0) 7 else 10)
}

# Functions that have a Stan function which takes one number or a whole vector
stan_unary <- c(exp = "exp", expm1 = "expm1", log = "log", log1p = "log1p", log2 = "log2", log10 = "log10", sqrt = "sqrt",
  abs = "abs", floor = "floor", ceiling = "ceil", trunc = "trunc", sin = "sin", cos = "cos", tan = "tan", asin = "asin",
  acos = "acos", atan = "atan", sinh = "sinh", cosh = "cosh", tanh = "tanh", asinh = "asinh", acosh = "acosh",
  atanh = "atanh", gamma = "tgamma", lgamma = "lgamma", loggam = "lgamma", digamma = "digamma", trigamma = "trigamma",
  ilogit = "inv_logit", expit = "inv_logit", plogis = "inv_logit", logit = "logit", qlogis = "logit", phi = "Phi", iprobit = "Phi",
  pnorm = "Phi", probit = "inv_Phi", qnorm = "inv_Phi", icloglog = "inv_cloglog", softplus = "log1p_exp")

# Functions written with other functions
stan_rewrites <- list(
  logfact = quote(lgamma(x + 1)), lfactorial = quote(lgamma(x + 1)), factorial = quote(gamma(x + 1)),
  cloglog = quote(log(-log1p(-x))), log_cosh = quote(abs(x) + log1p(exp(-2 * abs(x))) - log(2)), step = quote(x >= 0),
  sign = quote((x > 0) - (x < 0)), equals = quote(x == y), pow = quote(x^y), as.numeric = quote(x), as.double = quote(x),
  beta = quote(exp(lgamma(x) + lgamma(y) - lgamma(x + y))), lbeta = quote(lgamma(x) + lgamma(y) - lgamma(x + y))
)

stan_compare <- c("==" = 3, "!=" = 3, "<" = 4, "<=" = 4, ">" = 4, ">=" = 4)
stan_reducers <- c("sum", "mean", "prod", "max", "min", "inprod")

stan_expr <- function(e, p, cx) {
  if (is.numeric(e) || is.logical(e)) return(stan_number(e))
  if (is.name(e)) return(stan_symbol(as.character(e), p, cx))
  if (is.call(e[[1L]]) && identical(as.character(e[[1L]])[1:2], c("::", "stats"))) e[[1L]] <- e[[1L]][[3L]]
  fn <- call_name(e)
  if (fn %in% c("(", "{") && length(e) == 2L) return(stan_expr(e[[2L]], p, cx))
  if (fn == "[") return(stan_ref(e, p, cx))
  # a function that the user registered comes before one of the same name here
  own <- getOption("jaba.graph.custom_funs", list())[[fn]]
  if (!is.null(own)) return(stan_user_call(fn, own, e, p, cx))
  a <- as.list(if (fn == "ifelse") match.call(ifelse, e) else e)[-1L]
  go <- function(x) stan_expr(x, p, cx)
  if (length(a) == 1L && fn %in% c("+", "-")) {
    x <- to_vec(go(a[[1L]]))
    return(if (fn == "+") x else val(paste0("-", wrap(x, 8)), x$t, 7))
  }
  if (fn %in% c("+", "-", "*", "/", "^")) return(stan_arith(fn, as_rows(go(a[[1L]]), p), as_rows(go(a[[2L]]), p), cx))
  if (fn %in% names(stan_compare) || fn %in% c("&", "|", "!", "ifelse", "if", "%%", "%/%", "log_mix")) {
    x <- lapply(a, go)
    if (!all(vapply(x, one, NA))) fail(cx, "`%s` needs one number in each place", fn)
    s <- function(k, q) wrap(x[[k]], q)
    if (fn %in% names(stan_compare)) return(val(paste(s(1L, 5), fn, s(2L, 5)), "int", stan_compare[[fn]]))
    if (fn == "!") return(val(paste0("!", s(1L, 8)), "int", 7))
    if (fn %in% c("&", "|")) return(val(paste(s(1L, 3), strrep(fn, 2L), s(2L, 3)), "int", if (fn == "&") 2 else 1))
    if (fn == "log_mix") return(val(sprintf("log_mix(%s, %s, %s)", x[[1L]]$s, x[[2L]]$s, x[[3L]]$s)))
    if (fn %in% c("%%", "%/%")) {
      p$use(if (fn == "%%") "mod" else "floor_div")
      return(val(sprintf("%s(%s, %s)", if (fn == "%%") "mod" else "floor_div", x[[1L]]$s, x[[2L]]$s),
        if (x[[1L]]$t == "int" && x[[2L]]$t == "int") "int" else "real"))
    }
    if (length(x) != 3L) fail(cx, "`%s` needs a value for both cases", fn)
    return(val(sprintf("%s ? %s : %s", s(1L, 1), s(2L, 1), s(3L, 1)), if (x[[2L]]$t == x[[3L]]$t) x[[2L]]$t else "real", 0))
  }
  if (fn %in% names(stan_unary) && length(a) == 1L) {
    x <- to_vec(go(a[[1L]]))
    return(val(sprintf("%s(%s)", stan_unary[[fn]], x$s), if (x$t == "int") "real" else x$t))
  }
  if (fn %in% names(stan_rewrites)) {
    return(go(fill(stan_rewrites[[fn]], c("x", "y")[seq_along(a)], a)))
  }
  if (fn %in% c("pmin", "pmax") || fn %in% c("min", "max") && length(a) > 1L && !any(vapply(a, has_slice, NA))) {
    x <- lapply(a, function(x) to_vec(go(x)))
    f <- if (fn %in% c("pmin", "min")) "fmin" else "fmax"
    return(Reduce(function(x, y) val(sprintf("%s(%s, %s)", f, x$s, y$s), if (one(x)) if (one(y)) "real" else y$t else x$t), x))
  }
  if (fn %in% stan_reducers) return(stan_reduce(fn, a, p, cx))
  if (fn == "log_mix_k") {
    x <- lapply(a, go)
    if (x[[1L]]$t != "k" || !all(vapply(x[-1L], one, NA))) fail(cx, "mixture() needs one number for each component")
    return(val(sprintf("log_mix(%s, [%s]')", x[[1L]]$s, paste(vapply(x[-1L], `[[`, "", "s"), collapse = ", "))))
  }
  if (startsWith(fn, "lpdf_")) {
    if (!is.null(cx$col)) fail(cx, "one density per row")
    return(stan_density(list(dist = substring(fn, 6L), args = a[-1L]), a[[1L]], p, cx))
  }
  if (fn == ".quad_form_diag") {
    x <- lapply(a, go)
    return(val(sprintf("quad_form_diag(%s, %s)", x[[1L]]$s, x[[2L]]$s), "mat"))
  }
  f <- p$user_fun(e[[1L]])
  if (!is.null(f)) return(stan_user_call(fn, f, e, p, cx))
  if (is.null(cx$in_fun) && all(all.vars(e) %in% c(names(p$inputs), cx$d$index_names))) return(go(stan_fold(e, p, cx)))
  fail(cx, "`%s()` has no counterpart in Stan", deparse1(e[[1L]]))
}

# Is a function that takes one number applied to a range? A function of the user counts when its body works element by element:
# share(x) = x / sum(x) does not
by_number <- function(e, p) {
  fn <- call_name(e)
  if (!is.call(e) || fn %in% c("[", stan_reducers)) return(FALSE)
  one_number <- c(names(stan_compare), "&", "|", "!", "ifelse", "%%", "%/%")
  whole <- c("+", "-", "*", "/", "^", "(", names(stan_unary), names(stan_rewrites), "pmin", "pmax")
  f <- getOption("jaba.graph.custom_funs", list())[[fn]] %||% if (!fn %in% c(whole, one_number)) p$user_fun(e[[1L]])
  used <- function(b) if (is.call(b)) c(call_name(b), unlist(lapply(as.list(b)[-1L], used)))
  alone <- if (is.null(f)) fn %in% one_number else
    !is.primitive(f) && all(used(body(f)) %in% c(whole, one_number, "{", "<-", "=", "return"))
  alone && has_slice(e) || any(vapply(as.list(e)[-1L], by_number, NA, p = p))
}

# e with its ranges replaced by one element after the other
each_element <- function(e) {
  K <- 1L
  pick <- function(e, k) {
    if (is_range(e)) {
      if (!is.numeric(e[[2L]]) || !is.numeric(e[[3L]])) halt("a function of a range that differs between rows is not supported")
      K <<- max(K, e[[3L]] - e[[2L]] + 1L)
      return(e[[2L]] + k - 1L)
    }
    if (!is.call(e) || call_name(e) %in% stan_reducers) return(e)
    for (j in seq_along(e)[-1L]) if (!is_empty(e[[j]])) e[[j]] <- pick(e[[j]], k)
    e
  }
  first <- pick(e, 1L)
  c(list(first), lapply(seq_len(K)[-1L], function(k) pick(e, k)))
}

has_slice <- function(e) is.call(e) && (is_range(e) || any(vapply(as.list(e)[-1L], has_slice, NA)))

stan_symbol <- function(v, p, cx) {
  if (v %in% names(cx$local)) return(val(p$id(v), cx$local[[v]]))
  if (v %in% c(cx$d$index_names, cx$states)) {
    if (identical(v, cx$col)) fail(cx, "the row number itself")
    return(val(if (v %in% cx$states) v else p$id(v), "int"))
  }
  store <- p$store[[v]]
  if (is.null(store)) halt("`%s` in `%s` has no value", v, deparse1(cx$d$code))
  if (store %in% c("int", "real")) {
    p$used <- union(p$used, v)
    return(val(p$id(v), store))
  }
  # a variable with one element that is indexed elsewhere, or a whole vector
  if (prod(p$dims[[v]]) == 1L) return(stan_ref(as.call(c(list(as.name("["), as.name(v)), rep(1L, length(p$dims[[v]])))), p, cx))
  stan_ref(as.call(c(list(as.name("["), as.name(v)), lapply(p$dims[[v]], function(n) call(":", 1L, n)))), p, cx)
}

stan_arith <- function(op, x, y, cx) {
  x <- to_vec(x)
  y <- to_vec(y)
  prec <- c("+" = 5, "-" = 5, "*" = 6, "/" = 6, "^" = 8)[[op]]
  if (one(x) && one(y)) {
    # 1 / 2 is 0 for two integers in Stan
    if (op == "/" && x$t == "int" && y$t == "int") {
      x <- if (grepl("^[0-9]+$", x$s)) val(paste0(x$s, ".0")) else val(paste("1.0 *", wrap(x, 7)), "real", 6)
    }
    t <- if (x$t == "int" && y$t == "int" && !op %in% c("/", "^")) "int" else "real"
    dot <- ""
  } else {
    if (!one(x) && !one(y) && x$t != y$t) fail(cx, "values of different shapes")
    t <- if (one(x)) y$t else x$t
    dot <- if (!one(x) && !one(y) && op == "*" || !one(y) && op == "/" || op == "^") "." else ""
  }
  left <- wrap(x, if (op == "^") 9 else prec)
  # a - (b - c) and a * (b / c) keep their parentheses
  val(paste0(left, " ", dot, op, " ", wrap(y, if (op == "^") 8 else prec + 1)), t, prec)
}

# sum(), prod(), ... over the elements that a row reads
stan_reduce <- function(fn, a, p, cx) {
  if (fn == "inprod") return(stan_reduce("sum", list(call("*", a[[1L]], a[[2L]])), p, cx))
  if (any(vapply(a, by_number, NA, p = p))) {
    # sum(ifelse(flag == 1, x[i, 1:2], 0)): Stan has no such function of a vector, so the elements are written out
    a <- unlist(lapply(a, each_element), recursive = FALSE)
    if (fn == "mean") return(stan_arith("/", stan_reduce("sum", a, p, cx), stan_number(length(a)), cx))
  }
  first <- strip(a[[1L]])
  if (fn == "sum" && length(a) == 1L && call_name(first) == "*") {
    x <- lapply(as.list(first)[-1L], function(z) as_rows(to_vec(stan_expr(z, p, cx)), p))
    t <- paste(x[[1L]]$t, x[[2L]]$t)
    s <- vapply(x, `[[`, "", "s")
    if (t == "k k") return(val(sprintf("dot_product(%s, %s)", s[1L], s[2L])))
    if (t == "rows rows") return(val(sprintf("rows_dot_product(%s, %s)", s[1L], s[2L]), "col"))
    if (t == "rows k") return(val(paste(wrap(x[[1L]], 6), "*", wrap(x[[2L]], 7)), "col", 6))
    if (t == "k rows") return(val(paste(wrap(x[[2L]], 6), "*", wrap(x[[1L]], 7)), "col", 6))
  }
  each <- lapply(a, function(z) {
    x <- stan_expr(z, p, cx)
    if (one(x)) return(x)
    if (!x$t %in% c("k", "mat")) fail(cx, "`%s()` over the elements of every row", fn)
    val(sprintf("%s(%s)", fn, x$s))
  })
  if (length(each) > 1L && fn == "mean") fail(cx, "`mean()` takes one argument")
  Reduce(function(x, y) switch(fn, sum = val(paste(x$s, "+", wrap(y, 6)), "real", 5),
    prod = val(paste(wrap(x, 6), "*", wrap(y, 7)), "real", 6),
    val(sprintf("f%s(%s, %s)", fn, x$s, y$s))), each)
}

# x[...]. Every index is fixed in the row ("f"), different in every row of the column ("r"), or a range ("k")
stan_ref <- function(e, p, cx) {
  v <- as.character(e[[2L]])
  dims <- p$dims[[v]]
  store <- p$store[[v]]
  ix <- as.list(e)[-(1:2)]
  if (is.null(store)) halt("`%s` in `%s` has no value", v, deparse1(cx$d$code))
  if (length(ix) != length(dims)) fail(cx, "`%s` has %d dimensions", v, length(dims))
  id <- p$id(v)
  p$used <- union(p$used, v)
  if (store %in% c("int", "real")) return(val(id, store))
  how <- lapply(seq_along(ix), function(a) {
    x <- ix[[a]]
    if (is_empty(x) || is_whole(x, dims[a])) return(c("", "k"))
    if (is_range(x)) {
      ends <- lapply(as.list(x)[-1L], stan_index, p = p, cx = cx)
      if (any(vapply(ends, `[`, "", 2L) == "r")) fail(cx, "a range that differs between rows")
      return(c(paste(ends[[1L]][1L], ends[[2L]][1L], sep = ":"), "k"))
    }
    if (!is.null(cx$col) && identical(x, as.name(cx$col))) {
      if (!loop_is_full(cx$d, cx$col, dims[a])) fail(cx, "a part of the rows")
      return(c(cx$rows %||% "", "r"))
    }
    # person in theta[person[i]] is one of 1:N, as its declaration will say
    col <- if (call_name(x) == "[" && all(vapply(as.list(x)[-(1:2)], is.name, NA))) as.character(x[[2L]])
    if (!is.null(col) && is.null(p$index_of[[col]])) p$index_of[[col]] <- list(v, a)
    stan_index(x, p, cx)
  })
  at <- vapply(how, `[`, "", 1L)
  kind <- paste(vapply(how, `[`, "", 2L), collapse = "")
  # x[i, , 3], without the trailing empty places
  put <- function() {
    if (!any(nzchar(at))) return(id)
    sprintf("%s[%s]", id, paste(at[seq_len(max(which(nzchar(at))))], collapse = ", "))
  }
  vec <- function(t) val(sprintf("to_vector(%s)", put()), t)
  turned <- function(t) val(paste0(put(), "'"), t, 9)
  no <- function() fail(cx, "`%s` has no simple form", deparse1(e))
  if (!grepl("[rk]", kind)) return(val(put(), if (startsWith(store, "int")) "int" else "real"))
  n_r <- lengths(regmatches(kind, gregexpr("r", kind)))
  if (n_r > 1L) no()
  switch(store,
    vec = val(put(), if (kind == "r") "col" else "k"),
    ints = if (kind == "r") val(put(), "ints") else vec("k"),
    mat = switch(kind, fk = turned("k"), kf = val(put(), "k"), kk = val(put(), "mat"), rf = val(put(), "col"), fr = turned("col"),
      rk = val(put(), "rows"), no()),
    avec = switch(kind, fk = val(put(), "k"), kf = vec("k"), rf = vec("col"), fr = val(put(), "col"), rk = val(put(), "arows"),
      no()),
    int2 = switch(kind, fk = , kf = vec("k"), rf = , fr = val(put(), "ints"), rk = val(sprintf("to_matrix(%s)", put()), "rows"),
      no()),
    amat = switch(kind, ffk = turned("k"), fkf = val(put(), "k"), kff = vec("k"), fkk = val(put(), "mat"), rff = vec("col"),
      frf = val(put(), "col"), kfk = val(sprintf("to_matrix(%s)", put()), "mat"), kkf = {
        if (any(nzchar(at[1:2]))) no()
        p$use("last_slice")
        val(sprintf("last_slice(%s, %s)", id, at[3L]), "mat")
      }, no()),
    avec2 = switch(kind, ffk = val(put(), "k"), kff = , fkf = vec("k"), rff = , frf = vec("col"), ffr = val(put(), "col"),
      frk = , rfk = val(put(), "arows"), no()),
    int3 = switch(kind, ffk = , fkf = , kff = vec("k"), rff = , frf = , ffr = val(put(), "ints"), no()),
    no()
  )
}

# An index: one integer in the row, or one for every row of the column
stan_index <- function(x, p, cx) {
  if (!is.null(cx$in_fun)) fail(cx, "an index")
  plain <- is.numeric(x) || is.name(x) || call_name(x) == "[" || any(all.vars(x) %in% c(cx$states)) ||
    call_name(x) %in% c("+", "-") && !any(vapply(as.list(x)[-1L], is.call, NA))
  if (!plain) x <- stan_fold(x, p, cx)
  out <- stan_expr(x, p, cx)
  if (!out$t %in% c("int", "ints")) fail(cx, "the index `%s` is not a whole number", deparse1(x))
  c(out$s, if (out$t == "int") "f" else "r")
}

# Does the loop over index `v` of statement `d` run over 1:n?
loop_is_full <- function(d, v, n) {
  r <- range(d$grid[, v])
  r[1L] == 1L && r[2L] == n
}

# An expression of data that Stan has no function for: compute it here, one value for every row, and pass it as data
stan_fold <- function(e, p, cx) {
  if (!all(all.vars(e) %in% c(names(p$inputs), cx$d$index_names))) {
    fail(cx, "`%s` has no counterpart in Stan", deparse1(e))
  }
  own <- intersect(cx$d$index_names, all.vars(e))
  x <- eval_rows(e, cx$d, p$fun_env)
  if (any(lengths(x) != 1L)) halt("`%s` must give one number in every row", deparse1(e))
  x <- unlist(x)
  if (any(is.nan(x))) halt("`%s` is not a number in some rows", deparse1(e))
  key <- paste(cx$d$id, deparse1(e))
  if (is.null(p$folded[[key]])) {
    size <- vapply(own, function(v) max(cx$d$grid[, v]), 1L)
    first <- !duplicated(cx$d$grid[, own, drop = FALSE])
    out <- if (length(own) == 0L) x[1L] else array(NA_real_, size)
    if (length(own) > 0L) out[cx$d$grid[first, own, drop = FALSE]] <- x[first]
    p$folded[[key]] <- p$add_data(paste0(cx$d$target, "_x"), if (length(own) == 1L) as.vector(out) else out)
  }
  v <- as.name(p$folded[[key]])
  if (length(own) == 0L) v else as.call(c(list(as.name("["), v), lapply(own, as.name)))
}

# The value of an expression of data in every row
eval_rows <- function(e, d, env) {
  number <- function(x) if (is.logical(x)) x else as.numeric(x)
  if (length(d$index_names) == 0L) return(list(number(eval(e, env))))
  lapply(seq_len(d$n_rows), function(r) number(eval(e, stats::setNames(as.list(d$grid[r, ]), d$index_names), env)))
}

# A function of the user becomes a function of the program. Each statement of its body must have a counterpart in Stan
stan_user_call <- function(fn, f, e, p, cx) {
  if (!is.null(cx$col)) fail(cx, "a function of the user")
  bad <- function(why) halt("the function `%s()` cannot be written in Stan: %s", fn, why)
  if (is.primitive(f) || "..." %in% names(formals(f))) bad("its arguments or its body are not plain R code")
  given <- as.list(match.call(f, e))[-1L]
  args <- names(formals(f))
  args <- lapply(stats::setNames(nm = args), function(a) if (is.null(given[[a]])) formals(f)[[a]] else given[[a]])
  if (any(vapply(args, is_empty, NA))) bad("an argument has no value")
  x <- lapply(args, stan_expr, p = p, cx = cx)
  if (!all(vapply(x, function(z) z$t %in% c("int", "real", "k"), NA))) bad("an argument is not a number or a vector")
  # the ending keeps it apart from a function of Stan with the same name
  name <- paste0(p$id(fn), "_fun")
  types <- vapply(x, function(z) if (z$t == "k") "k" else "real", "")
  key <- paste(name, paste(types, collapse = " "))
  if (is.null(p$written[[key]])) {
    local <- stats::setNames(as.list(types), names(args))
    word <- c(real = "real", int = "real", k = "vector")
    lines <- character()
    inside <- function(b) tryCatch(stan_expr(b, p, list(d = list(code = b), local = local, in_fun = TRUE)),
      error = function(err) bad(sub("^jaba.nuts: ", "", conditionMessage(err))))
    body <- if (call_name(body(f)) == "{") as.list(body(f))[-1L] else list(body(f))
    for (k in seq_along(body)) {
      b <- body[[k]]
      last <- k == length(body)
      if (call_name(b) %in% c("<-", "=") && is.name(b[[2L]]) && !last) {
        to <- as.character(b[[2L]])
        z <- inside(b[[3L]])
        lines <- c(lines, sprintf("  %s%s = %s;", if (is.null(local[[to]])) paste0(word[[z$t]], " ") else "", p$id(to), z$s))
        if (is.null(local[[to]])) local[[to]] <- if (z$t == "int") "real" else z$t
      } else if (last) {
        z <- inside(if (call_name(b) == "return") b[[2L]] else b)
        if (!one(z)) bad("it does not give one number")
        lines <- c(lines, sprintf("  return %s;", z$s))
      } else {
        bad(sprintf("no rule for `%s`", deparse1(b)))
      }
    }
    p$written[[key]] <- c(sprintf("real %s(%s) {", name, paste(word[types], vapply(names(args), p$id, ""), collapse = ", ")),
      lines, "}")
  }
  val(sprintf("%s(%s)", name, paste(vapply(x, `[[`, "", "s"), collapse = ", ")))
}
