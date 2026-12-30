# The lines of the program: parameters, computed quantities and densities

# Runs `f`; when a form does not exist on whole columns, puts the program back as it was and gives NULL
attempt <- function(p, f) {
  keep <- mget(c("used", "sizes_used", "funs", "extra", "folded", "written", "index_of", "store", "dims"), envir = p)
  tryCatch(f(), no_column = function(err) {
    list2env(keep, envir = p)
    NULL
  })
}

loop_head <- function(p, d, i, rows = NULL) {
  if (!is.null(rows)) return(sprintf("for (%s in %s) ", p$id(i), rows))
  sprintf("for (%s in %d:%s) ", p$id(i), min(d$grid[, i]), p$loop_size(d, i))
}

loop_heads <- function(p, d, over, rows = NULL) paste(vapply(over, function(i) loop_head(p, d, i, rows), ""), collapse = "")

# One line for all rows of a statement. write(cx) gives the code at `cx`
stan_over_rows <- function(p, d, rows, write) {
  if (length(d$index_names) == 0L) return(write(list(d = d)))
  n <- vapply(d$index_names, function(i) length(unique(d$grid[, i])), 1L)
  if (prod(n) != d$n_rows) halt("the rows of `%s` do not form a full table", deparse1(d$code))
  # the elements of a vector are next to each other in its last axis, those of a matrix in its first
  over <- if (startsWith(p$store[[d$target]] %||% "", "avec")) rev(d$index_names) else d$index_names
  for (i in over) {
    out <- attempt(p, function() paste0(loop_heads(p, d, setdiff(d$index_names, i)), write(list(d = d, col = i, rows = rows))))
    if (!is.null(out)) return(out)
  }
  paste0(loop_heads(p, d, d$index_names, rows), write(list(d = d)))
}

# ---- densities ----

# Rows of an observed variable with an answer: NULL for all, or the name of an array with their numbers
stan_rows <- function(p, d) {
  if (d$kind != "lik") return(NULL)
  at <- p$ir$gid0[d$id] + seq_len(d$n_rows)
  seen <- p$ir$row_obs[at]
  if (all(seen)) return(NULL)
  v <- d$target
  own <- which(is.na(p$inputs[[v]]))
  half <- setdiff(which(p$ir$def[[v]] %in% at[!seen]), own)
  if (length(half) > 0L) {
    halt("a row of `%s` has some values and misses others; leave the row out, or write it in long format", v)
  }
  r <- p$ir$reads
  r <- r[r$var == v & r$elem %in% own, ]
  if (any(!p$ir$row_decl[r$row] %in% which(vapply(p$ir$decls, function(x) identical(x$dist, "dinterval"), NA)))) {
    halt("`%s` has missing values and another variable reads it. Leave out the rows without `%s`", v, v)
  }
  if (!any(seen)) return(FALSE)
  if (length(d$index_names) != 1L) halt("missing values of `%s` need the long format", v)
  key <- paste(v, "rows")
  if (is.null(p$folded[[key]])) p$folded[[key]] <- p$add_data(paste0(sub("^.jaba_ll", "ll", v), "_obs"),
    array(d$grid[seen, 1L], sum(seen)), note = "rows with an answer")
  p$used <- union(p$used, p$folded[[key]])
  p$folded[[key]]
}

# A covariate without a value would make the density of its row NaN, so such a row must have no answer either. A computed
# quantity that reads one has no value itself. `more`: other expressions of the statement
stan_check_reads <- function(p, d, rows, more = list()) {
  gone <- logical(d$n_rows)
  for (e in c(decl_parts(d)[-1L], more)) walk_refs(e, function(r, in_index, group) {
    v <- ref_name(r)
    if (is.null(p$missing[[v]]) || v == d$target) return()
    gone <<- gone | vapply(eval_rows(r, d, list2env(p$missing[v], parent = p$fun_env)), any, NA)
  })
  if (!any(gone)) return(invisible())
  if (d$type == "determ") {
    if (is.null(p$missing[[d$target]])) p$missing[[d$target]] <- array(FALSE, p$dims[[d$target]])
    p$missing[[d$target]][p$ir$def[[d$target]] %in% (p$ir$gid0[d$id] + which(gone))] <- TRUE
    return(invisible())
  }
  keep <- if (is.null(rows)) seq_len(d$n_rows) else match(p$extra[[rows]], d$grid[, 1L])
  if (any(gone[keep])) halt("`%s` reads missing values of the data", deparse1(d$code))
}

stan_statement <- function(p, d) {
  if (d$dist %in% c("dflat", "dhalfflat")) return(character())
  if (d$dist == "dinterval") return(stan_censored(p, d))
  rows <- stan_rows(p, d)
  if (isFALSE(rows)) return(character())
  stan_check_reads(p, d, rows)
  if (d$kind == "lik") stan_check_inside(p, d)
  i <- d$index_names
  # the same distribution for every element of a matrix
  if (length(i) == 2L && p$store[[d$target]] == "mat" && !any(i %in% vars_in(c(d$args, list(d$lower, d$upper))))) {
    plain <- identical(as.list(d$lhs)[-(1:2)], lapply(i, as.name)) &&
      all(vapply(1:2, function(a) loop_is_full(d, i[a], p$dims[[d$target]][a]), NA))
    whole <- val(sprintf("to_vector(%s)", p$id(d$target)), "col")
    if (plain) out <- attempt(p, function() paste0("target += ", stan_density(d, whole, p, list(d = d, col = ".all"))$s, ";"))
    if (plain && !is.null(out)) return(out)
  }
  out <- stan_over_rows(p, d, rows, function(cx) paste0("target += ", stan_density(d, d$lhs, p, cx)$s, ";"))
  # an answer outside bounds that depend on a parameter is impossible
  open <- d$kind == "lik" && !all(vars_in(list(d$lower, d$upper)) %in% c(names(p$inputs), i))
  if (open) {
    test <- c(if (!is.null(d$lower)) call("<", d$lhs, d$lower), if (!is.null(d$upper)) call(">", d$lhs, d$upper))
    test <- vapply(test, function(e) stan_expr(e, p, list(d = d))$s, "")
    out <- c(out, sprintf("%sif (%s) target += negative_infinity();", loop_heads(p, d, i, rows), paste(test, collapse = " || ")))
  }
  out
}

# Answers outside bounds that are known have density 0: the model does not fit its data
stan_check_inside <- function(p, d) {
  known <- c(names(p$inputs), d$index_names)
  y <- p$inputs[[d$target]]
  if (is.null(y) || d$n_rows != length(y)) return()
  for (side in c("lower", "upper")) {
    e <- d[[side]]
    if (is.null(e) || !all(all.vars(e) %in% known)) next
    b <- unlist(eval_rows(e, d, p$fun_env))
    out <- which(if (side == "lower") y < b else y > b)
    if (length(out) > 0L) halt("`%s[%d]` is outside its `%s` bound", d$target, out[1L], side)
  }
}

# censor(): an answer beyond a limit counts as the probability of being beyond it
stan_censored <- function(p, d) {
  y <- as.character(d$args$t[[2L]])
  code <- p$inputs[[d$target]]
  limits <- d$args$c
  from <- Filter(function(x) x$target == y && x$type == "stoch", p$decls)[[1L]]
  if (!is.null(from$lower) || !is.null(from$upper)) halt("`%s` has both censor() and bounds", y)
  out <- character()
  for (side in c(0, 2)) {
    at <- which(code == side)
    if (length(at) == 0L) next
    rows <- p$add_data(paste0(y, if (side == 0) "_low" else "_high"), array(at, length(at)),
      note = sprintf("rows at or beyond the %s limit", if (side == 0) "lower" else "upper"))
    p$used <- union(p$used, rows)
    stan_check_reads(p, from, rows)
    limit <- limits
    limit[[4L]] <- if (side == 0) 1L else 2L
    part <- if (side == 0) "lcdf" else "lccdf"
    out <- c(out, stan_over_rows(p, from, rows, function(cx) paste0("target += ", stan_density(from, limit, p, cx, part)$s, ";")))
  }
  out
}

# ---- computed quantities ----

# The left side of an assignment. to_vector(x[, j, k]) and x[i]' are values, not places
stan_place <- function(e, p, cx) {
  s <- stan_expr(e, p, cx)$s
  if (grepl("^to_vector\\(|'$", s)) fail(cx, "`%s` is not a place", deparse1(e))
  s
}

stan_computed <- function(p, d) {
  v <- d$target
  stan_check_reads(p, d, NULL)
  id <- p$id(v)
  own <- !is.null(p$g$nodes[[v]]) && p$g$nodes[[v]]$op == "~"
  scalar <- p$store[[v]] == "real"
  type <- stan_type(p$store[[v]], vapply(seq_along(p$dims[[v]]), function(a) if (scalar) "" else p$size(v, a), ""))
  new <- !v %in% p$declared
  p$declared <- union(p$declared, v)
  # the whole variable in one statement
  only <- sum(vapply(p$decls, function(x) x$target == v, NA)) == 1L
  whole <- only && (length(d$index_names) == 0L || length(p$dims[[v]]) == 1L && d$n_rows == p$dims[[v]])
  value <- function(cx) {
    x <- to_vec(stan_expr(d$rhs, p, cx))
    if (!is.null(cx$col) && one(x)) x$s <- sprintf("rep_vector(%s, %s)", x$s, p$size(v, 1L))
    if (!is.null(cx$col) && !one(x) && x$t != "col") fail(cx, "values of this shape")
    x$s
  }
  line <- stan_over_rows(p, d, NULL, function(cx) {
    if (!is.null(cx$col) && !whole && one(stan_expr(d$rhs, p, cx))) fail(cx, "one number for a part of a column")
    sprintf("%s = %s;", stan_place(d$lhs, p, cx), value(cx))
  })
  start <- paste0(id, " = ")
  line <- if (whole && startsWith(line, start)) paste(type, line) else c(if (new) sprintf("%s %s;", type, id), line)
  if (!own) return(line)
  # a variable of the user that is not a parameter itself: tie() or fix()
  p$derived <- c(p$derived, line)
  character()
}

# ---- parameters ----

stan_parameter <- function(p, v) {
  ds <- Filter(function(d) d$target == v && d$type == "stoch", p$decls)
  dist <- unique(vapply(ds, `[[`, "", "dist"))
  n <- p$dims[[v]]
  size <- function(a) p$size(v, a)
  id <- p$id(v)
  as_is <- function(x) if (p$store[[v]] == "real") as.vector(x) else x
  put <- function(type, value = as_is, name = id, made = NULL) {
    p$params[[v]] <- list(name = name, decl = sprintf("%s %s;", type, name), made = made, value = value)
  }
  if (identical(dist, "dlkj")) return(put(sprintf("corr_matrix[%s]", size(1L))))
  if (all(dist %in% c("dwish", "dinvwish"))) return(put(sprintf("cov_matrix[%s]", size(1L))))
  store <- p$store[[v]]
  est <- jaba.graph::ir_est_elems(p$ir, v)
  sizes <- vapply(seq_along(n), function(a) if (store == "real") "" else size(a), "")

  # one prior line for the free elements: b[b_free_a1[i]] ~ ...; the same line fills them in
  from_line <- function() {
    d <- ds[[1L]]
    p$declared <- union(p$declared, v)
    c(sprintf("%s %s;", stan_type(store, sizes), id), stan_over_rows(p, d, NULL, function(cx) {
      sprintf("%s = %s;", stan_place(d$lhs, p, cx), if (is.null(cx$col)) sprintf("%s[%s]", free, p$id(d$index_names)) else free)
    }))
  }
  # `v` as a whole, made of free elements at `at` (a vector or a matrix of positions) and constants
  assemble <- function(at, from) {
    where <- arrayInd(as.vector(at), n)
    first <- NULL
    ix <- vapply(seq_along(n), function(a) {
      x <- p$add_data(paste0(v, c("_row", "_col", "_layer")[a]), array(as.integer(where[, a]), dim(at) %||% length(at)),
        if (!is.null(first)) lapply(seq_along(dim(at) %||% 1L), function(k) list(first, k)))
      first <<- first %||% x
      p$used <- union(p$used, x)
      x
    }, "")
    p$declared <- union(p$declared, v)
    i <- c(p$loop_name("n"), p$loop_name("m"))[seq_along(dim(at) %||% 1L)]
    heads <- sprintf("for (%s in 1:%s) ", i, vapply(seq_along(i), function(a) p$size(ix[1L], a), ""))
    i <- paste(i, collapse = ", ")
    list(count = p$size(ix[1L], 1L), lines = c(sprintf("%s %s;", stan_type(store, sizes), id),
      sprintf("%s%s[%s] = %s;", paste(heads, collapse = ""), id, paste(sprintf("%s[%s]", ix, i), collapse = ", "),
        sprintf(from, i))))
  }

  ord <- p$ordered[[v]]
  if (!is.null(ord)) {
    low <- ds[[1L]]$lower %||% if (is.finite(jaba.graph::ir_dist_support(dist)[1L])) 0
    high <- if (dist == "dunif") TRUE else ds[[1L]]$upper %||% if (is.finite(jaba.graph::ir_dist_support(dist)[2L])) 1
    if (!is.null(high)) halt("ordered() with an upper bound on `%s` is not supported", v)
    if (any(ds[[1L]]$index_names %in% all.vars(low))) halt("ordered() needs one lower bound for all of `%s`", v)
    type <- if (is.null(low)) "ordered" else "positive_ordered"
    zero <- is.null(low) || identical(as.numeric(if (is.numeric(low)) low else 1), 0)
    if (is.null(ord$blocks) && zero && (length(n) == 1L || (ord$axis %||% 2L) == length(n))) {
      arr <- if (length(n) > 1L) sprintf("array[%s] ", paste(sizes[-length(n)], collapse = ", ")) else ""
      return(put(sprintf("%s%s[%s]", arr, type, sizes[length(n)])))
    }
    at <- do.call(rbind, ord$blocks %||% jaba.graph::ordered_blocks(n, axis = ord$axis))
    raw <- p$new_name(paste0(id, "_raw"))
    shift <- if (zero) "" else paste0(wrap(stan_expr(stan_inline(p, low), p, list(d = ds[[1L]])), 5), " + ")
    made <- assemble(at, paste0(gsub("%", "%%", shift, fixed = TRUE), raw, "[%s]"))
    first <- if (zero) 0 else NA
    return(put(sprintf("array[%s] %s[%d]", made$count, type, ncol(at)), name = raw, made = made$lines, value = function(x) {
      if (is.na(first)) first <- as.numeric(eval(low, p$fun_env))
      array(as.vector(x)[at] - first, dim(at))
    }))
  }

  if (identical(dist, "ddirch")) {
    if (length(est) == prod(n)) {
      arr <- if (length(n) > 1L) sprintf("array[%s] ", paste(sizes[-length(n)], collapse = ", ")) else ""
      return(put(sprintf("%ssimplex[%s]", arr, sizes[length(n)])))
    }
    at <- matrix(est, ncol = n[length(n)])
    free <- p$new_name(paste0(id, "_free"))
    made <- assemble(at, paste0(free, "[%s]"))
    return(put(sprintf("array[%s] simplex[%s]", made$count, sizes[length(n)]), name = free, made = made$lines,
      value = function(x) array(as.vector(x)[at], dim(at))))
  }

  whole <- length(est) == prod(n)
  limits <- stan_limits(p, ds, v, if (whole) store else "vec")
  if (whole) return(put(stan_type(store, sizes, limits)))
  # fix() holds some elements
  free <- p$new_name(paste0(id, "_free"))
  if (length(ds) == 1L && length(ds[[1L]]$index_names) == 1L && ds[[1L]]$n_rows == length(est)) {
    d <- ds[[1L]]
    at <- eval(d$lhs, grid_of(d), list2env(stats::setNames(list(array(seq_len(prod(n)), n)), v), parent = p$fun_env))
    return(put(sprintf("vector%s[%s]", limits, p$loop_size(d, d$index_names)), name = free, made = from_line(),
      value = function(x) array(as.vector(x)[at], length(at))))
  }
  made <- assemble(est, paste0(free, "[%s]"))
  put(sprintf("vector%s[%s]", limits, made$count), name = free, made = made$lines,
    value = function(x) array(as.vector(x)[est], length(est)))
}

# <lower = , upper = > of a parameter: the range of its distribution, and the bounds of its statement
stan_limits <- function(p, ds, v, store) {
  d <- ds[[1L]]
  own <- jaba.graph::ir_dist_support(d$dist)
  own <- list(lower = if (is.finite(own[1L])) own[1L], upper = if (is.finite(own[2L])) own[2L])
  if (d$dist == "dunif") own <- list(lower = d$args$min, upper = d$args$max)
  b <- list(lower = d$lower %||% own$lower, upper = d$upper %||% own$upper)
  b <- Filter(Negate(is.null), b)
  if (length(b) == 0L) return("")
  if (length(ds) > 1L) halt("the bounds of `%s` come from several statements", v)
  no <- function(e) halt("the bound `%s` of `%s` has a form that a Stan declaration does not take", deparse1(e), v)
  text <- vapply(names(b), function(side) {
    # only parameters can stand here, no computed quantities
    e <- stan_inline(p, b[[side]])
    i <- intersect(d$index_names, all.vars(e))
    if (length(i) == 0L) return(wrap(stan_expr(e, p, list(d = d)), 5))
    if (length(i) == 2L && store == "mat") {
      # a matrix of bounds
      if (all(all.vars(e) %in% c(names(p$inputs), i))) e <- stan_fold(e, p, list(d = d))
      kept <- if (call_name(e) == "[" && identical(as.list(e)[-(1:2)], lapply(d$index_names, as.name))) p$store[[ref_name(e)]]
      if (!isTRUE(kept %in% c("mat", "int2"))) no(e)
      return(sprintf(if (kept == "mat") "%s" else "to_matrix(%s)", stan_whole(p, e)))
    }
    if (length(i) != 1L || !store %in% c("vec", "mat")) no(e)
    x <- attempt(p, function() to_vec(stan_expr(e, p, list(d = d, col = i))))
    if (is.null(x) && all(all.vars(e) %in% c(names(p$inputs), i))) {
      x <- to_vec(stan_expr(stan_fold(e, p, list(d = d)), p, list(d = d, col = i)))
    }
    if (is.null(x) || x$t != "col") no(e)
    if (store == "vec") return(wrap(x, 5))
    if (i == d$index_names[1L]) sprintf("rep_matrix(%s, %s)", x$s, p$size(v, 2L)) else
      sprintf("rep_matrix(%s', %s)", wrap(x, 9), p$size(v, 1L))
  }, "")
  sprintf("<%s>", paste(names(text), "=", text, sep = "", collapse = ", "))
}

stan_whole <- function(p, e) {
  v <- as.character(e[[2L]])
  p$used <- union(p$used, v)
  p$id(v)
}

# Computed quantities replaced by their formulas
stan_inline <- function(p, e) {
  target <- vapply(p$decls, `[[`, "", "target")
  made <- p$decls[vapply(p$decls, function(d) d$type == "determ" && sum(target == d$target) == 1L, NA)]
  names(made) <- vapply(made, `[[`, "", "target")
  go <- function(e) {
    if (is.name(e) && !is.null(made[[as.character(e)]])) return(go(made[[as.character(e)]]$rhs))
    if (!is.call(e)) return(e)
    d <- if (call_name(e) == "[") made[[as.character(e[[2L]])]]
    if (!is.null(d)) return(go(fill(d$rhs, d$index_names, as.list(e)[-(1:2)])))
    for (k in seq_along(e)[-1L]) if (!is_empty(e[[k]])) e[[k]] <- go(e[[k]])
    e
  }
  go(e)
}
