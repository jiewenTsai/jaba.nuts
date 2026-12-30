# A graph as a Stan program. jaba.graph compiles the model to statements with every index written out,
# y[i] ~ dbern(prob = ilogit(a[item[i]] * (theta[person[i]] - b[item[i]]))). Each statement becomes one line of Stan,
# on whole columns where Stan has such a form and in a loop otherwise

`%||%` <- function(x, y) if (is.null(x)) y else x
halt <- function(...) stop("jaba.nuts: ", sprintf(...), call. = FALSE)
# the columns of loop indexes of a statement, and the variable that a reference reads
grid_of <- function(d) as.list(as.data.frame(d$grid))
ref_name <- function(r) as.character(if (is.name(r)) r else r[[2L]])
# names in an expression replaced by other expressions
fill <- function(e, names, by) do.call(substitute, list(e, stats::setNames(by, names)))

# Words that Stan does not take as a name
stan_words <- c("target", "lower", "upper", "offset", "multiplier", "real", "int", "for", "in", "while", "if", "else", "break",
  "continue",
  "return", "void", "print", "reject", "profile", "fatal_error", "true", "false", "functions", "data", "parameters", "model",
    "generated",
  "quantities", "transformed", "var", "array", "vector", "row_vector", "matrix", "complex", "complex_vector", "complex_row_vector",
  "complex_matrix", "tuple", "simplex", "unit_vector", "sum_to_zero_vector", "ordered", "positive_ordered", "corr_matrix",
    "cov_matrix",
  "cholesky_factor_corr", "cholesky_factor_cov", "column_stochastic_matrix", "row_stochastic_matrix", "sum_to_zero_matrix",
    "jacobian",
  "struct", "typedef", "export", "extern", "static", "auto", "fvar", "repeat", "until", "then", "STAN_MAJOR", "STAN_MINOR",
    "STAN_MATH_MAJOR")

stan_discrete <- c("dbern", "dbin", "dpois", "dnegbin", "dzipois", "dcat", "dcatlogit", "dordlogit", "dordprobit", "dpcm", "dtppcm")

# Everything the program and the reading of its draws need:
#   code, data   text of the program, and its data
#   pars         the variables of the user that are sampled, with their dimensions
#   ids          their names in the program
#   constants    variables of the user held completely by fix()
#   summed       discrete variables that are summed out
#   to_stan(v)   values of the variables on their natural scale, as the program takes them
stan_program <- function(g) {
  if (!inherits(g, "jaba_graph")) halt("expected a graph from jaba.graph::jaba_graph()")
  p <- stan_start(g)
  p$summed <- unique(vapply(Filter(function(d) d$kind == "prior" && d$dist %in% stan_discrete, p$decls), `[[`, "", "target"))
  open <- setdiff(p$summed, jaba.graph::graph_with(g, "integrate_out"))
  if (length(open) > 0L) {
    halt("`%s` is discrete, and NUTS cannot draw it. Sum it out with integrate_out(%s)", open[1L], open[1L])
  }
  p$given <- jaba.graph::graph_with(g, "condition_out")
  if (length(p$given) > 0L) p$decls <- Filter(function(d) !d$target %in% p$given, p$decls)
  stan_storage(p)
  stan_sizes(p)
  p$used <- character()
  for (d in p$decls) if (d$kind == "prior" && !d$target %in% c(p$summed, names(p$params))) stan_parameter(p, d$target)

  sums <- stan_sum_plan(p)
  body <- character()
  for (d in p$decls) {
    k <- as.character(d$id)
    body <- c(body, if (!is.null(sums[[k]])) sums[[k]]() else if (d$type == "determ") stan_computed(p, d) else stan_statement(p, d))
  }

  params <- unlist(lapply(p$params, `[[`, "decl"))
  made <- c(unlist(lapply(p$params, `[[`, "made")), p$derived)
  used <- setdiff(intersect(p$used, names(c(p$inputs, p$extra))), p$sizes_used)
  columns <- vapply(used, function(v) stan_data_line(p, v), "")
  # a scalar first: it can be the size or the limit of what follows
  columns <- columns[order(!p$store[used] %in% c("int", "real"))]
  sizes <- vapply(p$sizes_used, function(v) sprintf("int<lower=0> %s;", p$id(v)), "")
  block <- function(name, x) if (length(x) > 0L) c(paste(name, "{"), paste0("  ", x), "}")
  code <- c(block("functions", unlist(c(strsplit(as.character(stan_functions[intersect(names(stan_functions), p$funs)]), "\n"),
    p$written))),
    block("data", c(sizes, columns)), block("transformed data", p$fixed), block("parameters", params),
      block("transformed parameters", made), block("model", body))
  data <- c(p$inputs, p$extra)[c(p$sizes_used, used)]
  data <- Map(function(x, v) {
    if (anyNA(x)) x[is.na(x)] <- if (v %in% p$int) min(x, na.rm = TRUE) else 0
    if (startsWith(p$store[[v]], "int")) storage.mode(x) <- "integer"
    if (p$store[[v]] %in% c("int", "real")) as.vector(x) else array(x, p$dims[[v]])
  }, data, names(data))

  own <- unique(unlist(lapply(g$nodes, function(x) if (x$op == "~" && !isTRUE(x$observed)) x$name)))
  pars <- intersect(unique(vapply(p$decls, `[[`, "", "target")), setdiff(own, c(p$summed, p$given)))
  if (length(pars) == 0L) halt("the model has no free continuous parameters to sample")
  list(code = paste(c(code, ""), collapse = "\n"), data = stats::setNames(data, vapply(names(data), p$id, "")),
    pars = p$dims[pars], ids = vapply(pars, p$id, ""), constants = p$inputs[intersect(own, names(p$inputs))], summed = p$summed,
    to_stan = function(values) stan_values(p, values))
}

# Values of the user's variables on their natural scale -> values of the parameters of the program
stan_values <- function(p, values) {
  bad <- setdiff(names(values), c(names(p$params), names(p$tie)))
  if (length(bad) > 0L) halt_nuts("`init` names `%s`, which is not a parameter of the model", bad[1L])
  for (v in intersect(names(p$tie), names(values))) {
    values[[p$tie[[v]]$free_var]] <- as.vector(values[[v]])[match(seq_len(p$tie[[v]]$n_free), as.integer(p$tie[[v]]$map))]
  }
  out <- list()
  for (v in intersect(names(p$params), names(values))) {
    x <- values[[v]]
    n <- p$dims[[v]]
    if (length(x) != prod(n)) halt_nuts("`init$%s` must have %s values", v, paste(n, collapse = " x "))
    out[[p$params[[v]]$name]] <- p$params[[v]]$value(array(as.numeric(x), n))
  }
  out
}

# Reads the graph, computes what depends on data only, and joins the lines that jaba.graph wrote for one matrix
stan_start <- function(g) {
  tr <- jaba.graph::dsl_translate(jaba.graph::graph_marked_model(g), g$data, coords = g$coords)
  if (!is.null(tr$cut)) halt("cut() of `%s` is not a posterior, so NUTS cannot draw it", tr$cut$vars[1L])
  data <- g$data
  data[names(tr$data)] <- tr$data
  data[names(tr$constants)] <- tr$constants
  ir <- jaba.graph::ir_compile(tr$code, data)
  p <- new.env(parent = emptyenv())
  p$g <- g
  p$ir <- ir
  p$ordered <- tr$ordered
  p$tie <- tr$tie
  p$dims <- lapply(ir$vars, `[[`, "dims")
  p$inputs <- lapply(Filter(function(x) is.numeric(x) || is.logical(x) || is.factor(x), ir$inputs), function(x) {
    if (is.factor(x)) return(as.integer(x))
    attributes(x) <- list(dim = dim(x))
    x + 0
  })
  p$missing <- lapply(Filter(anyNA, p$inputs), is.na)
  p$params <- p$extra <- p$folded <- p$written <- p$index_of <- p$store <- p$like <- p$note <- list()
  p$used <- p$sizes_used <- p$funs <- p$derived <- p$fixed <- p$declared <- character()

  # names: the user's, changed only when Stan cannot take them
  ids <- character()
  taken <- c(stan_words, names(stan_functions))
  p$id <- function(v) {
    if (is.na(ids[v])) ids[[v]] <<- p$new_name(clean_name(v))
    ids[[v]]
  }
  p$new_name <- function(v) {
    if (!nzchar(v)) v <- "x"
    while (v %in% taken) v <- paste0(v, "_1")
    taken <<- c(taken, v)
    v
  }
  # a name inside one loop can be used again in the next
  p$loop_name <- function(v) {
    while (v %in% taken) v <- paste0(v, "_1")
    v
  }
  for (v in unique(c(names(ir$vars), names(p$inputs), unlist(lapply(ir$decls, `[[`, "index_names"))))) p$id(v)
  # data that the program needs and the user did not give
  # `like`: for each axis NULL, or list(variable, axis) that has the same size; `note`: a comment for the reader
  p$add_data <- function(name, x, like = list(), note = NULL) {
    name <- p$new_name(clean_name(name))
    ids[[name]] <<- name
    p$like[[name]] <- like
    p$note[[name]] <- note
    p$extra[[name]] <- x
    p$dims[[name]] <- as.integer(dim(x) %||% length(x))
    p$store[[name]] <- stan_store(p, name, x)
    name
  }
  p$use <- function(f) p$funs <- union(p$funs, f)

  funs <- jaba.graph::ir_fun_env()
  parent.env(funs) <- g$model$env %||% globalenv()
  p$fun_env <- list2env(c(p$inputs, list(`[` = jaba.graph::ir_elementwise_bracket)), parent = funs)
  # a function that the user defined with the model
  p$user_fun <- function(head) {
    f <- if (is.name(head)) get0(as.character(head), envir = funs, mode = "function") else eval(head, baseenv())
    from <- if (is.function(f) && !is.primitive(f)) environmentName(topenv(environment(f)))
    if (is.null(f) || is.null(from) || from %in% c("base", "stats", "utils", "methods")) NULL else f
  }

  decls <- stan_join_matrices(ir$decls, p)
  # X %*% beta reads X[X_row[i], ] with X_row = 1, 2, ...: that is row i
  same <- Filter(function(v) grepl("_row_*$", v) && identical(as.integer(tr$constants[[v]]), seq_along(tr$constants[[v]])),
    names(tr$constants))
  own_row <- function(e) {
    if (call_name(e) == "[" && as.character(e[[2L]]) %in% same) return(e[[3L]])
    if (is.call(e)) for (k in seq_along(e)[-1L]) if (!is_empty(e[[k]])) e[[k]] <- own_row(e[[k]])
    e
  }
  if (length(same) > 0L) for (k in seq_along(decls)) decls[[k]]$rhs <- own_row(decls[[k]]$rhs)
  # A computed line of data only is a constant: its value goes to the program, not its formula. So do variables held by fix()
  chance <- unique(vapply(Filter(function(d) d$type == "stoch", decls), `[[`, "", "target"))
  repeat {
    open <- vapply(decls, function(d) d$type == "determ" && !d$target %in% chance && !d$target %in% names(p$inputs), NA)
    now <- vapply(decls[open], function(d) all(all.vars(d$rhs) %in% c(names(p$inputs), d$index_names)), NA)
    target <- vapply(decls[open], `[[`, "", "target")
    ready <- setdiff(target, target[!now])
    if (length(ready) == 0L) break
    for (v in ready) {
      x <- if (length(p$dims[[v]]) > 1L) array(NA_real_, p$dims[[v]]) else rep(NA_real_, p$dims[[v]])
      for (d in decls[open]) if (d$target == v) {
        at <- if (is.name(d$lhs)) list(1L) else lapply(as.list(d$lhs)[-(1:2)], eval_index, d = d, p = p)
        x[do.call(cbind, lapply(at, rep_len, d$n_rows))] <- unlist(eval_rows(d$rhs, d, p$fun_env))
      }
      p$inputs[[v]] <- p$fun_env[[v]] <- x
    }
    decls <- decls[!(open & vapply(decls, `[[`, "", "target") %in% ready)]
  }
  p$decls <- lapply(decls, stan_bounds, p = p)
  p$simplex <- unique(vapply(Filter(function(d) identical(d$dist, "ddirch"), p$decls), `[[`, "", "target"))
  p
}

vars_in <- function(x) unique(unlist(lapply(x, all.vars)))

clean_name <- function(v) gsub("^[^A-Za-z]+|_+$", "", gsub("[^A-Za-z0-9_]", "_", v))

# The value of an index in every row of a statement
eval_index <- function(e, d, p) {
  as.integer(eval(e, grid_of(d), p$fun_env))
}

# jaba.graph writes an lkj_corr() matrix and the covariance matrix of multi_normal(sd =, corr =) element by element.
# Stan has both as one line: R ~ lkj_corr(eta), and quad_form_diag(R, sd)
stan_join_matrices <- function(decls, p) {
  target <- vapply(decls, `[[`, "", "target")
  for (x in p$g$nodes) {
    if (x$op != "~") next
    if (identical(x$dist, "lkj_corr")) {
      at <- which(target %in% paste0(x$name, c("_cpc", "_L")) | target == x$name)
      if (!any(vapply(decls[at], function(d) d$type == "stoch", NA))) next
      n <- p$dims[[x$name]]
      d <- decls[[at[1L]]]
      d[c("type", "kind", "dist", "target")] <- list("stoch", "prior", "dlkj", x$name)
      d$lhs <- as.call(c(as.name("["), as.name(x$name), lapply(n, function(k) call(":", 1L, k))))
      d$rhs <- call("dlkj", eta = x$args$eta %||% 1)
      d[c("index_names", "n_rows", "grid", "truncated")] <- list(character(), 1L, matrix(integer(), 1L, 0L), FALSE)
      decls <- c(decls[seq_len(at[1L] - 1L)], list(d), decls[-seq_len(max(at))])
    } else if (identical(x$dist, "multi_normal") && !is.null(x$args$corr)) {
      own <- Filter(function(d) d$type == "stoch" && identical(d$dist, "dmnorm") &&
        d$target %in% c(x$name, paste0(x$name, "_fixed")), decls)
      if (length(own) == 0L) next
      v <- as.character(own[[1L]]$rhs$cov[[2L]])
      at <- which(target == v)
      K <- as.integer(round(sqrt(length(at))))
      if (K < 2L) next
      # elements [1, 1] and [2, 2] differ only where the element is chosen
      whole <- function(a, b) {
        if (identical(a, b)) return(a)
        if (is.numeric(a)) return(call(":", 1L, K))
        as.call(Map(whole, as.list(a), as.list(b)))
      }
      d <- decls[[at[1L]]]
      last <- decls[[at[K + 2L]]]
      rhs <- whole(d$rhs, last$rhs)
      d$rhs <- call(".quad_form_diag", rhs[[3L]], rhs[[2L]][[2L]])
      d$lhs <- whole(d$lhs, last$lhs)
      decls <- c(decls[seq_len(at[1L] - 1L)], list(d), decls[-seq_len(max(at))])
    }
    target <- vapply(decls, `[[`, "", "target")
  }
  decls
}

# The bounds of a statement as expressions, without those that the distribution has by itself
stan_bounds <- function(d, p) {
  if (d$type != "stoch") return(d)
  d$args <- jaba.graph::ir_dist_args(d)
  if (!isTRUE(d$truncated) && d$dist != "dunif") return(d)
  own <- jaba.graph::ir_dist_support(d$dist)
  known <- c(names(p$inputs), d$index_names)
  for (side in if (isTRUE(d$truncated)) 1:2) {
    e <- d$rhs[[c("lower_", "upper_")[side]]]
    worse <- if (side == 1L) function(x) x <= own[1L] else function(x) x >= own[2L]
    if (all(all.vars(e) %in% known)) {
      x <- unlist(eval_rows(e, d, p$fun_env))
      if (all(worse(x))) next
      if (any(worse(x)) && is.finite(own[side])) e <- call(if (side == 1L) "pmax" else "pmin", own[side], e)
    } else if (is.finite(own[side])) {
      e <- call(if (side == 1L) "pmax" else "pmin", own[side], e)
    }
    d[[c("lower", "upper")[side]]] <- e
  }
  # two known bounds: the first must be below the second
  both <- if (d$dist == "dunif") d$args[c("min", "max")] else d[c("lower", "upper")]
  if (!any(vapply(both, is.null, NA)) && all(vars_in(both) %in% known)) {
    ends <- lapply(both, function(e) unlist(eval_rows(e, d, p$fun_env)))
    if (any(ends[[1L]] >= ends[[2L]])) halt("the lower bound of `%s` is not below its upper bound", d$target)
  }
  d
}

# ---- how each variable is stored, and the sizes ----

# Calls f(reference, inside an index, group) for every v[...] and bare name of an expression. References in one sum() or one
# argument have the same group: their ranges run over the same elements
walk_refs <- function(e, f, in_index = FALSE, group = "") {
  if (is.name(e)) {
    if (nzchar(as.character(e))) f(e, in_index, group)
    return(invisible())
  }
  if (!is.call(e)) return(invisible())
  if (call_name(e) == "[") {
    f(e, in_index, group)
    for (x in as.list(e)[-(1:2)]) if (!is_empty(x)) walk_refs(x, f, TRUE, group)
    return(invisible())
  }
  if (call_name(e) %in% stan_reducers) group <- paste0(group, "|", deparse1(e))
  for (x in as.list(e)[-1L]) if (!is_empty(x)) walk_refs(x, f, in_index, group)
}

decl_parts <- function(d) c(list(lhs = d$lhs), if (d$type == "determ") list(rhs = d$rhs) else d$args,
  list(lower = d$lower, upper = d$upper))

stan_storage <- function(p) {
  # whole numbers are needed in an index, as an answer of a discrete distribution, and as the size of a binomial
  int <- rows <- character()
  for (d in p$decls) {
    count <- d$type == "stoch" && d$dist %in% stan_discrete
    if (count) {
      int <- c(int, d$target, if (d$dist == "dbin") all.vars(d$args$size))
      p$limits[[d$target]] <- if (d$dist == "dbern") "<lower=0, upper=1>" else
        if (d$dist %in% c("dbin", "dpois", "dnegbin", "dzipois")) "<lower=0>" else "<lower=1>"
    }
    if (d$type == "stoch") {
      # x[i, 1:K] as the value of a distribution, or as cutpoints: stored as an array of vectors
      x <- if (d$dist %in% c("dmnorm", "ddirch")) d$lhs else if (d$dist %in% c("dordlogit", "dordprobit")) d$args$cut
      if (call_name(x) == "[" && length(x) > 3L && is_range(x[[length(x)]])) rows <- c(rows, ref_name(x))
    }
    # the answers inside mixture()
    densities <- function(e) {
      if (!is.call(e)) return()
      if (sub("^lpdf_(d[a-z]+).*", "\\1", call_name(e)) %in% stan_discrete) int <<- c(int, all.vars(e[[2L]]))
      if (call_name(e) == "lpdf_dbin") int <<- c(int, all.vars(e$size))
      for (x in as.list(e)[-1L]) if (!is_empty(x)) densities(x)
    }
    for (e in decl_parts(d)) {
      walk_refs(e, function(r, in_index, group) if (in_index) int <<- c(int, ref_name(r)))
      if (!is.null(e)) densities(e)
    }
  }
  for (v in names(p$ordered)) {
    n <- length(p$dims[[v]])
    ax <- p$ordered[[v]]$axis
    if (is.null(p$ordered[[v]]$blocks) && n > 1L && (is.null(ax) || ax == n)) rows <- c(rows, v)
  }
  p$int <- intersect(int, names(p$inputs))
  p$rows <- unique(rows)
  # an element that is read with an index needs a vector, also when there is one
  p$indexed <- character()
  for (d in p$decls) for (e in decl_parts(d)) {
    walk_refs(e, function(r, in_index, group) if (is.call(r)) p$indexed <- union(p$indexed, as.character(r[[2L]])))
  }
  p$store <- list()
  for (v in union(names(p$dims), names(p$inputs))) {
    if (is.null(p$dims[[v]])) p$dims[[v]] <- as.integer(dim(p$inputs[[v]]) %||% length(p$inputs[[v]]))
    p$store[[v]] <- stan_store(p, v, p$inputs[[v]])
  }
}

stan_store <- function(p, v, x) {
  whole <- if (v %in% names(p$extra)) all(x == round(x), na.rm = TRUE) else v %in% p$int
  if (whole && !is.null(x) && any(x != round(x) | abs(x) > 2e9, na.rm = TRUE)) halt("`%s` must be whole numbers", v)
  n <- length(p$dims[[v]])
  indexed <- if (v %in% names(p$extra)) !is.null(dim(x)) else v %in% p$indexed
  if (n == 1L && p$dims[[v]] == 1L && !indexed) return(if (whole) "int" else "real")
  if (n > 3L) halt("`%s` has more than 3 dimensions", v)
  if (whole) return(c("ints", "int2", "int3")[n])
  if (v %in% p$rows) c("vec", "avec", "avec2")[n] else c("vec", "mat", "amat")[n]
}

# Sizes are data, so one program serves every data set of the same model. A size has the name that the model gives it
# (dim = N); axes that one loop index runs over have the same size, and so the same name
stan_sizes <- function(p) {
  root <- character()
  find <- function(k) {
    if (is.na(root[k])) root[[k]] <<- k
    while (root[[k]] != k) k <- root[[k]]
    k
  }
  join <- function(a, b) root[[find(b)]] <<- find(a)
  axis <- function(v, a) paste(v, a)
  shared <- list()
  for (d in p$decls) {
    parts <- decl_parts(d)
    ranges <- list()
    for (nm in names(parts)) {
      joint <- d$type == "stoch" && d$dist %in% c("dmnorm", "ddirch", "dwish", "dinvwish")
      walk_refs(parts[[nm]], function(r, in_index, group) {
        if (!is.call(r)) return()
        v <- as.character(r[[2L]])
        for (a in seq_along(p$dims[[v]])) {
          x <- r[[a + 2L]]
          n <- p$dims[[v]][a]
          if (is.name(x) && as.character(x) %in% d$index_names && loop_is_full(d, as.character(x), n)) {
            join(axis(v, a), paste("loop", d$id, as.character(x)))
          }
          # two axes read with the same index column
          if (call_name(x) == "[" && all(all.vars(x) %in% c(names(p$inputs), d$index_names))) {
            key <- paste("index", deparse1(fill(x, d$index_names, rep(list(as.name("i")), length(d$index_names)))), n)
            if (is.null(shared[[key]])) shared[[key]] <<- axis(v, a) else join(shared[[key]], axis(v, a))
          }
          if (is_whole(x, n)) {
            key <- paste(if (joint) "" else nm, group, n)
            if (is.null(ranges[[key]])) ranges[[key]] <<- axis(v, a) else join(ranges[[key]], axis(v, a))
          }
        }
      }, group = "")
    }
  }
  name <- list()
  # 1. as written in the model
  for (x in p$g$nodes) if (x$name %in% names(p$dims)) {
    v <- x$name
    e <- x$dim_expr
    e <- if (call_name(e) == "c") unname(as.list(e)[-1L]) else if (is.character(e)) as.list(e) else list(e)
    if (identical(x$dist, "lkj_corr")) e <- rep(e, 2L)
    for (a in seq_along(e)) {
      n <- p$dims[[v]][a]
      s <- stan_size_text(e[[a]], n, p)
      if (!is.null(s)) name[[find(axis(v, a))]] <- pick_size(name[[find(axis(v, a))]], s)
    }
  }
  # 2. after the answers that have it, or else the first variable
  given <- name
  answers <- list()
  for (d in p$decls) {
    if (d$kind == "lik" && d$dist != "dinterval") answers[[find(axis(d$target, 1L))]] <- sub("^.jaba_ll", "ll", d$target)
  }
  p$size <- function(v, a) {
    if (length(p$like[[v]]) >= a && !is.null(p$like[[v]][[a]])) return(p$size(p$like[[v]][[a]][[1L]], p$like[[v]][[a]][[2L]]))
    k <- find(axis(v, a))
    if (is.null(given[[k]])) {
      new <- p$add_data(paste0(if (a == 1L && v %in% p$simplex && length(p$dims[[v]]) == 1L) "K_" else c("N_", "K_", "L_")[a],
        answers[[k]] %||% v), p$dims[[v]][a])
      given[[k]] <<- list(s = new, vars = new)
    }
    p$sizes_used <- union(p$sizes_used, given[[k]]$vars)
    given[[k]]$s
  }
  p$loop_size <- function(d, i) {
    k <- find(paste("loop", d$id, i))
    if (!is.null(given[[k]])) {
      p$sizes_used <- union(p$sizes_used, given[[k]]$vars)
      return(given[[k]]$s)
    }
    # the axis of the left side, or of any other variable, that this loop fills
    for (v in names(p$dims)) for (a in seq_along(p$dims[[v]])) if (find(axis(v, a)) == k) return(p$size(v, a))
    # part of an axis: 2:T
    x <- as.list(d$lhs)[-(1:2)]
    a <- which(vapply(x, identical, NA, as.name(i)))
    top <- max(d$grid[, i])
    if (length(a) == 1L && p$dims[[d$target]][a] == top) p$size(d$target, a) else sprintf("%d", top)
  }
}

pick_size <- function(old, new) if (is.null(old) || length(old$vars) == 0L && length(new$vars) > 0L) new else old

# dim = N, dim = K - 1, dim = 2, dim = "person"
stan_size_text <- function(e, n, p) {
  if (is.null(e)) return()
  if (is.character(e)) {
    if (length(e) != 1L || length(p$g$coords[[e]]) != n) return()
    new <- paste0("N_", clean_name(e))
    if (is.null(p$extra[[new]])) new <- p$add_data(new, n)
    return(list(s = new, vars = new))
  }
  vars <- all.vars(e)
  plain <- all(setdiff(all.names(e), vars) %in% c("+", "-", "*", "(")) &&
    all(vapply(vars, function(v) length(p$inputs[[v]]) == 1L, NA))
  if (!plain || !identical(as.numeric(eval(e, p$inputs)), as.numeric(n))) return()
  for (v in vars) {
    p$int <- union(p$int, v)
    p$store[[v]] <- "int"
  }
  list(s = stan_expr(e, p, list(d = list(code = e)))$s, vars = vars)
}

# ---- declarations ----

stan_data_line <- function(p, v) {
  scalar <- p$store[[v]] %in% c("int", "real")
  n <- vapply(seq_along(p$dims[[v]]), function(a) if (scalar) "" else p$size(v, a), "")
  limits <- ""
  if (startsWith(p$store[[v]], "int")) {
    to <- p$index_of[[v]]
    limits <- if (!is.null(to)) sprintf("<lower=1, upper=%s>", p$size(to[[1L]], to[[2L]])) else p$limits[[v]] %||% ""
  }
  sprintf("%s %s;%s", stan_type(p$store[[v]], n, limits), p$id(v), if (is.null(p$note[[v]])) "" else paste("  //", p$note[[v]]))
}

stan_type <- function(store, n, limits = "") {
  switch(store,
    int = paste0("int", limits), real = paste0("real", limits),
    ints = , int2 = , int3 = sprintf("array[%s] int%s", paste(n, collapse = ", "), limits),
    vec = sprintf("vector%s[%s]", limits, n), mat = sprintf("matrix%s[%s, %s]", limits, n[1L], n[2L]),
    amat = sprintf("array[%s] matrix%s[%s, %s]", n[1L], limits, n[2L], n[3L]),
    avec = , avec2 = sprintf("array[%s] vector%s[%s]", paste(n[-length(n)], collapse = ", "), limits, n[length(n)]))
}

