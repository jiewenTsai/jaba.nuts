# Sums over discrete variables, and the conditional likelihood of condition_out().
#
# A sum over classes is written as in the Stan User's Guide (chapters on finite mixtures and latent discrete parameters):
# lp[n, k] is the log density of everything that depends on the class of unit n, when that class is k, and each unit adds
# log_sum_exp(lp[n]). Several discrete variables of one unit (attributes) are summed over all their patterns together.
# Classes of units inside classes of groups are summed from the inside out.

# list(id of a statement = function that writes its lines). The lines of a sum stand at the last statement that it uses
stan_sum_plan <- function(p) {
  out <- stan_given_plan(p)
  z <- p$summed
  if (length(z) == 0L) return(out)
  skip <- function() character()

  # computed quantities that depend on a class exist only inside the sum
  target <- vapply(p$decls, `[[`, "", "target")
  local <- character()
  repeat {
    more <- vapply(p$decls, function(d) d$type == "determ" && any(all.vars(d$rhs) %in% c(z, local)), NA)
    if (all(target[more] %in% local)) break
    local <- unique(target[more])
  }
  made <- stats::setNames(p$decls[target %in% local], target[target %in% local])
  twice <- anyDuplicated(names(made))
  if (twice > 0L) halt("`%s` depends on a class and has several statements", names(made)[twice])
  out[vapply(made, function(d) as.character(d$id), "")] <- list(skip)

  # the densities that depend on a class, each with the units whose class it reads
  terms <- list()
  for (d in p$decls) {
    if (d$type != "stoch" || as.character(d$id) %in% names(out)) next
    f <- sum_term(p, d, made)
    if (length(f$reads) > 0L) terms[[length(terms) + 1L]] <- f
  }
  # variables of the same units that occur together are one block
  block <- stats::setNames(seq_along(z), z)
  for (f in terms) for (r in f$reads) for (s in f$reads) {
    if (identical(r$unit, s$unit) && p$dims[[r$var]][1L] == p$dims[[s$var]][1L]) block[block == block[[s$var]]] <- block[[r$var]]
  }
  blocks <- lapply(split(z, block[z]), function(v) list(vars = v, n = p$dims[[v[1L]]][1L], terms = list(), parent = NULL))
  names(blocks) <- vapply(blocks, function(b) b$vars[1L], "")
  of <- unlist(lapply(names(blocks), function(b) stats::setNames(rep(b, length(blocks[[b]]$vars)), blocks[[b]]$vars)))

  for (f in terms) {
    reads <- split(f$reads, of[vapply(f$reads, `[[`, "", "var")])
    b <- names(reads)
    units <- lapply(reads, function(x) unique(lapply(x, `[[`, "unit")))
    if (any(lengths(units) > 1L)) {
      halt("`%s` reads the classes of two units of `%s` at once (a chain or a pair). Such a sum is not supported",
        deparse1(f$d$code), b[lengths(units) > 1L][1L])
    }
    inner <- b[1L]
    if (length(b) > 1L) {
      # the inner block is the one whose units belong to one unit of the other. When both do: as before, or the one whose own
      # distribution this is, or the one with more units
      child <- vapply(b, function(x) !is.null(blocks[[x]]$parent), NA)
      b <- b[order(!child, !b %in% of[f$d$target], -vapply(b, function(x) blocks[[x]]$n, 1L))]
      maps <- lapply(b[1:2], function(x) unique(rbind(cbind(units[[x]][[1L]], units[[setdiff(b, x)[1L]]][[1L]]), blocks[[x]]$map)))
      k <- which(vapply(maps, function(m) anyDuplicated(m[, 1L]) == 0L, NA))[1L]
      inner <- b[k]
      outer <- setdiff(b, inner)
      if (length(b) > 2L || is.na(k) || !(blocks[[inner]]$parent %||% outer) == outer) {
        halt("`%s`: every unit of `%s` must belong to one unit of `%s`, in at most two levels. Such a sum is not supported",
          deparse1(f$d$code), b[1L], paste(b[-1L], collapse = "`, `"))
      }
      blocks[[inner]]$parent <- outer
      blocks[[inner]]$map <- maps[[k]]
    }
    f$at <- lapply(reads, function(x) x[[1L]]$at)
    blocks[[inner]]$terms <- c(blocks[[inner]]$terms, list(f))
  }
  up <- unlist(lapply(blocks, `[[`, "parent"))
  if (any(up %in% names(up))) halt("classes inside classes inside classes are not supported; two levels are")

  for (b in setdiff(names(blocks), names(up))) {
    inside <- blocks[names(up)[up == b]]
    ids <- unlist(lapply(c(blocks[b], inside), function(x) vapply(x$terms, function(f) f$d$id, 1L)))
    out[as.character(ids)] <- list(skip)
    out[[as.character(max(ids))]] <- local({
      top <- blocks[[b]]
      kids <- inside
      function() sum_lines(p, top, kids)
    })
  }
  out
}

# A density without the computed quantities that depend on a class: those become local variables of the loop, or are filled in
# when they are read in two places. reads: the classes it reads, list(var, at = index of the unit, unit = its value in every row)
sum_term <- function(p, d, made) {
  parts <- d[c("lhs", "args", "lower", "upper")]
  locals <- list()
  refs_to <- function(v, x) {
    got <- list()
    for (e in x) walk_refs(e, function(r, in_index, group) if (identical(ref_name(r), v)) got <<- c(got, list(r)))
    unique(got)
  }
  swap <- function(e, from, to) {
    if (identical(e, from)) return(to)
    if (is.call(e)) for (k in seq_along(e)[-1L]) if (!is_empty(e[[k]])) e[[k]] <- swap(e[[k]], from, to)
    e
  }
  repeat {
    x <- c(list(parts$lhs), parts$args, list(parts$lower, parts$upper), locals)
    v <- Filter(function(v) length(refs_to(v, x)) > 0L && !v %in% names(locals), names(made))
    if (length(v) == 0L) break
    # the last one computed comes first: it may read the others
    v <- v[length(v)]
    r <- refs_to(v, x)
    formula <- function(r) {
      if (is.name(r)) made[[v]]$rhs else fill(made[[v]]$rhs, made[[v]]$index_names, as.list(r)[-(1:2)])
    }
    for (one_ref in r) {
      to <- if (length(r) == 1L) as.name(v) else call("(", formula(one_ref))
      parts$args <- lapply(parts$args, swap, one_ref, to)
      for (nm in c("lhs", "lower", "upper")) if (!is.null(parts[[nm]])) parts[[nm]] <- swap(parts[[nm]], one_ref, to)
      locals <- lapply(locals, swap, one_ref, to)
    }
    if (length(r) == 1L) locals <- c(stats::setNames(list(formula(r[[1L]])), v), locals)
  }
  d[names(parts)] <- parts
  reads <- list()
  for (v in p$summed) for (r in refs_to(v, c(list(d$lhs), d$args, list(d$lower, d$upper), locals))) {
    at <- if (is.name(r)) 1L else r[[3L]]
    if (is_range(at) || is_empty(at)) halt("`%s` reads all of `%s` at once, so its units are not independent", deparse1(d$code), v)
    if (any(all.vars(at) %in% p$summed)) halt("`%s` uses a class as the number of a unit", deparse1(d$code))
    reads <- c(reads, list(list(var = v, at = at, unit = rep_len(eval_index(at, d, p), d$n_rows))))
  }
  list(d = d, locals = locals, reads = reads)
}

# The states of a block: its size as code, and what stands for z[unit, ...] in state `s`
sum_states <- function(p, b) {
  prior <- function(v) Filter(function(d) d$target == v, p$decls)
  values <- lapply(stats::setNames(nm = b$vars), function(v) {
    ds <- prior(v)
    dist <- unique(vapply(ds, `[[`, "", "dist"))
    if (identical(dist, "dbern")) return(0:1)
    if (!all(dist %in% c("dcat", "dcatlogit"))) halt("`%s` can only be summed out when it is categorical() or bernoulli()", v)
    # the number of classes is the length of the range that the probabilities run over
    size <- NULL
    walk_refs(ds[[1L]]$args[[1L]], function(r, in_index, group) {
      a <- if (is.call(r) && !in_index) which(vapply(as.list(r)[-(1:2)], is_range, NA))[1L] else NA
      if (is.null(size) && !is.na(a)) size <<- list(v = ref_name(r), a = a, r = r[[a + 2L]])
    })
    K <- eval(size$r[[3L]]) - eval(size$r[[2L]]) + 1
    structure(seq_len(K), size = if (p$dims[[size$v]][size$a] == K) size)
  })
  if (length(b$vars) == 1L && length(p$dims[[b$vars]]) == 1L) {
    size <- attr(values[[1L]], "size")
    zero <- values[[1L]][1L] == 0
    return(list(count = length(values[[1L]]), n = if (is.null(size)) sprintf("%d", length(values[[1L]])) else
      p$size(size$v, size$a),
      state = function(r, s) if (zero) call("-", s, 1) else s, plain = !zero))
  }
  cols <- lapply(b$vars, function(v) rep(list(as.integer(values[[v]])), prod(p$dims[[v]][-1L])))
  n <- prod(lengths(unlist(cols, recursive = FALSE)))
  if (n > 4096) halt("the sum over `%s` has %.0f patterns for each unit; at most 4096", paste(b$vars, collapse = "`, `"), n)
  table <- as.matrix(expand.grid(unlist(cols, recursive = FALSE), KEEP.OUT.ATTRS = FALSE))
  first <- cumsum(c(0, lengths(cols)))
  name <- list()
  for (k in seq_along(b$vars)) {
    v <- b$vars[k]
    x <- unname(table[, first[k] + seq_along(cols[[k]]), drop = FALSE])
    if (length(p$dims[[v]]) == 1L) x <- as.vector(x) else dim(x) <- c(nrow(x), p$dims[[v]][-1L])
    like <- c(list(if (k > 1L) list(name[[1L]], 1L)), lapply(seq_along(p$dims[[v]])[-1L], function(a) list(v, a)))
    name[[v]] <- p$add_data(paste0(v, "_state"), x, like, "one pattern in each row")
  }
  list(count = nrow(table), n = p$size(name[[1L]], 1L), plain = FALSE, state = function(r, s) {
    as.call(c(list(as.name("["), as.name(name[[as.character(r[[2L]])]]), s), as.list(r)[-(1:3)]))
  })
}

sum_lines <- function(p, top, kids) {
  open <- function(b, states, i) {
    b$states <- states
    b$sym <- p$loop_name(i)
    b$table <- p$new_name(paste0("lp_", clean_name(b$vars[1L])))
    b$units <- p$size(b$vars[1L], 1L)
    b
  }
  top <- open(top, sum_states(p, top), if (length(kids) > 0L) "g" else "k")
  what <- function(b) paste(b$vars, collapse = ", ")
  body <- c(sprintf("// sum over %s: %s[n, %s] is the log density of unit n in state %s", what(top), top$table, top$sym, top$sym),
    sprintf("matrix[%s, %s] %s = rep_matrix(0, %s, %s);", top$units, top$states$n, top$table, top$units, top$states$n))
  for (f in top$terms) body <- c(body, sum_term_lines(p, f, list(top), top$table))
  n <- p$loop_name("n")
  for (kid in kids) {
    kid <- open(kid, sum_states(p, kid), "k")
    both <- vapply(kid$terms, function(f) length(f$at) > 1L, NA)
    alone <- if (any(!both)) kid$table
    with <- p$new_name(paste0(kid$table, "_", clean_name(top$vars[1L])))
    size <- paste(kid$units, kid$states$n, sep = ", ")
    body <- c(body, sprintf("// inside: sum over %s, for each state of %s", what(kid), what(top)),
      if (!is.null(alone)) sprintf("matrix[%s] %s = rep_matrix(0, %s);", size, alone, size),
      sprintf("array[%s] matrix[%s] %s = rep_array(rep_matrix(0, %s), %s);", top$states$n, size, with, size, top$states$n))
    for (f in kid$terms[!both]) body <- c(body, sum_term_lines(p, f, list(kid), alone))
    for (f in kid$terms[both]) body <- c(body, sum_term_lines(p, f, list(kid, top), with))
    if (length(unique(kid$map[, 1L])) < kid$n) halt("some units of `%s` have no unit of `%s`", what(kid), what(top))
    at <- p$add_data(paste0(top$vars[1L], "_of_", kid$vars[1L]), array(as.integer(kid$map[order(kid$map[, 1L]), 2L]), kid$n),
      list(list(kid$vars[1L], 1L)))
    p$used <- union(p$used, at)
    p$index_of[[at]] <- list(top$vars[1L], 1L)
    row <- sprintf("%s%s[%s, %s]", if (is.null(alone)) "" else sprintf("%s[%s] + ", alone, n), with, top$sym, n)
    body <- c(body, paste0(sprintf("for (%s in 1:%s) for (%s in 1:%s) ", n, kid$units, top$sym, top$states$n),
      sprintf("%s[%s[%s], %s] += log_sum_exp(%s);", top$table, at, n, top$sym, row)))
  }
  c(body, sprintf("for (%s in 1:%s) target += log_sum_exp(%s[%s]);", n, top$units, top$table, n))
}

# Adds one density to the table, for every row and every state. blocks: the block of the table, then the one around it
sum_term_lines <- function(p, f, blocks, table) {
  d <- f$d
  own <- blocks[[1L]]
  replace <- function(e) {
    if (is.name(e) && as.character(e) %in% p$summed) e <- call("[", e, 1L)
    if (call_name(e) == "[" && as.character(e[[2L]]) %in% p$summed) {
      b <- Filter(function(b) as.character(e[[2L]]) %in% b$vars, blocks)[[1L]]
      out <- b$states$state(e, as.name(b$sym))
      for (k in seq_along(out)[-(1:2)]) if (is.call(out) && call_name(out) == "[") out[[k]] <- replace(out[[k]])
      return(out)
    }
    if (is.call(e)) for (k in seq_along(e)[-1L]) if (!is_empty(e[[k]])) e[[k]] <- replace(e[[k]])
    e
  }
  rows <- stan_rows(p, d)
  if (isFALSE(rows)) return(character())
  stan_check_reads(p, d, rows, f$locals)
  if (d$dist %in% c("dflat", "dhalfflat")) return(character())
  unit <- f$at[[own$vars[1L]]] %||% f$at[[1L]]
  i <- d$index_names
  syms <- vapply(blocks, `[[`, "", "sym")
  states <- paste(rev(sprintf("for (%s in 1:%s) ", syms, vapply(blocks, function(b) b$states$n, ""))), collapse = "")
  to <- function(row) if (length(blocks) > 1L) sprintf("%s[%s, %s, %s]", table, syms[2L], row, syms[1L]) else
    sprintf("%s[%s, %s]", table, row, syms[1L])

  new <- d
  new$args <- lapply(d$args, replace)
  for (nm in c("lower", "upper")) if (!is.null(d[[nm]])) new[[nm]] <- replace(d[[nm]])
  locals <- lapply(f$locals, replace)
  # what depends on data and the class only is the same in every iteration: a table in transformed data
  known <- c(names(p$inputs), names(p$extra), i, syms)
  for (v in names(locals)) if (length(i) == 1L && length(blocks) == 1L && all(all.vars(locals[[v]]) %in% known)) {
    x <- stan_state_table(p, d, v, locals[[v]], own)
    swap <- function(e) fill(e, v, list(x))
    new$args <- lapply(new$args, swap)
    for (nm in c("lower", "upper")) if (!is.null(new[[nm]])) new[[nm]] <- swap(new[[nm]])
    locals <- lapply(locals[names(locals) != v], swap)
  }
  # the lines at one place: local variables, then the density
  write <- function(cx, row) {
    lines <- character()
    for (v in names(locals)) {
      x <- to_vec(stan_expr(locals[[v]], p, cx))
      if (!x$t %in% c("int", "real", "col")) fail(cx, "values of this shape")
      type <- if (x$t == "col") sprintf("vector[size(%s)]", cx$rows) else "real"
      lines <- c(lines, sprintf("%s %s = %s;", type, p$id(v), x$s))
      cx$local[[v]] <- if (x$t == "col") "col" else "real"
    }
    prob <- new$args$prob
    term <- if (d$dist == "dcat" && own$states$plain && d$target %in% own$vars && call_name(prob) == "[" &&
      as.character(prob[[2L]]) %in% p$simplex) {
      # the probability of class k itself: log(pi[k])
      for (k in seq_along(prob)[-(1:2)]) if (is_range(prob[[k]])) prob[[k]] <- as.name(own$sym)
      val(sprintf("log(%s)", stan_expr(prob, p, cx)$s))
    } else {
      stan_density(new, replace(d$lhs), p, cx)
    }
    c(lines, sprintf("%s += %s;", to(row), term$s))
  }
  braces <- function(head, lines) if (length(lines) == 1L) paste0(head, lines) else c(paste0(head, "{"), paste0("  ", lines), "}")
  here <- list(d = d, states = syms, local = list())

  if (is.name(unit) && is.null(rows) && loop_is_full(d, as.character(unit), own$n)) {
    # the same for every unit: added to a whole column
    lines <- write(here, "")
    words <- unlist(regmatches(lines, gregexpr("[A-Za-z][A-Za-z0-9_]*", lines)))
    if (!p$id(as.character(unit)) %in% words) {
      return(braces(paste0(loop_heads(p, d, setdiff(i, as.character(unit))), states), lines))
    }
  } else if (length(i) == 1L) {
    # all rows of a unit in one density
    out <- attempt(p, function() {
      r <- p$loop_name("r")
      n <- p$loop_name("n")
      from <- p$loop_name("start")
      lines <- write(c(here, list(col = i, rows = r)), n)
      at <- rep_len(eval_index(unit, d, p), d$n_rows)
      use <- if (is.null(rows)) seq_len(d$n_rows) else match(p$extra[[rows]], d$grid[, 1L])
      use <- use[order(at[use])]
      count <- tabulate(at[use], own$n)
      stem <- clean_name(sub("^.jaba_ll", "ll", d$target))
      name <- c(p$add_data(paste0(stem, "_rows"), array(as.integer(d$grid[use, 1L]), length(use)),
        if (is.null(rows)) list(list(d$target, 1L)), sprintf("rows of %s, one unit after the other", stem)),
        p$add_data(paste0(stem, "_end"), array(as.integer(cumsum(count)), own$n), list(list(own$vars[1L], 1L)),
          "last place of each unit in them"))
      p$used <- union(p$used, name)
      c(sprintf("for (%s in 1:%s) {  // %s: the rows of unit %s", n, own$units, r, n),
        sprintf("  int %s = %s == 1 ? 1 : %s[%s - 1] + 1;", from, n, name[2L], n),
        sprintf("  array[%s[%s] - %s + 1] int %s = %s[%s:%s[%s]];", name[2L], n, from, r, name[1L], from, name[2L], n),
        paste0("  ", braces(states, lines)), "}")
    })
    if (!is.null(out)) return(out)
  }
  if (call_name(unit) == "[" && is.null(p$index_of[[ref_name(unit)]])) p$index_of[[ref_name(unit)]] <- list(own$vars[1L], 1L)
  braces(paste0(loop_heads(p, d, i, rows), states), write(here, stan_expr(unit, p, list(d = d))$s))
}

# v[i, k]: a computed quantity of row i in class k that no parameter enters
stan_state_table <- function(p, d, v, e, own) {
  i <- d$index_names
  key <- paste("table", d$n_rows, own$sym, deparse1(e))
  if (is.null(p$folded[[key]])) {
    x <- stan_expr(e, p, list(d = d, states = own$sym, local = list()))
    # the name of the user, or a new one when another line reads other values of it
    name <- if (v %in% unlist(p$folded)) p$new_name(p$id(v)) else v
    p$fixed <- c(p$fixed, sprintf("matrix[%s, %s] %s;", p$loop_size(d, i), own$states$n, p$id(name)),
      sprintf("%sfor (%s in 1:%s) %s[%s, %s] = %s;", loop_heads(p, d, i), own$sym, own$states$n, p$id(name), i, own$sym, x$s))
    p$dims[[name]] <- c(d$n_rows, own$states$count)
    p$store[[name]] <- "mat"
    p$folded[[key]] <- name
  }
  call("[", as.name(p$folded[[key]]), as.name(i), as.name(own$sym))
}

# condition_out(theta): the answers of a Rasch or partial credit model given the total score of each person. theta and its
# prior leave the model. Persons with the same rows of the design share one table of score_total()
stan_given_plan <- function(p) {
  out <- list()
  for (v in p$given) {
    line <- Filter(function(d) d$kind == "lik" && d$dist != "dinterval", p$ir$decls)
    line <- Filter(function(d) v %in% vars_in(lapply(jaba.graph::ir_dist_args(d),
      function(e) jaba.graph::ir_inline_expr(p$ir, e))), line)
    why <- function(x) halt("condition_out(%s) needs one line of answers of a Rasch or partial credit model: %s", v, x)
    if (length(line) != 1L) why(sprintf("%d lines read it", length(line)))
    d <- line[[1L]]
    trait <- jaba.graph::ir_rasch_trait(p$ir, d$id, v)
    if (!trait$ok) why(trait$reason)
    if (any(vapply(p$decls, function(x) x$kind == "prior" && v %in% vars_in(decl_parts(x)), NA))) why("another prior reads it")
    # computed quantities with theta are not needed any more
    gone <- v
    repeat {
      more <- Filter(function(x) x$type == "determ" && !x$target %in% gone && any(all.vars(x$rhs) %in% gone), p$decls)
      if (length(more) == 0L) break
      gone <- c(gone, vapply(more, `[[`, "", "target"))
    }
    for (x in p$decls) if (x$target %in% gone) out[[as.character(x$id)]] <- function() character()
    out[[as.character(d$id)]] <- local({
      own <- d
      rasch <- trait
      function() given_lines(p, own, rasch)
    })
  }
  out
}

given_lines <- function(p, d, trait) {
  # the element of theta that each row reads
  v <- ref_name(trait$ref)
  elements <- stats::setNames(list(array(seq_len(prod(p$dims[[v]])), p$dims[[v]])), v)
  person <- rep_len(eval(trait$ref, grid_of(d), list2env(elements, parent = p$fun_env)), d$n_rows)
  y <- p$inputs[[d$target]]
  keep <- which(!is.na(y))
  p$use("score_total")
  i <- d$index_names
  cx <- list(d = d)
  c0 <- trait$c0
  weight <- if (is.null(trait$cut)) sprintf("[0, %s]'", stan_expr(c0, p, cx)$s) else
    sprintf("append_row(0, cumulative_sum(%s))", stan_expr(call("-", c0, trait$cut), p, cx)$s)
  M <- if (is.null(trait$cut)) 1L else as.integer(trait$cut[[length(trait$cut)]][[3L]])
  # which data of each row the weights read: persons with equal rows have equal tables
  key <- list()
  for (e in list(c0, trait$cut)) walk_refs(e, function(r, in_index, group) {
    if (is.name(r) || !ref_name(r) %in% names(p$inputs) || any(vapply(as.list(r), is_range, NA))) return()
    key[[deparse1(r)]] <<- rep_len(eval(r, grid_of(d), p$fun_env), d$n_rows)
  })
  # a parameter of the row itself: b[i]
  own <- function(e) is.call(e) && (call_name(e) == "[" && !ref_name(e) %in% names(p$inputs) &&
    any(vapply(as.list(e)[-(1:2)], identical, NA, as.name(i))) || any(vapply(as.list(e)[-1L], own, NA)))
  if (own(c0) || own(trait$cut)) key$row <- seq_len(d$n_rows)
  key <- if (length(key) == 0L) rep("", d$n_rows) else do.call(paste, key)
  rows <- lapply(split(keep, person[keep]), function(r) r[order(key[r])])
  design <- vapply(rows, function(r) paste(key[r], collapse = "|"), "")
  first <- rows[!duplicated(design)]
  g <- match(design, unique(design))
  score <- vapply(rows, function(r) sum(y[r] - (M > 1L || !is.null(trait$cut))), 1)
  size <- max(lengths(first))
  count <- table(factor(g, seq_along(first)), factor(score, 0:(size * M)))
  data <- list(at = p$add_data(paste0(d$target, "_design"), array(as.integer(unlist(first)), sum(lengths(first))),
      note = "rows of one unit for each design, one design after the other"),
    end = p$add_data(paste0(d$target, "_design_end"), array(as.integer(cumsum(lengths(first))), length(first)),
      note = "last place of each design in them"),
    count = p$add_data(paste0(d$target, "_score_count"), matrix(as.integer(count), length(first)),
      note = "number of units with the total 0, 1, ... in each design"))
  p$used <- union(p$used, unlist(data))
  z <- p$new_name("log_weight")
  h <- p$loop_name("g")
  all_rows <- if (length(keep) < length(y)) stan_rows(p, d)
  from <- p$loop_name("start")
  total <- p$loop_name("total")
  c(sprintf("// %s given the total score of each unit of %s, which is conditioned out", d$target, deparse1(trait$ref)),
    sprintf("array[%s] vector[%d] %s;", p$loop_size(d, i), M + 1L, z),
    sprintf("%s%s[%s] = %s;", loop_heads(p, d, i), z, i, weight),
    sprintf("%starget += %s[%s, %s[%s]%s];", loop_heads(p, d, i, all_rows), z, i, stan_whole(p, d$lhs), i,
      if (is.null(trait$cut)) " + 1" else ""),
    sprintf("for (%s in 1:%s) {", h, p$size(data$end, 1L)),
    sprintf("  int %s = %s == 1 ? 1 : %s[%s - 1] + 1;", from, h, data$end, h),
    sprintf("  vector[1 + (%s[%s] - %s + 1) * %d] %s = score_total(%s[%s[%s:%s[%s]]]);", data$end, h, from, M, total, z,
      data$at, from, data$end, h),
    sprintf("  target += -dot_product(to_vector(%s[%s, 1:num_elements(%s)]), %s);", data$count, h, total, total),
    "}")
}
