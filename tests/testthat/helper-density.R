library(jaba.graph)

# The reference: the compiled model of jaba.graph
reference <- function(g) {
  tr <- dsl_translate(graph_marked_model(g), g$data, coords = g$coords)
  d <- g$data
  d[names(tr$data)] <- tr$data
  d[names(tr$constants)] <- tr$constants
  list(ir = ir_compile(tr$code, d), ordered = tr$ordered)
}

# From a free vector to values with the constraint of a variable. `info` comes from ir_var_transform()
value_tr <- list(
  identity = list(
    backward = function(th, x, info) {
      x[info$idx] <- th
      list(x = x, jac = 0)
    },
    forward = function(x, info, v) as.numeric(x)[info$idx]
  ),
  log = list(
    backward = function(th, x, info) {
      x[info$idx] <- exp(th)
      list(x = x, jac = sum(th))
    },
    forward = function(x, info, v) log(as.numeric(x)[info$idx])
  ),
  logit = list(
    backward = function(th, x, info) {
      x[info$idx] <- plogis(th)
      list(x = x, jac = sum(log(plogis(th)) + log(plogis(-th))))
    },
    forward = function(x, info, v) {
      p <- as.numeric(x)[info$idx]
      if (anyNA(p) || any(p <= 0) || any(p >= 1)) {
        stop("jaba: `", v, "` (dbeta) needs starting values strictly in (0, 1) in `inits`", call. = FALSE)
      }
      stats::qlogis(p)
    }
  ),
  # Bijection for a general constant interval (lower, upper) (supports one-sided (lower, Inf) and (-Inf, upper), two-sided
  # (lower, upper), and unbounded)
  bounds = list(
    backward = function(th, x, info) {
      sup <- info$support %||% c(-Inf, Inf)
      x[info$idx] <- ir_from_free(th, sup)
      list(x = x, jac = sum(ir_log_jacobian(th, sup)))
    },
    forward = function(x, info, v) {
      sup <- info$support %||% c(-Inf, Inf)
      vals <- as.numeric(x)[info$idx]
      if (anyNA(vals) || any(vals <= sup[1L]) || any(vals >= sup[2L])) {
        stop(sprintf("jaba: `%s` needs starting values strictly inside (%s, %s)", v, sup[1L], sup[2L]), call. = FALSE)
      }
      ir_to_free(vals, sup)
    }
  ),
  # Parameters with ddirch (probability vectors in fixed): the K elements of each node have only K - 1 degrees of freedom.
  # When estimated element by element the sum is not constrained, and dcat normalizes by itself, so the estimates are not on
  # the simplex (a sum of 0.84 was measured).
  # Use the additive log-ratio p = (exp(th), 1) / sum instead: K - 1 parameters, and the Jacobian is sum(log p)
  simplex = list(
    backward = function(th, x, info) {
      off <- 0
      jac <- 0
      for (pos in info$blocks) {
        n_th <- length(pos) - 1
        e <- c(exp(th[off + seq_len(n_th)]), 1)
        s <- e / sum(e)
        jac <- jac + sum(log(s))
        x[pos] <- s
        off <- off + n_th
      }
      list(x = x, jac = jac)
    },
    forward = function(x, info, v) {
      unlist(lapply(info$blocks, \(pos) {
        p <- as.numeric(x)[pos]
        if (anyNA(p) || any(p <= 0)) {
          stop("jaba: `", v, "` (ddirch) needs positive starting values in `inits`", call. = FALSE)
        }
        log(p[-length(p)] / p[length(p)])
      }))
    }
  ),
  # Strictly increasing ordered vector (cutpoints of GRM / ordered SEM, or strictly positive and increasing
  # 0 < x_1 < ... < x_m when positive = TRUE):
  # General ordered: x_1 = th_1, x_k = x_{k-1} + exp(th_k) (k = 2..m), Jacobian = sum_{k=2}^m th_k
  # Positive ordered (positive = TRUE): x_1 = exp(th_1), x_k = x_{k-1} + exp(th_k), Jacobian = sum_{k=1}^m th_k
  ordered = list(
    backward = function(th, x, info) {
      off <- 0L
      jac <- 0
      is_pos <- isTRUE(info$positive)
      lo <- if (!is.null(info$lower) && is.finite(info$lower)) info$lower else if (is_pos) 0 else -Inf
      for (pos in info$blocks) {
        m <- length(pos)
        th_b <- th[off + seq_len(m)]
        if (is.finite(lo)) {
          cur <- lo + exp(th_b[1L])
          jac <- jac + th_b[1L]
        } else {
          cur <- th_b[1L]
        }
        x[pos[1L]] <- cur
        if (m > 1L) {
          for (k in 2L:m) {
            tk <- th_b[k]
            cur <- cur + exp(tk)
            x[pos[k]] <- cur
            jac <- jac + tk
          }
        }
        off <- off + m
      }
      list(x = x, jac = jac)
    },
    forward = function(x, info, v) {
      is_pos <- isTRUE(info$positive)
      lo <- if (!is.null(info$lower) && is.finite(info$lower)) info$lower else if (is_pos) 0 else -Inf
      unlist(lapply(info$blocks, \(pos) {
        vals <- as.numeric(x)[pos]
        if (anyNA(vals) || (length(vals) > 1L && any(diff(vals) <= 0))) {
          stop("jaba: `", v, "` (ordered) needs strictly ascending starting values in `inits`", call. = FALSE)
        }
        if (is.finite(lo) && any(vals <= lo)) {
          stop("jaba: `", v, "` (bounded ordered) needs starting values strictly above ", lo, " in `inits`", call. = FALSE)
        }
        first_v <- if (is.finite(lo)) log(vals[1L] - lo) else vals[1L]
        if (length(vals) == 1L) first_v else c(first_v, log(diff(vals)))
      }))
    }
  ),
  # Positive definite matrices (dwish, dinvwish): log-Cholesky. Each p × p node has p(p + 1)/2 parameters, M = L Lᵀ,
  # with L lower triangular and its diagonal on the log scale. Jacobian: p log 2 + Σ_i (p − i + 2) log L_ii, the same as
  # the covariance matrix transform of Stan
  pd = list(
    backward = function(th, x, info) {
      off <- 0
      jac <- 0
      for (bi in info$blocks) {
        n_th <- length(bi$lt)
        lt <- th[off + seq_len(n_th)]
        log_diag <- lt[bi$dg]
        jac <- jac + bi$p * log(2) + sum((bi$p - seq_len(bi$p) + 2) * log_diag)
        lt[bi$dg] <- exp(log_diag)
        low <- matrix(0, bi$p, bi$p)
        low[bi$lt] <- lt
        x[bi$pos] <- as.vector(low %*% t(low))
        off <- off + n_th
      }
      list(x = x, jac = jac)
    },
    forward = function(x, info, v) {
      unlist(lapply(info$blocks, \(bi) {
        mat <- matrix(as.numeric(x)[bi$pos], bi$p, bi$p)
        low <- t(chol(mat))
        out <- low[bi$lt]
        out[bi$dg] <- log(out[bi$dg])
        out
      }))
    }
  )
)

# Random values of all continuous unknowns, inside their ranges
random_point <- function(ref) {
  ir <- ref$ir
  prior <- Filter(function(d) identical(d$kind, "prior") && !d$dist %in% jaba.nuts:::stan_discrete, ir$decls)
  vars <- unique(vapply(prior, `[[`, "", "target"))
  lapply(stats::setNames(nm = vars), function(v) {
    tr <- ir_var_transform(ir, v, ordered = ref$ordered[[v]])
    n <- length(tr$info$idx) + sum(lengths(lapply(tr$info$blocks,
      function(b) if (is.list(b)) b$lt else if (tr$kind == "simplex") b[-1L] else b)))
    x <- value_tr[[tr$kind]]$backward(rnorm(n, 0, 0.5), ir$values[[v]], tr$info)$x
    if (tr$kind %in% c("simplex", "ordered", "pd")) return(x)
    # each element inside its own bounds
    for (d in Filter(function(d) d$target == v && (d$truncated || d$dist == "dunif"), prior)) for (r in seq_len(d$n_rows)) {
      e <- if (d$dist == "dunif") d$rhs[c("min", "max")] else d$rhs[c("lower_", "upper_")]
      b <- vapply(as.list(e), function(b) as.numeric(eval(b, c(as.list(as.data.frame(d$grid)[r, , drop = FALSE]), ir$inputs),
        ir_fun_env())), 1)
      own <- ir_dist_support(d$dist)
      x[ir_row_elems(ir, ir$gid0[d$id] + r)] <- ir_from_free(rnorm(1, 0, 0.5), c(max(own[1L], b[1L]), min(own[2L], b[2L])))
    }
    x
  })
}

# An lkj_corr() matrix R is made of partial correlations 2 * R_cpc - 1 in the reference. `log_jac` = log |dR / dR_cpc|
corr_of <- function(cpc) {
  K <- as.integer(round((1 + sqrt(1 + 8 * length(cpc))) / 2))
  L <- diag(K)
  z <- 2 * cpc - 1
  jac <- length(z) * log(2)
  k <- 0
  for (i in seq_len(K)[-1L]) {
    left <- 1
    for (j in seq_len(i - 1L)) {
      k <- k + 1
      L[i, j] <- z[k] * sqrt(left)
      left <- left * (1 - z[k]^2)
      jac <- jac + (K - 1 - j) / 2 * log(1 - z[k]^2)
    }
    L[i, i] <- sqrt(left)
  }
  list(R = L %*% t(L), log_jac = jac)
}

# The log density that Stan computes at values on the natural scale, without the Jacobian of its transformations
stan_logdens <- function(s, points) {
  exe <- jaba.nuts:::stan_model(s$code)$exe_file()
  files <- file.path(tempfile("stan"), c("data.json", "par.json", "out.csv"))
  dir.create(dirname(files[1L]))
  on.exit(unlink(dirname(files[1L]), recursive = TRUE))
  cmdstanr::write_stan_json(s$data, files[1L])
  vapply(points, function(x) {
    cmdstanr::write_stan_json(s$to_stan(x), files[2L])
    out <- suppressWarnings(system2(exe, c("log_prob", paste0("constrained_params=", files[2L]), "jacobian=0", "data",
      paste0("file=", files[1L]), "output", paste0("file=", files[3L]), "sig_figs=17"), stdout = TRUE, stderr = TRUE))
    if (!is.null(attr(out, "status"))) stop(paste(out, collapse = "\n"))
    utils::read.csv(files[3L], comment.char = "#")$lp__
  }, 1)
}

# Largest relative difference between the program and the reference at random points. Discrete unknowns are summed over all their
# values in the reference: exp(ir_logjoint()) for each one
density_gap <- function(g, n = 3L, seed = 1L, points = NULL) {
  set.seed(seed)
  ref <- reference(g)
  s <- jaba.nuts:::stan_program(g)
  if (is.null(points)) points <- replicate(n, random_point(ref), simplify = FALSE)
  states <- NULL
  if (length(s$summed) > 0L) {
    states <- lapply(stats::setNames(nm = s$summed), function(v) {
      d <- Filter(function(d) d$target == v, ref$ir$decls)[[1L]]
      K <- if (d$dist == "dbern") 0:1 else seq_len(eval(tail(as.list(Find(function(e) is.call(e) && e[[1L]] == ":",
        all_calls(d$rhs))), 1L)[[1L]]))
      rep(list(K), prod(ref$ir$vars[[v]]$dims))
    })
    grid <- as.matrix(expand.grid(unlist(states, recursive = FALSE)))
    where <- rep(names(states), lengths(states))
  }
  natural <- list()
  want <- numeric()
  for (k in seq_along(points)) {
    x <- points[[k]]
    want[k] <- if (is.null(states)) ir_logjoint(ref$ir, x) else {
      lj <- apply(grid, 1L, function(z) ir_logjoint(ref$ir, c(x, lapply(split(z, factor(where, names(states))), unname))))
      max(lj) + log(sum(exp(lj - max(lj))))
    }
    for (v in grep("_cpc$", names(x), value = TRUE)) {
      R <- corr_of(x[[v]])
      want[k] <- want[k] - R$log_jac
      x[[sub("_cpc$", "", v)]] <- R$R
      x[[v]] <- NULL
    }
    natural[[k]] <- x
  }
  got <- stan_logdens(s, natural)
  max(abs(got - want) / pmax(1, abs(want)))
}

all_calls <- function(e) if (is.call(e)) c(list(e), unlist(lapply(as.list(e)[-1L], all_calls), recursive = FALSE))

# A model from a list of statements
model_of <- function(lines) eval(as.call(list(quote(jaba_model), as.call(c(quote(`{`), lines)))))
