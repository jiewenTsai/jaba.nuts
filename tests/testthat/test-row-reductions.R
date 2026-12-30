# Largest difference between the compiled log density (without the Jacobian) and ir_logjoint() at random points
logdens_gap <- function(model, d) {
  g <- jaba.graph::jaba_graph(model, d)
  cp <- jaba.nuts:::nuts_compile_graph(g)
  tr <- jaba.graph::dsl_translate(model, d)
  d[names(tr$data)] <- tr$data
  d[names(tr$constants)] <- tr$constants
  ir <- jaba.graph::ir_compile(tr$code, d)
  set.seed(1)
  max(replicate(3, {
    u <- rnorm(length(cp$obj$par), 0, 0.5)
    expect_true(all(is.finite(cp$obj$gr(u))))
    part <- split(u, factor(names(cp$obj$par), cp$cont_unknowns))
    at <- lapply(cp$cont_unknowns, function(v) cp$transforms[[v]]$backward(part[[v]]))
    names(at) <- cp$cont_unknowns
    jac <- sum(vapply(at, function(a) a$log_jac, 1))
    abs(-cp$obj$fn(u) - jac - jaba.graph::ir_logjoint(ir, lapply(at, `[[`, "x")))
  }))
}

# K columns, J items, P persons, one row per person-item pair (or the first n of them)
row_data <- function(P = 4L, J = 3L, K = 2L, n = P * J) {
  set.seed(3)
  list(P = P, J = J, K = K, person = rep(seq_len(P), each = J)[seq_len(n)], item = rep(seq_len(J), P)[seq_len(n)],
    row = seq_len(n), X = matrix(rnorm(n * K), n, K), x = rnorm(n), z = rnorm(n), w = rnorm(K), y = rnorm(n))
}

test_that("a reduction over a row slice is one value per row, for every shape", {
  forms <- alist(
    sum_xb = sum(X[row, ] * b[1, ]), sum_name = sum(a[item, ] * w), sum2 = sum(a[item, ] * th[person, ]),
    inprod = inprod(a[item, ], th[person, ]), mean = mean(a[item, ]), prod = prod(a[item, ]),
    max = max(a[item, ]), min = min(a[item, ]), scalar = sum(a[item, ] * th[person, 1]),
    range = sum(a[item, 1:K] * w[1:K]), whole = sum(a[item, ] * exp(w)), rev = sum(X[row, ] * rev(w)),
    nested = sum((a[item, ] - mean(a[item, ]))^2), nested_total = sum(a[item, ] * mean(w)),
    in_red = sum(X[row, ] * max(a[item, ], 0)), two = sum(a[item, ], w), fun = exp(-sum(a[item, ]^2)) + x
  )
  # the usual case, rows = columns, one row, one column, one row and one column
  shapes <- list(row_data(), row_data(1L, 3L, 3L), row_data(n = 1L), row_data(K = 1L), row_data(K = 1L, n = 1L))
  for (nm in names(forms)) {
    m <- eval(bquote(jaba.graph::jaba_model({
      a ~ normal(0, 1, dim = c(J, K))
      b ~ normal(0, 1, dim = c(1, K))
      th ~ normal(0, 1, dim = c(P, K))
      y ~ normal(.(forms[[nm]]) + a[item, 1] + b[1, 1] + th[person, 1], 1, observed = TRUE)
    })))
    for (i in seq_along(shapes)) expect_lt(logdens_gap(m, shapes[[i]]), 1e-8, label = paste(nm, i))
  }
})

test_that("row reductions work in deterministic nodes, matrix products and vector arguments", {
  d <- row_data()
  d$k <- rep(1:2, 6)
  expect_lt(logdens_gap(jaba.graph::jaba_model({
    a ~ normal(0, 1, dim = c(J, K))
    b ~ normal(0, 1, dim = K)
    eta <- sum(a[item, ] * b) + X %*% b
    y ~ normal(eta, 1, observed = TRUE)
  }), d), 1e-8)
  expect_lt(logdens_gap(jaba.graph::jaba_model({
    a ~ normal(0, 1, dim = c(J, K))
    k ~ categorical(exp(a[item, ]) / sum(exp(a[item, ])), observed = TRUE)
  }), d), 1e-8)
})

test_that("max() and min() of two arguments compare the values of each row", {
  d <- row_data()
  expect_lt(logdens_gap(jaba.graph::jaba_model({
    b ~ normal(0, 1)
    a ~ normal(0, 1, dim = J)
    y ~ normal(max(b * x, z) + min(a[item], 0) + max(x, z), 1, observed = TRUE)
  }), d), 1e-8)
  d$l1 <- c(-1, 0, 1)
  d$l2 <- c(0, -2, 0.5)
  expect_lt(logdens_gap(jaba.graph::jaba_model({
    a ~ normal(0, 1, dim = J, lower = max(l1, l2))
    y ~ normal(a[item], 1, observed = TRUE)
  }), d), 1e-8)
})

test_that("reductions of whole vectors stay totals", {
  d <- row_data()
  expect_lt(logdens_gap(jaba.graph::jaba_model({
    b0 ~ normal(0, 1, dim = J)
    b <- b0 - mean(b0)
    y ~ normal(b[item] + sum(b0) + sum(b0[1:2]) + mean(x) + max(b0) + prod(b0) + inprod(b0, b0), 1, observed = TRUE)
  }), d), 1e-8)
})

test_that("reductions work around an enumerated latent variable", {
  d <- row_data(P = 2L, J = 3L, K = 3L)
  g <- jaba.graph::integrate_out(jaba.graph::jaba_graph(jaba.graph::jaba_model({
    v ~ lognormal(0, 1, dim = K)
    m ~ normal(0, 1, dim = c(K, K))
    c ~ categorical(v / sum(v), dim = P)
    y ~ normal(sum(m[c[person], ] * v), 1, observed = TRUE)
  }), d), c)
  cp <- jaba.nuts:::nuts_compile_graph(g)
  set.seed(1)
  u <- rnorm(12, 0, 0.5)
  v <- exp(u[1:3])
  mu <- matrix(u[4:12], 3) %*% v
  lik <- vapply(1:2, function(p) {
    log(sum(v / sum(v) * vapply(mu, function(e) prod(dnorm(d$y[d$person == p], e)), 1)))
  }, 1)
  expect_equal(-cp$obj$fn(u), sum(dnorm(u, log = TRUE)) + sum(lik), tolerance = 1e-10)
})

test_that("reductions with no clear meaning per row stop", {
  d <- row_data()
  d$from <- d$item * 0 + 1
  stops <- function(mu, msg) {
    m <- eval(bquote(jaba.graph::jaba_model({
      a ~ normal(0, 1, dim = c(J, K))
      b ~ normal(0, 1, dim = J)
      y ~ normal(.(mu) + a[item, 1] + b[item], 1, observed = TRUE)
    })))
    expect_error(jaba.nuts:::nuts_compile_graph(jaba.graph::jaba_graph(m, d)), msg)
  }
  stops(quote(sum(b[item])), "not the whole vector")
  stops(quote(sum(a[item, ] * b)), "same length")
  stops(quote(sum(cumsum(a[item, ]))), "whole vector")
  stops(quote(max(a[item, ], 0)), "empty index|whole slice")
  stops(quote(sum(b[from:item])), "same in every row")
  stops(quote(sum(X %*% w)), "not the whole vector")
  d$g <- d$item %% 2 + 1
  m <- jaba.graph::jaba_model({
    A ~ normal(0, 1, dim = c(2, J, K))
    y ~ normal(sum(A[g, , ]), 1, observed = TRUE)
  })
  expect_error(jaba.nuts:::nuts_compile_graph(jaba.graph::jaba_graph(m, d)), "two axes")
  share <- function(x) x / sum(x)
  environment(share) <- globalenv()
  old <- options(jaba.graph.custom_funs = list(share = share))
  on.exit(options(old))
  stops(quote(sum(share(a[item, ])^2)), "share")
})

test_that("the prior of a fixed element is in the model only with as_data = TRUE", {
  d <- list(v = c(3, -3, 2.5, -2), part = c(3, NA, 2.5, NA), k = rep(1:4, 2), y = c(3, -3, 2, -2, 3, -2, 2.5, -1))
  for (b in alist(normal(0, tau, dim = 4) |> fix(v), normal(0, tau, dim = 4) |> fix(part),
    normal(0, tau, dim = 4) |> fix(v, as_data = TRUE), normal(0, tau, dim = 4) |> fix(part, as_data = TRUE))) {
    m <- eval(bquote(jaba.graph::jaba_model({
      tau ~ half_normal(1)
      b ~ .(b)
      mu ~ normal(0, 1)
      y ~ normal(mu + b[k], 1) |> manifest()
    })))
    expect_lt(logdens_gap(m, d), 1e-8, label = deparse1(b))
  }
})

test_that("a fully fixed parameter does not inform its hyperparameters", {
  m <- jaba.graph::jaba_model({
    tau ~ half_normal(1)
    b ~ normal(0, tau, dim = 4) |> fix(v)
    mu ~ normal(0, 1)
    y ~ normal(mu + b[k], 1) |> manifest()
  })
  d <- list(v = c(3, -3, 2.5, -2), k = 1:4, y = c(3, -3, 2.5, -2))
  f <- suppressMessages(suppressWarnings(jaba.graph::fit(jaba.graph::jaba_graph(m, d),
    nuts(draws = 1000, warmup = 500, chains = 2, seed = 1))))
  expect_equal(coef(f)[["tau"]], sqrt(2 / pi), tolerance = 0.1)
})

test_that("every prior has the density of the reference", {
  priors <- alist(
    normal(0.5, 2), lognormal(0.3, 0.7), half_normal(2), student_t(4, 0.5, 2), exponential(1.5), gamma(2, 3), inv_gamma(2, 3),
    beta(2, 5), uniform(-1, 2), double_exponential(0.5, 2)
  )
  for (p in priors) {
    p$dim <- quote(J)
    rows <- substitute({
      b ~ P
      y ~ normal(b[item], 1) |> manifest()
    }, list(P = p))
    d <- list(J = 3L, item = rep(1:3, 4), y = seq(-1, 1, length.out = 12))
    expect_lt(logdens_gap(eval(call("model", rows), list(model = jaba.graph::jaba_model)), d), 1e-9, label = deparse1(p))
  }
})
