# nuts_shape() reads the size of an expression from its form; the reference is the size of the value at random numbers
data <- list(n = 6L, K = 3L, item = rep(1:3, 2), row = 1:6, X = matrix(1:18 / 9, 6, 3), w = c(1, 2, 3), ok = c(TRUE, FALSE, TRUE))
set.seed(1)
unknowns <- list(
  s = 1.3, b = rnorm(3), th = rnorm(6), a = matrix(rnorm(9), 3), M = matrix(rnorm(18), 6), q = array(rnorm(36), c(3, 2, 6)),
  z = rep(1:2, 3)
)
funs <- list2env(list(
  softp = function(x) log1p(exp(x)), base0 = function(b) c(0, b), tot = function(x) sum(x), first = function(x) for (i in x) return(i),
  centre = function(x, by = 2) {
    y <- x * by
    return(y - mean(y))
  }
), parent = globalenv())
for (f in ls(funs)) environment(funs[[f]]) <- globalenv()
values <- jaba.nuts:::nuts_make_eval_env(data, funs)
sizes <- new.env(parent = values)
size <- function(x) as.integer(if (is.null(dim(x))) length(x) else dim(x))
for (v in names(unknowns)) assign(v, jaba.nuts:::nuts_unknown(size(unknowns[[v]])), envir = sizes)
values <- list2env(unknowns, parent = values)

test_that("the rules give the size of the value", {
  exprs <- alist(
    s * b, th + s, M * th, -b, (b + 1) * w, b / sum(b), pmax(b, 0), ifelse(row > 3, s, b[item]), plogis(M), exp(b) - w,
    b[item], b[1:2], b[-1], b[ok], b[z], b[2], a[item, ], a[item, 1], a[, 2], a[1, ], a[item, z], a[1:2, 1:2], a[1:2, z], a[, ], a[],
    a[item, 1, drop = FALSE], a[cbind(item, item)], M[row, 1:K], q[item, z, row], q[item, 1, row], q[, 1, ], q[, , 1], exp(a[item, ])[row, 2],
    X %*% b, b %*% b, b %*% a, a %*% b, X %*% a, t(b), t(M), t(b) %*% b, s %*% t(b), a[item, ] %*% b[1:3],
    sum(b), mean(M), inprod(b, b), max(b, 0), rowSums(M), colSums(M), c(0, b), c(b, M, 1), cbind(b, 1), cbind(M, th), cbind(0, b, a),
    rbind(b, 1), rbind(a, b, 0), rep(b, 2), rep(s, K), rep(b, each = 2), rep(b, times = w), rep(b, length.out = 5), matrix(b, 1),
    matrix(b), matrix(th, 3), matrix(th, ncol = 2), matrix(0 * s, K, K), diag(b), diag(a), inverse(a), cumsum(b), as.vector(M),
    (1:3) * b, seq_len(n) * th, seq(1, 3) + b, rowSums(X), softp(M), softp(b)[item], base0(b), centre(th), centre(by = b, x = s), tot(b) * w
  )
  for (e in exprs) expect_identical(jaba.nuts:::nuts_shape(e, sizes), size(eval(e, values)), label = deparse1(e))
})

test_that("a size that depends on the value of an unknown, or has no rule, stops", {
  for (e in alist(b[1:z[1]], seq_len(z[1]), rep(b, z[1]), b[z == 1], b[-z[1]], crossprod(b), first(b), first(b) + b)) {
    expect_error(jaba.nuts:::nuts_shape(e, sizes), "cannot be read from its form", label = deparse1(e))
  }
})

compile <- function(model, d, z = NULL) {
  g <- jaba.graph::jaba_graph(model, d)
  if (!is.null(z)) g <- do.call(jaba.graph::integrate_out, list(g, as.name(z)))
  suppressWarnings(jaba.nuts:::nuts_compile_graph(g))
}
normal <- function(x, m = 0) sum(dnorm(x, m, log = TRUE))

test_that("a mean that does not exist at the starting values still finds its axis", {
  d <- list(P = 4L, K = 2L, w = c(1, 2), person = rep(1:4, 2), dimn = rep(1:2, each = 4), y = seq(-1, 1, length.out = 8))
  # A = 0 at the start, where inverse(A) stops
  cp <- compile(jaba.graph::jaba_model({
    A ~ normal(0, 1, dim = c(K, K))
    m <- as.vector(inverse(A) %*% w)
    th ~ normal(m, 1, dim = c(P, K))
    y ~ normal(th[person, dimn], 1, observed = TRUE)
  }), d)
  set.seed(1)
  u <- rnorm(12)
  th <- matrix(u[5:12], 4)
  expect_equal(-cp$obj$fn(u), normal(u[1:4]) + normal(th, rep(solve(matrix(u[1:4], 2), d$w), each = 4)) + normal(d$y, th), tolerance = 1e-10)
})

test_that("a node that has no known size stops only where the size is needed", {
  d <- list(P = 3L, K = 2L, person = rep(1:3, 2), dimn = rep(1:2, each = 3), y = seq(-1, 1, length.out = 6))
  model <- function(prior) eval(bquote(jaba.graph::jaba_model({
    b ~ normal(0, 1, dim = K)
    v <- crossprod(b)
    th ~ .(prior)
    y ~ normal(th[person, dimn] + v[1], 1, observed = TRUE)
  })))
  expect_true(is.finite(compile(model(quote(normal(0, 1, dim = c(P, K)))), d)$obj$fn(rep(0.1, 8))))
  expect_error(compile(model(quote(normal(v, 1, dim = c(P, K)))), d), "crossprod")
})

test_that("the number of categories does not depend on the number of units or on the starting values", {
  log_softmax <- function(v) v - log(sum(exp(v)))
  forms <- list(
    list(quote(p <- b + e), function(b, e) b + e),
    # on the tape ifelse() is as long as its longest argument; at plain numbers it is as long as the test
    list(quote(p <- ifelse(flag > 0, b, e)), function(b, e) b)
  )
  for (form in forms) for (n in 3:4) {
    d <- list(N = n, flag = 1, person = rep_len(seq_len(n), 8), y = seq(-1, 1, length.out = 8))
    for (arg in list(quote(p), form[[1L]][[3L]])) {
      model <- eval(bquote(jaba.graph::jaba_model({
        b ~ normal(0, 1, dim = 3)
        e ~ normal(0, 1, dim = 3)
        mu ~ normal(0, 1, dim = 3)
        .(form[[1L]])
        z ~ categorical(logit = .(arg), dim = N)
        y ~ normal(mu[z[person]] + 0 * p[1], 1, observed = TRUE)
      })))
      # `b` and `e` could also be one value per unit
      if (n == 3L && is.call(arg)) {
        expect_error(compile(model, d, "z"), "cannot tell the categories")
        next
      }
      cp <- compile(model, d, "z")
      set.seed(n)
      u <- rnorm(9)
      lw <- log_softmax(form[[2L]](u[1:3], u[4:6]))
      lik <- vapply(seq_len(n), function(p) log(sum(exp(lw + vapply(u[7:9], function(m) normal(d$y[d$person == p], m), 1)))), 1)
      expect_equal(-cp$obj$fn(u), normal(u) + sum(lik), tolerance = 1e-10, label = paste(deparse1(arg), n))
    }
  }
})
