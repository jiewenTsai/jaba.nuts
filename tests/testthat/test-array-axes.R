# One value per row or column of an array parameter. `logdens_gap()` compares with ir_logjoint(), as in test-row-reductions.R
gap <- function(model, d) {
  cp <- jaba.nuts:::nuts_compile_graph(jaba.graph::jaba_graph(model, d))
  tr <- jaba.graph::dsl_translate(model, d)
  ir <- jaba.graph::ir_compile(tr$code, c(d, tr$constants))
  set.seed(1)
  max(replicate(3, {
    u <- rnorm(length(cp$obj$par), 0, 0.5)
    expect_true(all(is.finite(cp$obj$gr(u))))
    part <- split(u, factor(names(cp$obj$par), cp$cont_unknowns))
    at <- lapply(stats::setNames(nm = cp$cont_unknowns), function(v) cp$transforms[[v]]$backward(part[[v]]))
    abs(-cp$obj$fn(u) - sum(vapply(at, function(a) a$log_jac, 1)) - jaba.graph::ir_logjoint(ir, lapply(at, `[[`, "x")))
  }))
}

d <- list(P = 4L, K = 2L, G = 3L, person = rep(1:4, 2), dimn = rep(1:2, each = 4), y = seq(-1, 1, length.out = 8),
  sk = c(0.5, 3), mk = c(-2, 2), sp = c(0.5, 1, 2, 4), lo = c(-1, 0.5))
like <- quote(y ~ normal(th[person, dimn], 1) |> manifest())
model <- function(...) eval(as.call(list(quote(jaba.graph::jaba_model), as.call(c(quote(`{`), ..., like)))))

test_that("a vector argument belongs to the axis it fits", {
  forms <- alist(
    data_sd = th ~ normal(0, sk, dim = c(P, K)), data_mean = th ~ normal(mk, 1, dim = c(P, K)),
    row_sd = th ~ normal(0, sp, dim = c(P, K)), both = th ~ normal(mk, sp, dim = c(P, K)),
    expression = th ~ normal(2 * mk + 1, exp(sk), dim = c(P, K)), total = th ~ normal(mk - mean(mk), 1, dim = c(P, K)),
    other = th ~ student_t(4, mk, sk, dim = c(P, K)), lower = th ~ normal(0, 1, dim = c(P, K), lower = lo),
    uniform = th ~ uniform(lo - 1, lo + 2, dim = c(P, K)), one = th ~ normal(0, 1, dim = c(P, K))
  )
  for (nm in names(forms)) expect_lt(gap(model(forms[[nm]]), d), 1e-9, label = nm)
})

test_that("unknown vectors, named axes and three axes", {
  expect_lt(gap(model(quote(s ~ half_normal(1, dim = K)), quote(m ~ normal(0, 1, dim = K)), quote(th ~ normal(m, s, dim = c(P, K)))), d), 1e-9)
  sq <- c(d[c("K", "sk")], list(y = c(-1, 0, 0.5, 1), person = c(1, 2, 1, 2), dimn = c(1, 1, 2, 2)))
  expect_lt(gap(model(quote(s ~ half_normal(1, dim = c(col = K))), quote(th ~ normal(0, s, dim = c(row = K, col = K)))), sq), 1e-9)
  expect_lt(gap(model(quote(s ~ half_normal(1, dim = c(row = K))), quote(th ~ normal(0, s, dim = c(row = K, col = K)))), sq), 1e-9)
  expect_error(gap(model(quote(th ~ normal(0, sk, dim = c(K, K)))), sq), "axes")
  a3 <- jaba.graph::jaba_model({
    s ~ half_normal(1, dim = G)
    q ~ normal(0, s, dim = c(P, K, G))
    y ~ normal(q[person, dimn, g], 1) |> manifest()
  })
  expect_lt(gap(a3, c(d, list(g = rep(1:3, length.out = 8)))), 1e-9)
})
