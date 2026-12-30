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

# Functions of the user: not elementwise, elementwise, and longer than their argument
own <- list(share = function(x) x / sum(x), scaled = function(m, s) m * exp(s), base0 = function(b) c(0, b))
own <- lapply(own, `environment<-`, globalenv())

test_that("a call that is not elementwise is aligned as a whole", {
  old <- options(jaba.graph.custom_funs = own)
  on.exit(options(old))
  d <- c(d, list(flag = 1, M = matrix(1:8 / 4, 2)))
  forms <- alist(
    cumsum = th ~ normal(0, cumsum(sk), dim = c(P, K)), rev = th ~ normal(0, 1 + rev(sk), dim = c(P, K)),
    own = th ~ normal(scaled(mk, sp), 1, dim = c(P, K)),
    matrix = th ~ normal(t(M), 1, dim = c(P, K)), test = th ~ normal(ifelse(flag > 0, mk, sk), 1, dim = c(P, K))
  )
  for (nm in names(forms)) expect_lt(gap(model(forms[[nm]]), d), 1e-9, label = nm)
  # jaba.graph takes no range and no share() here: compare with the same model in other words
  value <- function(th) jaba.nuts:::nuts_compile_graph(jaba.graph::jaba_graph(model(th), d))$obj$fn(1:8 / 8)
  expect_equal(value(quote(th ~ normal(0, sk[1:K], dim = c(P, K)))), value(quote(th ~ normal(0, sk, dim = c(P, K)))))
  expect_equal(value(quote(th ~ normal(0, share(sp), dim = c(P, K)))), value(quote(th ~ normal(0, sp / sum(sp), dim = c(P, K)))))
  expect_error(value(quote(th ~ normal(0, sp[1:3], dim = c(P, K)))), "no axis")
  expect_error(value(quote(th ~ normal(M, 1, dim = c(P, K)))), "no axis")
})

test_that("an observed matrix has the same axes, with or without missing values", {
  m <- matrix(1:8 / 8, 4)
  for (gone in list(integer(0), 2L)) {
    Y <- matrix(1:8 / 4, 4)
    Y[gone] <- NA
    value <- function(mu) {
      model <- eval(bquote(jaba.graph::jaba_model({
        m ~ normal(0, 1, dim = c(4, 2))
        Y ~ normal(.(mu), 1, observed = TRUE)
      })))
      -jaba.nuts:::nuts_compile_graph(jaba.graph::jaba_graph(model, c(d, list(Y = Y))))$obj$fn(as.vector(m))
    }
    by_hand <- function(mu) sum(dnorm(m, log = TRUE)) + sum(dnorm(Y, mu, log = TRUE), na.rm = TRUE)
    expect_equal(value(quote(m)), by_hand(m))
    expect_equal(value(quote(m + mk)), by_hand(m + rep(d$mk, each = 4)))
    expect_equal(value(quote(m + sp)), by_hand(m + d$sp))
  }
})

# The compiled density with `z` summed out, against the sum of exp(ir_logjoint()) over every state of `z`. `same` is the prior
# in words that jaba.graph takes
sum_gap <- function(prior, N, K, C = K, same = prior) {
  two <- identical(prior[[3L]][[1L]], quote(bernoulli))
  like <- if (two) quote(mu[1] * z[person, 1] + mu[2] * z[person, 2]) else quote(mu[z[person]])
  d <- list(N = N, K = K, C = C, person = rep(seq_len(N), 2), x = c(0.3, -0.6, 1, 0.2)[seq_len(N)], k01 = seq_len(K) - 1,
            y = seq(-1, 1, length.out = 2 * N), y0 = 0.3)
  model <- function(prior) eval(bquote(jaba.graph::jaba_model({
    a ~ normal(0, 1)
    b ~ normal(0, 1, dim = c(col = K))
    mu ~ normal(0, 1, dim = C)
    .(prior)
    y ~ normal(.(like), 1, observed = TRUE)
    y0 ~ normal(a + sum(b), 1, observed = TRUE)
  })))
  cp <- jaba.nuts:::nuts_compile_graph(jaba.graph::integrate_out(jaba.graph::jaba_graph(model(prior), d), z))
  tr <- jaba.graph::dsl_translate(model(same), d)
  ir <- jaba.graph::ir_compile(tr$code, c(d, tr$constants))
  set.seed(1)
  u <- rnorm(length(cp$obj$par))
  x <- split(u, factor(names(cp$obj$par), cp$cont_unknowns))
  states <- as.matrix(expand.grid(rep(list(if (two) 0:1 else seq_len(C)), if (two) N * K else N)))
  joint <- apply(states, 1, function(s) jaba.graph::ir_logjoint(ir, c(x, list(z = if (two) matrix(s, N) else s))))
  abs(-cp$obj$fn(u) - log(sum(exp(joint))))
}

test_that("an array of latent 0/1 values has the same axes", {
  named <- quote(z ~ bernoulli(logit = b, dim = c(row = N, col = K)))
  for (N in 2:3) expect_lt(sum_gap(named, N, 2L), 1e-9, label = paste("named", N))
  expect_lt(sum_gap(quote(z ~ bernoulli(logit = a * x - b, dim = c(N, K))), 3L, 2L), 1e-9)
  slice <- quote(z ~ bernoulli(logit = b[1:K], dim = c(N, K)))
  expect_lt(sum_gap(slice, 3L, 2L, same = quote(z ~ bernoulli(logit = b, dim = c(N, K)))), 1e-9)
  # `b` could be one value per row or per column
  expect_error(sum_gap(quote(z ~ bernoulli(logit = b, dim = c(N, K))), 2L, 2L), "several axes")
})

test_that("the categories are told from the units, or it stops", {
  old <- options(jaba.graph.custom_funs = own)
  on.exit(options(old))
  for (N in 2:4) {
    expect_lt(sum_gap(quote(z ~ categorical(logit = base0(b), dim = N)), N, 3L, 4L), 1e-9, label = paste("longer", N))
    expect_lt(sum_gap(quote(z ~ categorical(p = share(exp(b)), dim = N)), N, 3L, same = quote(z ~ categorical(logit = b, dim = N))), 1e-9,
              label = paste("share", N))
    both <- quote(z ~ categorical(logit = k01 * (a + x), dim = N))
    if (N == 3L) expect_error(sum_gap(both, N, 3L), "cannot tell") else expect_lt(sum_gap(both, N, 3L), 1e-9, label = paste("both", N))
  }
  # observed categories
  m <- jaba.graph::jaba_model({
    a ~ normal(0, 1)
    k ~ categorical(logit = k01 * (a + x), observed = TRUE)
  })
  expect_lt(gap(m, list(x = c(0.3, -0.6, 1, 0.2), k01 = c(0, 1), k = c(1, 2, 2, 1))), 1e-9)
})
