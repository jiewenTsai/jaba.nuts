# The density of the program against ir_logjoint(), at random points and with every constant. A program takes about 10 seconds
# to compile, so each one holds many distributions

skip_on_cran()
skip_if(is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE)), "CmdStan is not installed")

set.seed(1)
N <- 5L
J <- 3L
base <- list(N = N, J = J, K = 2L, person = rep(1:N, J), item = rep(1:J, each = N), row = 1:(N * J), x = rnorm(N * J),
  z = runif(N * J),
  X = matrix(rnorm(N * J * 2), N * J), w = c(0.4, 1.3), al = c(1.5, 2, 1), S2 = matrix(c(2, 0.3, 0.3, 1), 2), y = rnorm(N * J),
    lo = c(-1, 0.2, 0.5),
  hi = c(0.5, 2, 3), g = rep(1:2, length.out = N * J))

test_that("every prior", {
  priors <- alist(b01 = normal(0.5, 2), b02 = lognormal(0.3, 0.7), b03 = half_normal(2), b04 = student_t(4, 0.5, 2),
    b05 = exponential(1.5),
    b06 = gamma(2, 3), b07 = inv_gamma(2, 3), b08 = beta(2, 5), b09 = uniform(-1, 2), b10 = double_exponential(0.5, 2),
    b11 = asymmetric_laplace(0.2, 1.5, 0.3), b12 = logistic(0.4, 1.2), b13 = weibull(1.8, 2.5), b14 = beta_proportion(0.3, 4),
      b15 = pc_sd(1.5, 0.05),
    b16 = pc_prec(1.5, 0.05), b17 = half_flat(), b18 = shash(0.3, 1.2, 0.4, 0.8),
    # bounds: numbers, data, an expression, on one side or both, and beyond the range of the distribution
    b19 = normal(0.5, 2, lower = 0.3), b20 = normal(0.5, 2, upper = hi), b21 = normal(0.2, 1.5, lower = lo, upper = hi),
      b22 = lognormal(0.2, 1, upper = 3),
    b23 = student_t(5, 0, 1, lower = 0), b24 = exponential(1.5, lower = -1, upper = 2), b25 = gamma(2, 3, lower = lo),
      b26 = beta(2, 5, lower = 0.1, upper = 0.7),
    b27 = normal(0, 1, lower = max(lo, 0)), b28 = uniform(lo - 1, hi + 1), b29 = student_t(5, 0.2, 1, lower = -0.5, upper = 4),
    # parameters inside
    b30 = normal(b01, b03), b31 = gamma(b06 + 1, b05), b32 = normal(b01, b03, lower = lo))
  lines <- Map(function(v, p) {
    p$dim <- quote(J)
    call("~", as.name(v), p)
  }, names(priors), priors)
  sum_of <- Reduce(function(a, b) call("+", a, b), lapply(names(priors), function(v) call("[", as.name(v), quote(item))))
  m <- model_of(c(unname(lines), list(quote(f0 ~ flat()), bquote(y ~ normal(f0 + .(sum_of), 1, observed = TRUE)))))
  expect_lt(density_gap(jaba_graph(m, base)), 1e-10)
})

test_that("matrix and vector priors, series, and arrays", {
  m <- jaba_model({
    p ~ dirichlet(al)
    P ~ dirichlet(al, dim = J)
    R ~ lkj_corr(2.5, dim = 3)
    s ~ half_normal(1, dim = 3)
    mu ~ normal(0, 1, dim = 3)
    th ~ multi_normal(mu, sd = s, corr = R, dim = N)
    S ~ inv_wishart(5, S2)
    W ~ wishart(4, S2)
    u ~ multi_normal(w, cov = S, dim = N)
    v ~ multi_normal(w, prec = W)
    r ~ random_walk(0.7, 1.3, dim = N)
    rho ~ uniform(-0.9, 0.9)
    q ~ ar1(rho, 0.8, dim = N)
    # one value per row, per column, or for every element of an array
    sp ~ half_normal(1, dim = N)
    a1 ~ normal(w, sp, dim = c(N, K))
    a2 ~ normal(a1, 1, dim = c(N, K))
    a3 ~ gamma(2, 1, dim = c(N, K), lower = low)
    a4 ~ normal(0, s, dim = c(N, K, 3))
    k ~ normal(0, 2, dim = c(J, 2)) |> ordered()
    k1 ~ lognormal(0, 1, dim = 4) |> ordered()
    k2 ~ normal(0, 1, dim = c(3, K)) |> ordered(axis = 1)
    k3 ~ normal(0, 1, dim = 3, lower = -0.5) |> ordered()
    tt ~ normal(0, 1, dim = 4) |> tie(c(1, 2, 1, 3))
    t2 ~ normal(0, 2, dim = c(3, 2)) |> ordered() |> tie(tie2)
    k4 ~ normal(0, 2, dim = c(J, 2, K)) |> ordered(axis = 2)
    k5 ~ normal(0, 2, dim = c(J, 2, K)) |> ordered(axis = 2) |> tie(tie3)
    o3 ~ ordered_logistic(k4[item, 1, g], k4[item, , g], observed = TRUE)
    o4 ~ ordered_logistic(a1[person, 1], k5[item, , g], observed = TRUE)
    y ~ normal(p[item] + P[item, 2] + th[person, 3] + u[person, 1] * v[2] + r[person] + q[person] + a2[person, 2] + a3[person, 1] +
      a4[person, 1, item] + sum(a4[person, g, ]) + k[item, 1] + k1[2] + k2[item, 2] + k3[item] + tt[item] + sum(t2[item, ]), 1,
        observed = TRUE)
  })
  d <- c(base, list(low = matrix(seq(-0.5, 1, length.out = 2 * N), N), tie2 = rbind(c("a", "b"), c("c", "d"), c("a", "b")),
    o3 = rep(1:3, 5), o4 = rep(3:1, 5),
    tie3 = array(c("a", "c", NA, "b", "d", NA, "a", "e", NA, "b", "f", NA), c(3, 2, 2))))
  expect_lt(density_gap(jaba_graph(m, d)), 1e-10)
})

test_that("bounds that depend on parameters", {
  m <- jaba_model({
    a ~ normal(0, 1)
    b ~ uniform(a, a + 2)
    s ~ half_normal(1)
    top <- a + 3 * s
    d ~ normal(0, 1, dim = J)
    e ~ normal(d, s, dim = J, lower = d - 1)
    f ~ normal(0, 1, dim = c(J, K), lower = d, upper = top + 5)
    h ~ gamma(2, 1, lower = a)
    y ~ normal(b + e[item] + f[item, 1] + h, 1, observed = TRUE)
    y2 ~ normal(0.1 * a, 1, lower = a - 3, observed = TRUE)
  })
  points <- lapply(1:3, function(k) list(a = 0.1 * k, b = 1 + 0.1 * k, s = 0.5 * k, d = c(-0.2, 0.1, 0.3),
    e = c(-1, 0, 0.5) + k / 10,
    f = matrix(1:6 / 2, 3), h = 1 + k))
  expect_lt(density_gap(jaba_graph(m, c(base, list(y2 = c(-1, 0.4)))), points = points), 1e-10)
  # an answer below its bound is impossible
  s <- jaba.nuts:::stan_program(jaba_graph(m, c(base, list(y2 = c(-4, 0.4)))))
  expect_equal(stan_logdens(s, points[1L]), -Inf)
})

test_that("every distribution of the answers", {
  set.seed(2)
  n <- N * J
  d <- c(base, list(b01 = rbinom(n, 1, 0.5), n10 = rep(10, n), nn = rpois(n, 5) + 1, c3 = sample(3, n, TRUE),
    cnt = c(0L, rpois(n - 1, 2)), pos = rexp(n) + 0.05))
  d$b10 <- rbinom(n, 10, 0.4)
  d$bnn <- rbinom(n, d$nn, 0.4)
  for (v in c("y1", "y2", "y3", "y4", "y5", "y6", "y7", "y8")) d[[v]] <- rnorm(n)
  for (v in paste0("p", 1:5)) d[[v]] <- d$pos
  for (v in paste0("c", 1:6)) d[[paste0("o", substring(v, 2))]] <- d$c3
  for (v in paste0("k", 1:5)) d[[v]] <- d$cnt
  for (v in c("i1", "i2", "i3")) d[[v]] <- d$b01
  d[c("m1", "m2", "m3")] <- list(d$b10, d$bnn, d$bnn)
  d$Y <- matrix(rnorm(2 * N), N)
  d$pr <- d$z
  m <- jaba_model({
    a ~ normal(0, 1, dim = J)
    b ~ normal(0, 1)
    s ~ half_normal(1)
    phi ~ gamma(2, 1)
    zi ~ beta(1, 1)
    cut ~ normal(0, 2, dim = c(J, 2)) |> ordered()
    cc ~ normal(0, 2, dim = 2) |> ordered()
    st ~ normal(0, 1, dim = c(J, 2))
    di ~ lognormal(0, 0.5, dim = c(J, 2))
    nom ~ normal(0, 1, dim = c(J, 3))
    pi ~ dirichlet(al)
    M ~ normal(0, 1, dim = c(N, 2))
    eta <- a[item] + b * x
    i1 ~ bernoulli(logit = eta, observed = TRUE)
    i2 ~ bernoulli(probit = eta, observed = TRUE)
    i3 ~ bernoulli(p = plogis(eta) * (1 - zi) + zi, observed = TRUE)
    m1 ~ binomial(n10, logit = eta, observed = TRUE)
    m2 ~ binomial(nn, probit = eta, observed = TRUE)
    m3 ~ binomial(nn, p = zi, observed = TRUE)
    k1 ~ poisson(log = eta, observed = TRUE)
    k2 ~ poisson(s, observed = TRUE)
    k3 ~ negative_binomial(log = eta, phi = phi, observed = TRUE)
    k4 ~ negative_binomial(mu = exp(b) + s, phi = phi, observed = TRUE)
    k5 ~ zero_inflated_poisson(log = eta, zi = zi, observed = TRUE)
    o1 ~ ordered_logistic(eta, cut[item, ], observed = TRUE)
    o2 ~ ordered_probit(eta, cc, observed = TRUE)
    o3 ~ ordered_logistic(eta, cc, scale = exp(0.3 * x), observed = TRUE)
    o4 ~ partial_credit(eta, st[item, ], observed = TRUE)
    o5 ~ partial_credit(eta, st[item, ], di[item, ], observed = TRUE)
    o6 ~ categorical(logit = nom[item, ] * x, observed = TRUE)
    c3 ~ categorical(p = pi, observed = TRUE)
    y1 ~ normal(eta, exp(0.2 * x), observed = TRUE)
    y2 ~ student_t(phi + 1, eta, s, observed = TRUE)
    y3 ~ double_exponential(eta, s, observed = TRUE)
    y4 ~ asymmetric_laplace(eta, s, 0.8, observed = TRUE)
    y5 ~ shash(eta, s, skew = b, tail = phi, observed = TRUE)
    y6 ~ logistic(eta, s, observed = TRUE)
    y7 ~ mixture(zi, normal(b, 1), student_t(4, eta, s), observed = TRUE)
    y8 ~ mixture(pi, normal(b, 1), normal(-b, s), logistic(0, 1), observed = TRUE)
    p1 ~ lognormal(eta, s, observed = TRUE)
    p2 ~ gamma(phi, phi / exp(eta), observed = TRUE)
    p3 ~ weibull(phi, exp(eta), observed = TRUE)
    p4 ~ exponential(exp(eta), observed = TRUE)
    p5 ~ inv_gamma(phi, s, observed = TRUE)
    pr ~ beta_proportion(plogis(eta), phi, observed = TRUE)
    Y ~ multi_normal(M[1, ], cov = S2, observed = TRUE)
    y ~ loglik(-0.5 * (y - eta)^2 - log(s) + M[person, 2], observed = TRUE)
  })
  expect_lt(density_gap(jaba_graph(m, d)), 1e-10)
})

test_that("a vector argument belongs to the axis of the array that it fits", {
  d <- list(P = 4L, K = 2L, G = 3L, person = rep(1:4, 2), dimn = rep(1:2, each = 4), g = rep(1:3, length.out = 8),
    y = seq(-1, 1, length.out = 8),
    sk = c(0.5, 3), mk = c(-2, 2), sp = c(0.5, 1, 2, 4), lo = c(-1, 0.5), flag = 1, M = matrix(1:8 / 4, 2))
  old <- options(jaba.graph.custom_funs = list(scaled = function(m, s) m * exp(s)))
  on.exit(options(old))
  priors <- alist(normal(0, sk), normal(mk, 1), normal(0, sp), normal(mk, sp), normal(2 * mk + 1, exp(sk)),
    normal(mk - mean(mk), 1), student_t(4, mk, sk),
    normal(0, 1, lower = lo), uniform(lo - 1, lo + 2), normal(0, cumsum(sk)), normal(0, 1 + rev(sk)), normal(scaled(mk, sp), 1),
      normal(t(M), 1),
    normal(ifelse(flag > 0, mk, sk), 1), normal(mu, s), normal(0, 1, lower = sp - 3, upper = lo + 5))
  v <- paste0("t", seq_along(priors))
  lines <- Map(function(v, p) {
    p$dim <- quote(c(P, K))
    call("~", as.name(v), p)
  }, v, priors)
  sum_of <- Reduce(function(a, b) call("+", a, b), lapply(v, function(v) call("[", as.name(v), quote(person), quote(dimn))))
  m <- model_of(c(alist(mu ~ normal(0, 1, dim = P), s ~ lognormal(0, 1, dim = K), h ~ lognormal(0, 1, dim = G)), unname(lines),
    list(quote(q ~ normal(0, h, dim = c(P, K, G))), bquote(y ~ normal(.(sum_of) + q[person, dimn, g], 1, observed = TRUE)))))
  expect_lt(density_gap(jaba_graph(m, d)), 1e-10)
  # the names of the axes decide when the sizes do not
  d <- list(y = 1:4 / 4, r = c(1, 2, 1, 2), c = c(1, 1, 2, 2))
  named <- jaba_model({
    b ~ normal(0, 1, dim = c(col = 2))
    th ~ normal(b, 1, dim = c(row = 2, col = 2))
    y ~ normal(th[r, c], 1, observed = TRUE)
  })
  expect_match(stan_code(jaba_graph(named, d)), "for (j in 1:2) target += normal_lpdf(th[, j] | b[j], 1);", fixed = TRUE)
  open <- jaba_model({
    b ~ normal(0, 1, dim = 2)
    th ~ normal(b, 1, dim = c(2, 2))
    y ~ normal(th[r, c], 1, observed = TRUE)
  })
  expect_error(stan_code(jaba_graph(open, d)), "multiple axes")
})

test_that("the half-t distributions, and a registered one that Stan does not know", {
  register_distribution("other", "mu", \(x, mu) dnorm(x, mu, log = TRUE))
  m <- jaba_model({
    s ~ half_t(3, 1.5, dim = 2)
    v ~ half_t_var(3, 1.5)
    y ~ normal(s[g], sqrt(v), observed = TRUE)
  })
  d <- list(y = c(0.2, 1, -0.4), g = c(1, 2, 1))
  x <- list(s = c(0.4, 1.7), v = 0.8)
  expect_lt(density_gap(jaba_graph(m, d), points = list(x)), 1e-10)
  bad <- jaba_model({
    s ~ other(1)
    y ~ normal(s, 1, observed = TRUE)
  })
  expect_error(stan_code(jaba_graph(bad, d)), "other\\(\\) has no density")
})

test_that("multi_normal() from standard deviations and correlations", {
  R3 <- matrix(c(1, 0.4, 0.2, 0.4, 1, 0.3, 0.2, 0.3, 1), 3)
  d <- list(N = 4L, g = c(1, 2, 2, 1), m0 = c(0, 1), R3 = R3, R2 = matrix(c(1, 0.5, 0.5, 1), 2),
    G2 = array(rep(c(1, 0.5, 0.5, 1, 1, -0.2, -0.2, 1), 1), c(2, 2, 2)),
    mf = rbind(c(NA, NA), c(0.3, NA), c(NA, 1), c(0, 0)), Y = matrix(1:12 / 6, 4), Z = matrix(1:8 / 6, 4), y = 1:4 / 4)
  m <- jaba_model({
    s ~ half_normal(1, dim = 2)
    s1 ~ half_normal(1, dim = 3)
    sg ~ half_normal(1, dim = c(2, 2))
    R ~ lkj_corr(1.5, dim = 2)
    F ~ lkj_corr(1, dim = 2) |> fix(R2)
    Y ~ multi_normal(z0, sd = s1, corr = R3, observed = TRUE)
    u ~ multi_normal(m0, sd = s, corr = R, dim = N) |> fix(mf)
    v ~ multi_normal(m0, sd = sg[g, ], corr = R, dim = N)
    w ~ multi_normal(m0, sd = exp(s), corr = F, dim = N)
    Z ~ multi_normal(m0, cov = G2[, , k], observed = TRUE)
    y ~ normal(u[row, 1] + v[row, 2] + w[row, 1], 1, observed = TRUE)
  })
  d[c("z0", "row", "k")] <- list(c(0, 0, 0), 1:4, c(1, 2, 1, 1))
  expect_lt(density_gap(jaba_graph(m, d)), 1e-10)
})

test_that("latent() names a latent variable, and integrate_out() asks for what NUTS does not do", {
  m <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N) |> latent()
    y ~ bernoulli(logit = theta[person] - b[item]) |> manifest()
  })
  g <- jaba.graph::jaba_graph(m, jaba.graph::jaba_data(matrix(c(1, 0, 1, 1, 0, 1), 3, 2)))
  expect_match(stan_code(g), "theta")
  open <- jaba.graph::undo(g, theta)
  expect_error(stan_code(jaba.graph::integrate_out(open, theta)), "undo(g, theta)", fixed = TRUE)
})

test_that("censor() stops for a density of our own without a cumulative function", {
  m <- jaba.graph::jaba_model({
    s ~ half_normal(2)
    y ~ half_t(3, s) |> censor(upper = 2) |> manifest()
  })
  expect_error(stan_code(jaba.graph::jaba_graph(m, list(y = c(0.5, 1, 2)))), "censor\\(\\) is not available for half_t")
})
