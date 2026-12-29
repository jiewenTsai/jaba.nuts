test_that("multi_normal(sd = scalar, corr = R) computes exact log_det_S across all K dims", {
  K <- 3L
  N <- 4L
  set.seed(1)
  X <- matrix(rnorm(N * K), nrow = N, ncol = K)
  R <- matrix(c(1, 0.4, 0.2, 0.4, 1, 0.3, 0.2, 0.3, 1), K, K)
  L_R <- t(chol(R))
  s <- 2.5
  Sigma <- (s^2) * R

  # Reference log-density using full Sigma = s^2 * R
  ref_lp <- sum(vapply(seq_len(N), function(i) {
    xi <- X[i, ]
    -0.5 * (K * log(2 * pi) + determinant(Sigma, logarithm = TRUE)$modulus[1L] +
              as.numeric(t(xi) %*% solve(Sigma, xi)))
  }, numeric(1)))

  # Path 1: fast Cholesky path with extra$corr_L
  lp_fast <- sum(jaba.nuts:::nuts_eval_lpdf(
    dist = "multi_normal", x = X,
    args = list(mu = rep(0, K), sd = s, corr = R),
    extra = list(corr_L = L_R, corr_log_det = 2 * sum(log(diag(L_R))))
  ))
  expect_equal(as.numeric(lp_fast), ref_lp, tolerance = 1e-10)

  # Path 2: fallback path without extra$corr_L
  lp_fb <- sum(jaba.nuts:::nuts_eval_lpdf(
    dist = "multi_normal", x = X,
    args = list(mu = rep(0, K), sd = s, corr = R),
    extra = list()
  ))
  expect_equal(as.numeric(lp_fb), ref_lp, tolerance = 1e-10)
})

test_that("2D ar1() and random_walk() treat rows as independent series along columns", {
  N <- 3L
  T_len <- 5L
  set.seed(2)
  X <- matrix(rnorm(N * T_len), nrow = N, ncol = T_len)
  rho <- 0.7
  sg <- 0.5
  sg0 <- 1.2

  ref_ar1 <- sum(dnorm(X[, 1L], 0, sg / sqrt(1 - rho^2), log = TRUE)) +
    sum(dnorm(X[, 2:T_len], rho * X[, 1:(T_len - 1L)], sg, log = TRUE))
  got_ar1 <- sum(jaba.nuts:::nuts_eval_lpdf("ar1", X, list(rho = rho, sigma = sg)))
  expect_equal(as.numeric(got_ar1), ref_ar1, tolerance = 1e-12)

  ref_rw <- sum(dnorm(X[, 1L], 0, sg0, log = TRUE)) +
    sum(dnorm(X[, 2:T_len], X[, 1:(T_len - 1L)], sg, log = TRUE))
  got_rw <- sum(jaba.nuts:::nuts_eval_lpdf("random_walk", X, list(sigma = sg, init_sigma = sg0)))
  expect_equal(as.numeric(got_rw), ref_rw, tolerance = 1e-12)
})

test_that("unsupported modifiers and dynamic bounds error explicitly instead of silently degrading", {
  d <- list(y = c(0.2, 0.5, 0.8), N = 3L)

  # Dynamic uniform bounds
  m_dyn <- jaba.graph::jaba_model({
    a ~ normal(0, 1)
    b ~ uniform(a, a + 2)
    y ~ normal(b, 1, observed = TRUE)
  })
  g_dyn <- jaba.graph::jaba_graph(m_dyn, d)
  expect_error(jaba.nuts:::nuts_compile_graph(g_dyn), "dynamic or non-static")

  # tie() modifier
  m_tie <- jaba.graph::jaba_model({
    b ~ normal(0, 1, dim = 2) |> tie(c(1, 1))
    y ~ normal(b[1], 1, observed = TRUE)
  })
  g_tie <- jaba.graph::jaba_graph(m_tie, d)
  expect_error(jaba.nuts:::nuts_compile_graph(g_tie), "tie\\(\\)")

  # cut() modifier
  m_cut <- jaba.graph::jaba_model({
    a ~ normal(0, 1) |> cut()
    y ~ normal(a, 1, observed = TRUE)
  })
  g_cut <- jaba.graph::jaba_graph(m_cut, d)
  expect_error(jaba.nuts:::nuts_compile_graph(g_cut), "cut\\(\\)")

  # ordered() with finite upper bound (beta)
  expect_error(
    jaba.nuts:::nuts_build_transform("p", dims = 3L, dist = "beta", ordered_axis = 1L),
    "upper bound"
  )

  # partial fix() on ordered(), lkj_corr, dirichlet
  expect_error(
    jaba.nuts:::nuts_build_transform("k", dims = 3L, dist = "normal", ordered_axis = 1L, fix_vals = c(0, NA, NA)),
    "partial fix"
  )
  expect_error(
    jaba.nuts:::nuts_build_transform("R", dims = c(2L, 2L), dist = "lkj_corr", fix_vals = c(1, 0, NA, 1)),
    "partial fix"
  )
  expect_error(
    jaba.nuts:::nuts_build_transform("p", dims = 3L, dist = "dirichlet", fix_vals = c(0.5, NA, NA)),
    "partial fix"
  )
})

test_that("nuts_nat_mat_to_u_mat round-trips aligned outer draws for Laplace recovery", {
  tr_id <- jaba.nuts:::nuts_build_transform("a", dims = 3L, dist = "normal")
  tr_pos <- jaba.nuts:::nuts_build_transform("s", dims = 2L, dist = "half_normal")
  tr_lkj <- jaba.nuts:::nuts_build_transform("R", dims = c(2L, 2L), dist = "lkj_corr")
  trs <- list(a = tr_id, s = tr_pos, R = tr_lkj)
  vars <- c("a", "s", "R")

  set.seed(11)
  u_orig <- matrix(rnorm(5L * (3L + 2L + 1L), 0, 0.5), nrow = 5L)
  nat <- jaba.nuts:::nuts_u_mat_to_nat_mat(u_orig, vars, trs)
  # Simulate a sign-flip alignment on `a`
  nat_flipped <- nat
  nat_flipped[, 1:3] <- -nat_flipped[, 1:3]

  u_rec <- jaba.nuts:::nuts_nat_mat_to_u_mat(nat_flipped, vars, trs)
  nat_back <- jaba.nuts:::nuts_u_mat_to_nat_mat(u_rec, vars, trs)
  expect_equal(nat_back, nat_flipped, tolerance = 1e-10)
  expect_equal(u_rec[, 1:3], -u_orig[, 1:3], tolerance = 1e-10)
})
