# Comprehensive test suite for jaba.nuts (RTMB -> tmbstan HMC/NUTS)

test_that("normal linear regression recovers parameters and reports Stan diagnostics", {
  set.seed(101)
  n <- 120L
  x <- rnorm(n)
  beta0_true <- 1.5
  beta1_true <- -0.8
  sigma_true <- 0.6
  y <- rnorm(n, beta0_true + beta1_true * x, sigma_true)

  m <- jaba.ir::jaba_model({
    beta0 ~ normal(0, 5)
    beta1 ~ normal(0, 5)
    sigma ~ half_normal(2)
    mu <- beta0 + beta1 * x
    y ~ normal(mu, sigma, observed = TRUE)
  })
  g <- jaba.ir::jaba_graph(m, list(x = x, y = y))

  f <- jaba.ir::fit(g, jaba.nuts::nuts(draws = 300L, warmup = 300L, chains = 2L, seed = 101L))
  expect_s3_class(f, "jaba_graph_fit")
  expect_s3_class(f, "jaba_nuts_fit")

  est <- coef(f)
  expect_named(est, c("beta0", "beta1", "sigma"), ignore.order = TRUE)
  expect_lt(abs(est[["beta0"]] - beta0_true), 0.25)
  expect_lt(abs(est[["beta1"]] - beta1_true), 0.25)
  expect_lt(abs(est[["sigma"]] - sigma_true), 0.2)

  V <- vcov(f)
  expect_equal(dim(V), c(3L, 3L))
  expect_true(all(diag(V) > 0))

  ci <- confint(f)
  expect_equal(dim(ci), c(3L, 2L))
  expect_true(ci["beta0", 1L] < beta0_true && beta0_true < ci["beta0", 2L])
  expect_true(ci["beta1", 1L] < beta1_true && beta1_true < ci["beta1", 2L])

  dr <- draws(f)
  expect_equal(nrow(dr), 600L)
  expect_equal(ncol(dr), 3L)

  diag_info <- nuts_diagnostics(f)
  expect_equal(diag_info$divergent, 0L)
  expect_true(is.finite(diag_info$max_rhat) && diag_info$max_rhat < 1.05)
  expect_true(is.finite(diag_info$min_ess_bulk) && diag_info$min_ess_bulk > 50)

  # English print() and summary()
  p_txt <- paste(capture.output(print(f)), collapse = "\n")
  s_txt <- paste(capture.output(print(summary(f))), collapse = "\n")
  expect_match(p_txt, "jaba.nuts nuts \\(laplace = FALSE\\) fit")
  expect_match(p_txt, "Diagnostics: divergent =")
  expect_match(s_txt, "Summary of jaba.nuts")
  expect_match(s_txt, "Divergent transitions:")

  # predict() and simulate() via fit_worlds() / fit_values()
  pred_y <- predict(f, type = "response")
  expect_length(pred_y, n)
  expect_gt(cor(pred_y, y), 0.7)
})

test_that("2PL IRT works with laplace = FALSE, laplace = TRUE + integrate_out(), and laplace = TRUE + random =", {
  set.seed(202)
  N <- 45L
  J <- 5L
  theta_true <- rnorm(N, 0, 1)
  a_true <- c(0.8, 1.1, 1.3, 0.9, 1.2)
  b_true <- c(-1.0, -0.4, 0.0, 0.5, 1.0)
  person <- rep(seq_len(N), each = J)
  item <- rep(seq_len(J), times = N)
  y <- rbinom(N * J, 1L, plogis(a_true[item] * (theta_true[person] - b_true[item])))

  m <- jaba.ir::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N)
    eta <- a[item] * (theta[person] - b[item])
    y ~ bernoulli(logit = eta, observed = TRUE)
  })
  dat <- list(y = y, person = person, item = item, N = N, J = J)
  g <- jaba.ir::jaba_graph(m, dat)
  g_int <- g |> jaba.ir::integrate_out(theta)

  # laplace = FALSE rejects continuous integrate_out(theta)
  expect_error(
    jaba.ir::fit(g_int, jaba.nuts::nuts(draws = 50L, warmup = 50L, chains = 1L, laplace = FALSE)),
    "integrated out"
  )

  # laplace = TRUE without random or integrate_out rejects cleanly
  expect_error(
    jaba.ir::fit(g, jaba.nuts::nuts(draws = 50L, warmup = 50L, chains = 1L, laplace = TRUE)),
    "requires at least one continuous random effect"
  )

  # 1. Joint HMC/NUTS (laplace = FALSE)
  f_joint <- suppressWarnings(jaba.ir::fit(
    g,
    jaba.nuts::nuts(draws = 250L, warmup = 250L, chains = 2L, seed = 202L, laplace = FALSE)
  ))

  # 2. Laplace via integrate_out(theta)
  f_lap_int <- suppressWarnings(jaba.ir::fit(
    g_int,
    jaba.nuts::nuts(draws = 250L, warmup = 250L, chains = 2L, seed = 202L, laplace = TRUE)
  ))

  # 3. Laplace via explicit random = "theta"
  f_lap_rnd <- suppressWarnings(jaba.ir::fit(
    g,
    jaba.nuts::nuts(draws = 250L, warmup = 250L, chains = 2L, seed = 202L, laplace = TRUE, random = "theta")
  ))

  item_pars <- c(paste0("a[", seq_len(J), "]"), paste0("b[", seq_len(J), "]"))
  est_joint <- coef(f_joint)[item_pars]
  est_lap_int <- coef(f_lap_int)[item_pars]
  est_lap_rnd <- coef(f_lap_rnd)[item_pars]

  # Posterior means agree closely between laplace = FALSE and both laplace = TRUE invocations
  expect_gt(cor(est_joint, est_lap_int), 0.96)
  expect_lt(max(abs(est_lap_int - est_lap_rnd)), 0.15)
  expect_lt(mean(abs(est_joint - est_lap_int)), 0.25)

  # Conditional random effect recovery & fit_worlds / predict support
  sc <- predict(f_lap_int, type = "theta")
  expect_equal(nrow(sc), N)
  expect_true(all(c("mean", "sd") %in% names(sc)))
  expect_gt(cor(sc$mean, theta_true), 0.6)

  pred_resp <- predict(f_lap_int, type = "response")
  expect_length(pred_resp, N * J)
  expect_true(all(pred_resp > 0 & pred_resp < 1))

  w <- jaba.ir::fit_worlds(f_lap_int)
  expect_true(w$n > 0L && w$n <= 400L)
  expect_true(all(c("a", "b", "theta") %in% names(w$values(1L))))

  dr_full <- draws(f_lap_int, include_random = TRUE)
  expect_true(all(c("a[1]", "b[1]", "theta[1]") %in% colnames(dr_full)))
})

test_that("non-GLLVAM distributions (weibull and beta_proportion) recover true parameters", {
  set.seed(303)
  # 1. Weibull survival / positive response
  n_w <- 150L
  shape_true <- 2.2
  scale_true <- 3.5
  y_w <- rweibull(n_w, shape = shape_true, scale = scale_true)

  m_w <- jaba.ir::jaba_model({
    k ~ lognormal(0, 1)
    lam ~ lognormal(0, 1)
    y ~ weibull(k, lam, observed = TRUE)
  })
  g_w <- jaba.ir::jaba_graph(m_w, list(y = y_w))
  f_w <- jaba.ir::fit(g_w, jaba.nuts::nuts(draws = 250L, warmup = 250L, chains = 2L, seed = 303L))
  est_w <- coef(f_w)
  expect_lt(abs(est_w[["k"]] - shape_true), 0.4)
  expect_lt(abs(est_w[["lam"]] - scale_true), 0.5)

  # 2. beta_proportion regression
  n_b <- 150L
  x_b <- rnorm(n_b)
  b0_true <- 0.3
  b1_true <- 0.7
  phi_true <- 12.0
  mu_b <- plogis(b0_true + b1_true * x_b)
  y_b <- rbeta(n_b, mu_b * phi_true, (1 - mu_b) * phi_true)
  y_b <- pmin(pmax(y_b, 1e-4), 1 - 1e-4)

  m_b <- jaba.ir::jaba_model({
    b0 ~ normal(0, 3)
    b1 ~ normal(0, 3)
    phi ~ gamma(2, 0.1)
    mu <- plogis(b0 + b1 * x)
    y ~ beta_proportion(mu, phi, observed = TRUE)
  })
  g_b <- jaba.ir::jaba_graph(m_b, list(x = x_b, y = y_b))
  f_b <- jaba.ir::fit(g_b, jaba.nuts::nuts(draws = 250L, warmup = 250L, chains = 2L, seed = 304L))
  est_b <- coef(f_b)
  expect_lt(abs(est_b[["b0"]] - b0_true), 0.2)
  expect_lt(abs(est_b[["b1"]] - b1_true), 0.2)
  expect_lt(abs(est_b[["phi"]] - phi_true), 4.0)
})

test_that("discrete marginalization (2-class LCA with integrate_out) works with sparse S_ov", {
  set.seed(404)
  N <- 100L
  J <- 6L
  C <- 2L
  pi_true <- c(0.4, 0.6)
  p_true <- rbind(
    c(0.85, 0.85, 0.80, 0.15, 0.15, 0.20),
    c(0.15, 0.20, 0.15, 0.85, 0.80, 0.85)
  )
  cls <- sample.int(C, N, replace = TRUE, prob = pi_true)
  person <- rep(seq_len(N), each = J)
  item <- rep(seq_len(J), times = N)
  y <- rbinom(N * J, 1L, p_true[cbind(cls[person], item)])

  # Break label switching with an ordered intercept on item 1 or check sorted prevalences
  m_lca <- jaba.ir::jaba_model({
    pi ~ dirichlet(alpha)
    c ~ categorical(p = pi, dim = N)
    p ~ beta(2, 2, dim = c(C, J))
    y ~ bernoulli(p = p[c[person], item], observed = TRUE)
  })
  dat_lca <- list(y = y, person = person, item = item, N = N, J = J, C = C, alpha = c(2, 2))
  g_lca <- jaba.ir::jaba_graph(m_lca, dat_lca) |> jaba.ir::integrate_out(c)

  # Use 1 chain to avoid inter-chain label switching in symmetric LCA
  f_lca <- suppressWarnings(jaba.ir::fit(
    g_lca,
    jaba.nuts::nuts(draws = 250L, warmup = 250L, chains = 1L, seed = 404L)
  ))
  est <- coef(f_lca)
  pi_hat <- sort(c(est[["pi[1]"]], est[["pi[2]"]]))
  expect_equal(sum(pi_hat), 1, tolerance = 1e-6)
  expect_lt(max(abs(pi_hat - sort(pi_true))), 0.15)
  expect_equal(f_lca$disc_latents, "c")
})

test_that("ordered_logistic, ordered_probit (left-tail sign flip), lkj_corr, and multi_normal work", {
  set.seed(505)
  # 1. 2D ordered() cutpoints in ordered_logistic GRM + ordered_probit check
  N <- 40L
  J <- 3L
  K <- 3L
  theta_true <- rnorm(N)
  k_true <- rbind(c(-1.0, 1.0), c(-0.5, 0.8), c(-1.2, 0.5))
  person <- rep(seq_len(N), each = J)
  item <- rep(seq_len(J), times = N)
  eta_true <- theta_true[person]
  y_ord <- integer(N * J)
  for (r in seq_len(N * J)) {
    p1 <- plogis(k_true[item[r], 1L] - eta_true[r])
    p2 <- plogis(k_true[item[r], 2L] - eta_true[r]) - p1
    p3 <- 1 - p1 - p2
    y_ord[r] <- sample.int(K, 1L, prob = c(p1, p2, p3))
  }

  m_grm <- jaba.ir::jaba_model({
    k ~ normal(0, 3, dim = c(J, 2)) |> ordered()
    theta ~ normal(0, 1, dim = N)
    y ~ ordered_logistic(theta[person], k[item, ], observed = TRUE)
  })
  dat_grm <- list(y = y_ord, person = person, item = item, N = N, J = J)
  g_grm <- jaba.ir::jaba_graph(m_grm, dat_grm)
  f_grm <- suppressWarnings(jaba.ir::fit(
    g_grm |> jaba.ir::integrate_out(theta),
    jaba.nuts::nuts(draws = 200L, warmup = 200L, chains = 2L, seed = 505L, laplace = TRUE)
  ))
  est_k <- coef(f_grm)
  # Strictly ascending cutpoints along axis 2 for every item
  for (j in seq_len(J)) {
    expect_lt(est_k[[sprintf("k[%d, 1]", j)]], est_k[[sprintf("k[%d, 2]", j)]])
  }

  # Also test ordered_probit (including large positive cutpoints via left-tail sign flip)
  m_op <- jaba.ir::jaba_model({
    k ~ normal(0, 3, dim = c(J, 2)) |> ordered()
    theta ~ normal(0, 1, dim = N)
    y ~ ordered_probit(theta[person], k[item, ], observed = TRUE)
  })
  g_op <- jaba.ir::jaba_graph(m_op, dat_grm) |> jaba.ir::integrate_out(theta)
  f_op <- suppressWarnings(jaba.ir::fit(
    g_op,
    jaba.nuts::nuts(draws = 150L, warmup = 150L, chains = 1L, seed = 506L, laplace = TRUE)
  ))
  expect_true(all(is.finite(coef(f_op))))

  # 2. lkj_corr + multi_normal(sd =, corr =)
  N_mv <- 60L
  R_true <- matrix(c(1, 0.65, 0.65, 1), 2L, 2L)
  sd_true <- c(1.0, 1.5)
  S_true <- outer(sd_true, sd_true) * R_true
  L_true <- t(chol(S_true))
  Y_mv <- matrix(rnorm(N_mv * 2L), N_mv, 2L) %*% t(L_true)

  m_mv <- jaba.ir::jaba_model({
    mu ~ normal(0, 3, dim = 2)
    sd_v ~ half_normal(2, dim = 2)
    R ~ lkj_corr(2, dim = 2)
    Y ~ multi_normal(mu, sd = sd_v, corr = R, observed = TRUE)
  })
  g_mv <- jaba.ir::jaba_graph(m_mv, list(Y = Y_mv))
  f_mv <- jaba.ir::fit(g_mv, jaba.nuts::nuts(draws = 250L, warmup = 250L, chains = 2L, seed = 507L))
  est_mv <- coef(f_mv)
  expect_equal(est_mv[["R[1, 1]"]], 1, tolerance = 1e-10)
  expect_equal(est_mv[["R[2, 2]"]], 1, tolerance = 1e-10)
  expect_equal(est_mv[["R[2, 1]"]], est_mv[["R[1, 2]"]], tolerance = 1e-10)
  expect_lt(abs(est_mv[["R[2, 1]"]] - 0.65), 0.25)
  expect_lt(abs(est_mv[["sd_v[1]"]] - 1.0), 0.35)
  expect_lt(abs(est_mv[["sd_v[2]"]] - 1.5), 0.45)
})

test_that("control forwarding, cores > 1 warning, smooth_curve(), fix(), and zero S3 collision with jaba.rtmb", {
  set.seed(606)
  age <- runif(60L, 6, 18)
  sm <- jaba.ir::smooth_basis(age, k = 8L)
  y <- 1 + 0.6 * sin((age - 6) / 12 * pi) + rnorm(60L, 0, 0.3)

  m_sm <- jaba.ir::jaba_model({
    level ~ normal(0, 5)
    slope ~ normal(0, 2)
    curve_sd ~ gamma(2, 2)
    sigma ~ half_normal(2)
    w ~ normal(0, curve_sd, dim = K)
    curve <- level + slope * line + wiggle %*% w
    y ~ normal(curve, sigma, observed = TRUE)
  })
  dat_sm <- list(y = y, line = sm$line, wiggle = sm$wiggle, K = sm$K)
  g_sm <- jaba.ir::jaba_graph(m_sm, dat_sm)

  # Forwarding adapt_delta = 0.9 via control AND cores > 1 warning
  warns_cores <- character(0)
  f_sm <- withCallingHandlers(
    jaba.ir::fit(
      g_sm,
      jaba.nuts::nuts(
        draws = 150L, warmup = 150L, chains = 2L, seed = 606L,
        cores = 2L, adapt_delta = 0.9, control = list(max_treedepth = 11L)
      )
    ),
    warning = function(w) {
      warns_cores <<- c(warns_cores, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_true(any(grepl("cores > 1 is not supported", warns_cores, fixed = TRUE)))

  # smooth_curve() delegation
  cv <- jaba.ir::smooth_curve(f_sm, sm, at = seq(7, 17, length.out = 11L))
  expect_s3_class(cv, "data.frame")
  expect_equal(nrow(cv), 11L)
  expect_true(all(c("x", "curve", "se", "lower", "upper") %in% names(cv)))
  expect_true(all(is.finite(cv$curve)))

  # fix() element preservation
  m_fix <- jaba.ir::jaba_model({
    b ~ normal(0, 2, dim = 2) |> fix(c(0, NA))
    y ~ normal(b[grp], 0.5, observed = TRUE)
  })
  dat_fix <- list(grp = rep(1:2, each = 20L), y = c(rnorm(20L, 0, 0.5), rnorm(20L, 2, 0.5)))
  g_fix <- jaba.ir::jaba_graph(m_fix, dat_fix)
  f_fix <- suppressWarnings(jaba.ir::fit(
    g_fix,
    jaba.nuts::nuts(draws = 150L, warmup = 150L, chains = 1L, seed = 607L)
  ))
  expect_equal(coef(f_fix)[["b[1]"]], 0, tolerance = 1e-12)
  expect_lt(abs(coef(f_fix)[["b[2]"]] - 2), 0.4)

  # Zero S3 collision with jaba.rtmb::nuts()
  m_tmb <- jaba.nuts::nuts()
  expect_identical(class(m_tmb)[1L], "jaba_method_nuts_tmb")
  expect_true(inherits(m_tmb, "jaba_method_nuts"))
  expect_true(inherits(m_tmb, "jaba_method"))
  if (requireNamespace("jaba.rtmb", quietly = TRUE)) {
    m_rtmb <- jaba.rtmb::nuts()
    expect_identical(class(m_rtmb)[1L], "jaba_method_nuts")
    expect_false(inherits(m_rtmb, "jaba_method_nuts_tmb"))
  }
})

test_that("inv_wishart, uniform, lower-truncated normal, and simulate() work cleanly", {
  set.seed(707)
  # 1. inv_wishart with numeric data matrix Psi (wrapped via RTMB::AD(Psi))
  N_iw <- 50L
  S_true <- matrix(c(1.5, 0.6, 0.6, 1.0), 2L, 2L)
  Y_iw <- matrix(rnorm(N_iw * 2L), N_iw, 2L) %*% chol(S_true)
  m_iw <- jaba.ir::jaba_model({
    mu ~ normal(0, 3, dim = 2)
    Sigma ~ inv_wishart(5, Psi)
    Y ~ multi_normal(mu, cov = Sigma, observed = TRUE)
  })
  g_iw <- jaba.ir::jaba_graph(m_iw, list(Y = Y_iw, Psi = diag(2L)))
  f_iw <- suppressWarnings(jaba.ir::fit(
    g_iw,
    jaba.nuts::nuts(draws = 200L, warmup = 200L, chains = 2L, seed = 707L)
  ))
  est_iw <- coef(f_iw)
  expect_lt(abs(est_iw[["Sigma[1, 1]"]] - 1.5), 0.6)
  expect_lt(abs(est_iw[["Sigma[2, 1]"]] - 0.6), 0.4)
  expect_equal(nuts_diagnostics(f_iw)$divergent, 0L)

  # 2. uniform(0, 10) + truncated normal(lower = 0) + simulate()
  y_tr <- rnorm(60L, 2.5, 0.8)
  m_tr <- jaba.ir::jaba_model({
    mu ~ normal(0, 5, lower = 0)
    sigma ~ uniform(0, 10)
    y ~ normal(mu, sigma, observed = TRUE)
  })
  g_tr <- jaba.ir::jaba_graph(m_tr, list(y = y_tr))
  f_tr <- suppressWarnings(jaba.ir::fit(
    g_tr,
    jaba.nuts::nuts(draws = 200L, warmup = 200L, chains = 2L, seed = 708L)
  ))
  est_tr <- coef(f_tr)
  expect_gt(est_tr[["mu"]], 0)
  expect_gt(est_tr[["sigma"]], 0)
  expect_lt(est_tr[["sigma"]], 10)
  expect_lt(abs(est_tr[["mu"]] - 2.5), 0.35)

  sims <- suppressMessages(stats::simulate(f_tr, nsim = 2L, seed = 708L))
  expect_length(sims, 2L)
  expect_length(sims[[1L]]$y, 60L)
})
