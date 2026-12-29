# Comprehensive test suite for jaba.nuts (RTMB -> tmbstan HMC/NUTS)

test_that("normal linear regression recovers parameters and reports Stan diagnostics", {
  set.seed(101)
  n <- 120L
  x <- rnorm(n)
  beta0_true <- 1.5
  beta1_true <- -0.8
  sigma_true <- 0.6
  y <- rnorm(n, beta0_true + beta1_true * x, sigma_true)

  m <- jaba.graph::jaba_model({
    beta0 ~ normal(0, 5)
    beta1 ~ normal(0, 5)
    sigma ~ half_normal(2)
    mu <- beta0 + beta1 * x
    y ~ normal(mu, sigma, observed = TRUE)
  })
  g <- jaba.graph::jaba_graph(m, list(x = x, y = y))

  f <- jaba.graph::fit(g, jaba.nuts::nuts(draws = 300L, warmup = 300L, chains = 2L, seed = 101L))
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

  m <- jaba.graph::jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N)
    eta <- a[item] * (theta[person] - b[item])
    y ~ bernoulli(logit = eta, observed = TRUE)
  })
  dat <- list(y = y, person = person, item = item, N = N, J = J)
  g <- jaba.graph::jaba_graph(m, dat)
  g_int <- g |> jaba.graph::integrate_out(theta)

  # laplace = FALSE rejects continuous integrate_out(theta)
  expect_error(
    jaba.graph::fit(g_int, jaba.nuts::nuts(draws = 50L, warmup = 50L, chains = 1L, laplace = FALSE)),
    "integrated out"
  )

  # laplace = TRUE without random or integrate_out rejects cleanly
  expect_error(
    jaba.graph::fit(g, jaba.nuts::nuts(draws = 50L, warmup = 50L, chains = 1L, laplace = TRUE)),
    "requires at least one continuous random effect"
  )

  # 1. Joint HMC/NUTS (laplace = FALSE)
  f_joint <- suppressWarnings(jaba.graph::fit(
    g,
    jaba.nuts::nuts(draws = 250L, warmup = 250L, chains = 2L, seed = 202L, laplace = FALSE)
  ))

  # 2. Laplace via integrate_out(theta)
  f_lap_int <- suppressWarnings(jaba.graph::fit(
    g_int,
    jaba.nuts::nuts(draws = 250L, warmup = 250L, chains = 2L, seed = 202L, laplace = TRUE)
  ))

  # 3. Laplace via explicit random = "theta"
  f_lap_rnd <- suppressWarnings(jaba.graph::fit(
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

  w <- jaba.graph::fit_worlds(f_lap_int)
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

  m_w <- jaba.graph::jaba_model({
    k ~ lognormal(0, 1)
    lam ~ lognormal(0, 1)
    y ~ weibull(k, lam, observed = TRUE)
  })
  g_w <- jaba.graph::jaba_graph(m_w, list(y = y_w))
  f_w <- jaba.graph::fit(g_w, jaba.nuts::nuts(draws = 250L, warmup = 250L, chains = 2L, seed = 303L))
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

  m_b <- jaba.graph::jaba_model({
    b0 ~ normal(0, 3)
    b1 ~ normal(0, 3)
    phi ~ gamma(2, 0.1)
    mu <- plogis(b0 + b1 * x)
    y ~ beta_proportion(mu, phi, observed = TRUE)
  })
  g_b <- jaba.graph::jaba_graph(m_b, list(x = x_b, y = y_b))
  f_b <- jaba.graph::fit(g_b, jaba.nuts::nuts(draws = 250L, warmup = 250L, chains = 2L, seed = 304L))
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
  m_lca <- jaba.graph::jaba_model({
    pi ~ dirichlet(alpha)
    c ~ categorical(p = pi, dim = N)
    p ~ beta(2, 2, dim = c(C, J))
    y ~ bernoulli(p = p[c[person], item], observed = TRUE)
  })
  dat_lca <- list(y = y, person = person, item = item, N = N, J = J, C = C, alpha = c(2, 2))
  g_lca <- jaba.graph::jaba_graph(m_lca, dat_lca) |> jaba.graph::integrate_out(c)

  # Use 1 chain to avoid inter-chain label switching in symmetric LCA
  f_lca <- suppressWarnings(jaba.graph::fit(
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

  m_grm <- jaba.graph::jaba_model({
    k ~ normal(0, 3, dim = c(J, 2)) |> ordered()
    theta ~ normal(0, 1, dim = N)
    y ~ ordered_logistic(theta[person], k[item, ], observed = TRUE)
  })
  dat_grm <- list(y = y_ord, person = person, item = item, N = N, J = J)
  g_grm <- jaba.graph::jaba_graph(m_grm, dat_grm)
  f_grm <- suppressWarnings(jaba.graph::fit(
    g_grm |> jaba.graph::integrate_out(theta),
    jaba.nuts::nuts(draws = 200L, warmup = 200L, chains = 2L, seed = 505L, laplace = TRUE)
  ))
  est_k <- coef(f_grm)
  # Strictly ascending cutpoints along axis 2 for every item
  for (j in seq_len(J)) {
    expect_lt(est_k[[sprintf("k[%d, 1]", j)]], est_k[[sprintf("k[%d, 2]", j)]])
  }

  # Also test ordered_probit (including large positive cutpoints via left-tail sign flip)
  m_op <- jaba.graph::jaba_model({
    k ~ normal(0, 3, dim = c(J, 2)) |> ordered()
    theta ~ normal(0, 1, dim = N)
    y ~ ordered_probit(theta[person], k[item, ], observed = TRUE)
  })
  g_op <- jaba.graph::jaba_graph(m_op, dat_grm) |> jaba.graph::integrate_out(theta)
  f_op <- suppressWarnings(jaba.graph::fit(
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

  m_mv <- jaba.graph::jaba_model({
    mu ~ normal(0, 3, dim = 2)
    sd_v ~ half_normal(2, dim = 2)
    R ~ lkj_corr(2, dim = 2)
    Y ~ multi_normal(mu, sd = sd_v, corr = R, observed = TRUE)
  })
  g_mv <- jaba.graph::jaba_graph(m_mv, list(Y = Y_mv))
  f_mv <- jaba.graph::fit(g_mv, jaba.nuts::nuts(draws = 250L, warmup = 250L, chains = 2L, seed = 507L))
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
  sm <- jaba.graph::smooth_basis(age, k = 8L)
  y <- 1 + 0.6 * sin((age - 6) / 12 * pi) + rnorm(60L, 0, 0.3)

  m_sm <- jaba.graph::jaba_model({
    level ~ normal(0, 5)
    slope ~ normal(0, 2)
    curve_sd ~ gamma(2, 2)
    sigma ~ half_normal(2)
    w ~ normal(0, curve_sd, dim = K)
    curve <- level + slope * line + wiggle %*% w
    y ~ normal(curve, sigma, observed = TRUE)
  })
  dat_sm <- list(y = y, line = sm$line, wiggle = sm$wiggle, K = sm$K)
  g_sm <- jaba.graph::jaba_graph(m_sm, dat_sm)

  # Forwarding adapt_delta = 0.9 via control AND cores > 1 warning
  warns_cores <- character(0)
  f_sm <- withCallingHandlers(
    jaba.graph::fit(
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
  cv <- jaba.graph::smooth_curve(f_sm, sm, at = seq(7, 17, length.out = 11L))
  expect_s3_class(cv, "data.frame")
  expect_equal(nrow(cv), 11L)
  expect_true(all(c("x", "curve", "se", "lower", "upper") %in% names(cv)))
  expect_true(all(is.finite(cv$curve)))

  # fix() element preservation
  m_fix <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = 2) |> fix(c(0, NA))
    y ~ normal(b[grp], 0.5, observed = TRUE)
  })
  dat_fix <- list(grp = rep(1:2, each = 20L), y = c(rnorm(20L, 0, 0.5), rnorm(20L, 2, 0.5)))
  g_fix <- jaba.graph::jaba_graph(m_fix, dat_fix)
  f_fix <- suppressWarnings(jaba.graph::fit(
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
  m_iw <- jaba.graph::jaba_model({
    mu ~ normal(0, 3, dim = 2)
    Sigma ~ inv_wishart(5, Psi)
    Y ~ multi_normal(mu, cov = Sigma, observed = TRUE)
  })
  g_iw <- jaba.graph::jaba_graph(m_iw, list(Y = Y_iw, Psi = diag(2L)))
  f_iw <- suppressWarnings(jaba.graph::fit(
    g_iw,
    jaba.nuts::nuts(draws = 200L, warmup = 200L, chains = 2L, seed = 707L)
  ))
  est_iw <- coef(f_iw)
  expect_lt(abs(est_iw[["Sigma[1, 1]"]] - 1.5), 0.6)
  expect_lt(abs(est_iw[["Sigma[2, 1]"]] - 0.6), 0.4)
  expect_equal(nuts_diagnostics(f_iw)$divergent, 0L)

  # 2. uniform(0, 10) + truncated normal(lower = 0) + simulate()
  y_tr <- rnorm(60L, 2.5, 0.8)
  m_tr <- jaba.graph::jaba_model({
    mu ~ normal(0, 5, lower = 0)
    sigma ~ uniform(0, 10)
    y ~ normal(mu, sigma, observed = TRUE)
  })
  g_tr <- jaba.graph::jaba_graph(m_tr, list(y = y_tr))
  f_tr <- suppressWarnings(jaba.graph::fit(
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

test_that("weibull density and censor() match exact stats::dweibull / pweibull and recover parameters", {
  set.seed(801)
  # Exact density, lcdf, and lccdf verification against stats::dweibull / pweibull
  x_chk <- c(0.4, 1.1, 2.3, 3.7)
  k_chk <- 1.8
  sc_chk <- c(1.2, 1.5, 2.0, 2.5)
  expect_equal(
    jaba.nuts:::nuts_eval_lpdf("weibull", x_chk, list(shape = k_chk, scale = sc_chk)),
    stats::dweibull(x_chk, shape = k_chk, scale = sc_chk, log = TRUE),
    tolerance = 1e-12
  )
  expect_equal(
    jaba.nuts:::nuts_eval_lcdf("weibull", x_chk, list(shape = k_chk, scale = sc_chk)),
    stats::pweibull(x_chk, shape = k_chk, scale = sc_chk, lower.tail = TRUE, log.p = TRUE),
    tolerance = 1e-12
  )
  expect_equal(
    jaba.nuts:::nuts_eval_lccdf("weibull", x_chk, list(shape = k_chk, scale = sc_chk)),
    stats::pweibull(x_chk, shape = k_chk, scale = sc_chk, lower.tail = FALSE, log.p = TRUE),
    tolerance = 1e-12
  )

  # Right-censored Weibull model: exact compiled NLL match + NUTS parameter recovery
  N_w <- 180L
  k_true <- 1.6
  b0_true <- 0.4
  cn <- 2.0
  t_raw <- stats::rweibull(N_w, shape = k_true, scale = exp(b0_true))
  y_c <- pmin(t_raw, cn)

  m_cw <- jaba.graph::jaba_model({
    k ~ gamma(3, 2)
    b0 ~ normal(0, 2)
    y ~ weibull(k, exp(b0), observed = TRUE) |> censor(upper = cn)
  })
  g_cw <- jaba.graph::jaba_graph(m_cw, list(y = y_c, cn = cn))
  comp_cw <- jaba.nuts:::nuts_compile_graph(g_cw, laplace = FALSE)

  # Verify exact compiled NLL at a test point
  k_t <- 1.5
  b0_t <- 0.3
  u_t <- c(comp_cw$transforms$k$forward(k_t), comp_cw$transforms$b0$forward(b0_t))
  lj_t <- as.numeric(comp_cw$transforms$k$backward(comp_cw$transforms$k$forward(k_t))$log_jac)
  ev <- y_c < cn
  ll_exact <- sum(stats::dweibull(y_c[ev], k_t, exp(b0_t), log = TRUE)) +
    sum(stats::pweibull(rep(cn, sum(!ev)), k_t, exp(b0_t), lower.tail = FALSE, log.p = TRUE))
  lp_exact <- stats::dgamma(k_t, 3, 2, log = TRUE) + stats::dnorm(b0_t, 0, 2, log = TRUE)
  expect_equal(as.numeric(comp_cw$obj$fn(u_t)), -(ll_exact + lp_exact + lj_t), tolerance = 1e-11)

  f_cw <- jaba.graph::fit(g_cw, jaba.nuts::nuts(draws = 250L, warmup = 250L, chains = 2L, seed = 801L))
  est_cw <- coef(f_cw)
  expect_equal(nuts_diagnostics(f_cw)$divergent, 0L)
  expect_lt(abs(est_cw[["k"]] - k_true), 0.35)
  expect_lt(abs(est_cw[["b0"]] - b0_true), 0.25)
})

test_that("wishart and multi_normal(prec = ...) match exact density and sample cleanly with 0 divergences", {
  set.seed(802)
  N_g <- 120L
  P <- 3L
  Pr_true <- matrix(c(1.6, -0.4, 0.2,
                      -0.4, 1.4, -0.3,
                      0.2, -0.3, 1.5), P, P)
  mu_true <- c(0.2, -0.3, 0.4)
  Y_g <- matrix(stats::rnorm(N_g * P), N_g, P) %*% chol(solve(Pr_true)) + rep(mu_true, each = N_g)
  I3 <- diag(P)

  m_ggm <- jaba.graph::jaba_model({
    mu ~ normal(0, 1, dim = 3)
    Pr ~ wishart(5, I3)
    y ~ multi_normal(mu, prec = Pr, observed = TRUE)
  })
  g_ggm <- jaba.graph::jaba_graph(m_ggm, list(y = Y_g, I3 = I3))
  comp_ggm <- jaba.nuts:::nuts_compile_graph(g_ggm, laplace = FALSE)

  # Exact log-posterior + log-Jacobian match against analytical formula
  u_mu <- comp_ggm$transforms$mu$forward(mu_true)
  u_Pr <- comp_ggm$transforms$Pr$forward(Pr_true)
  lj_Pr <- as.numeric(comp_ggm$transforms$Pr$backward(u_Pr)$log_jac)
  e_mat <- sweep(Y_g, 2L, mu_true)
  ld_Pr <- as.numeric(determinant(Pr_true, logarithm = TRUE)$modulus)
  ll_exact <- -N_g * P / 2 * log(2 * pi) + N_g / 2 * ld_Pr - 0.5 * sum((e_mat %*% Pr_true) * e_mat)
  lp_exact <- sum(stats::dnorm(mu_true, 0, 1, log = TRUE)) +
    (5 - P - 1) / 2 * ld_Pr - 0.5 * sum(diag(Pr_true)) -
    (5 * P / 2 * log(2) + P * (P - 1) / 4 * log(pi) + sum(lgamma((5 + 1 - seq_len(P)) / 2)))
  expect_equal(as.numeric(comp_ggm$obj$fn(c(u_mu, u_Pr))), -(ll_exact + lp_exact + lj_Pr), tolerance = 1e-10)

  # Extreme Cholesky diagonal still yields finite objective and finite gradient (no solve(Pr) singularity)
  u_ext <- rep(0, length(comp_ggm$obj$par))
  u_ext[4L] <- 8.0
  expect_true(is.finite(as.numeric(comp_ggm$obj$fn(u_ext))))
  expect_true(all(is.finite(as.numeric(comp_ggm$obj$gr(u_ext)))))

  # End-to-end NUTS recovery with 0 divergences
  f_ggm <- jaba.graph::fit(g_ggm, jaba.nuts::nuts(draws = 250L, warmup = 250L, chains = 2L, seed = 802L))
  dg_ggm <- nuts_diagnostics(f_ggm)
  expect_equal(dg_ggm$divergent, 0L)
  expect_lt(dg_ggm$max_rhat, 1.05)
  est_g <- coef(f_ggm)
  expect_lt(abs(est_g[["Pr[1, 1]"]] - Pr_true[1L, 1L]), 0.5)
  expect_lt(abs(est_g[["Pr[2, 1]"]] - Pr_true[2L, 1L]), 0.4)
})

test_that("2D binary discrete enumeration (DINA and higher-order DINA) matches exact 2^K marginalization", {
  set.seed(803)
  N <- 100L
  K <- 2L
  Q <- rbind(c(1, 0), c(0, 1), c(1, 1), c(1, 0), c(0, 1), c(1, 1))
  J <- nrow(Q)
  pk_true <- c(0.6, 0.45)
  g_true <- rep(0.15, J)
  s_true <- rep(0.15, J)
  A_true <- cbind(stats::rbinom(N, 1L, pk_true[1L]), stats::rbinom(N, 1L, pk_true[2L]))
  grid_pi <- expand.grid(person = seq_len(N), item = seq_len(J))
  m_true <- as.integer((A_true %*% t(Q) == rep(rowSums(Q), each = N))[cbind(grid_pi$person, grid_pi$item)])
  y_dina <- stats::rbinom(nrow(grid_pi), 1L, ifelse(m_true == 1L, 1 - s_true[grid_pi$item], g_true[grid_pi$item]))

  m_dina <- jaba.graph::jaba_model({
    pk ~ beta(1, 1, dim = K)
    alpha ~ bernoulli(pk, dim = c(N, K)) |> enumerate()
    g ~ beta(2, 8, dim = J)
    s ~ beta(2, 8, dim = J)
    m <- prod(alpha[person, ]^Q[item, ])
    y ~ bernoulli(p = m * (1 - s[item]) + (1 - m) * g[item], observed = TRUE)
  })
  dat_dina <- list(y = y_dina, person = grid_pi$person, item = grid_pi$item, N = N, J = J, K = K, Q = Q)
  g_dina <- jaba.graph::jaba_graph(m_dina, dat_dina)
  comp_dina <- jaba.nuts:::nuts_compile_graph(g_dina, laplace = FALSE)

  # Exact brute-force 2^K marginal log-likelihood verification
  A_grid <- as.matrix(expand.grid(0:1, 0:1))
  Y_mat <- matrix(y_dina, N, J)
  m_mat <- (A_grid %*% t(Q)) == rep(rowSums(Q), each = nrow(A_grid))
  P_mat <- t(ifelse(m_mat, rep(1 - s_true, each = nrow(A_grid)), rep(g_true, each = nrow(A_grid))))
  lw <- as.vector(A_grid %*% log(pk_true) + (1 - A_grid) %*% log1p(-pk_true))
  L_mat <- sweep(Y_mat %*% log(P_mat) + (1 - Y_mat) %*% log1p(-P_mat), 2L, lw, "+")
  ll_exact <- sum(apply(L_mat, 1L, function(r) { mx <- max(r); mx + log(sum(exp(r - mx))) }))
  lp_exact <- sum(stats::dbeta(pk_true, 1, 1, log = TRUE)) +
    sum(stats::dbeta(g_true, 2, 8, log = TRUE)) + sum(stats::dbeta(s_true, 2, 8, log = TRUE))
  u_vec <- c(comp_dina$transforms$pk$forward(pk_true),
             comp_dina$transforms$g$forward(g_true),
             comp_dina$transforms$s$forward(s_true))
  lj_tot <- sum(vapply(c("pk", "g", "s"), function(nm) {
    tr <- comp_dina$transforms[[nm]]
    val <- list(pk = pk_true, g = g_true, s = s_true)[[nm]]
    as.numeric(tr$backward(tr$forward(val))$log_jac)
  }, numeric(1)))
  expect_equal(as.numeric(comp_dina$obj$fn(u_vec)), -(ll_exact + lp_exact + lj_tot), tolerance = 1e-10)

  # Higher-order DINA 2D column-broadcast (la * theta - d) compiles with exact finite gradient
  m_ho <- jaba.graph::jaba_model({
    d ~ normal(0, 1, dim = K)
    la ~ half_normal(1)
    theta ~ normal(0, 1, dim = N)
    alpha ~ bernoulli(logit = la * theta - d, dim = c(N, K)) |> enumerate()
    g ~ beta(2, 8, dim = J)
    s ~ beta(2, 8, dim = J)
    m <- prod(alpha[person, ]^Q[item, ])
    y ~ bernoulli(p = m * (1 - s[item]) + (1 - m) * g[item], observed = TRUE)
  })
  g_ho <- jaba.graph::jaba_graph(m_ho, dat_dina)
  comp_ho <- jaba.nuts:::nuts_compile_graph(g_ho, laplace = FALSE)
  expect_true(is.finite(as.numeric(comp_ho$obj$fn(comp_ho$obj$par))))
  expect_true(all(is.finite(as.numeric(comp_ho$obj$gr(comp_ho$obj$par)))))

  # End-to-end NUTS fit on DINA
  f_dina <- suppressWarnings(jaba.graph::fit(
    g_dina,
    jaba.nuts::nuts(draws = 250L, warmup = 250L, chains = 2L, seed = 803L)
  ))
  expect_equal(nuts_diagnostics(f_dina)$divergent, 0L)
  expect_lt(nuts_diagnostics(f_dina)$max_rhat, 1.05)
  est_dina <- coef(f_dina)
  expect_lt(abs(est_dina[["pk[1]"]] - pk_true[1L]), 0.2)
  expect_lt(abs(est_dina[["pk[2]"]] - pk_true[2L]), 0.2)
})

test_that("covariate categorical(logit = ...), nested 2-level discrete MLCA, and indirect discrete z -> theta -> y work", {
  set.seed(804)
  # 1. Covariate LCA: z ~ categorical(logit = k01 * (g0 + g1 * x), dim = N)
  N <- 120L
  J <- 6L
  x <- stats::rnorm(N)
  g0_true <- -0.3
  g1_true <- 1.0
  z_true <- 1L + stats::rbinom(N, 1L, stats::plogis(g0_true + g1_true * x))
  e_true <- cbind(rep(-1.2, J), rep(1.2, J))
  grid_lc <- expand.grid(person = seq_len(N), item = seq_len(J))
  y_lc <- stats::rbinom(nrow(grid_lc), 1L, stats::plogis(e_true[cbind(grid_lc$item, z_true[grid_lc$person])]))

  m_lc <- jaba.graph::jaba_model({
    g0 ~ normal(0, 1)
    g1 ~ normal(0, 1)
    e ~ normal(0, 2, dim = c(J, 2))
    z ~ categorical(logit = k01 * (g0 + g1 * x), dim = N) |> enumerate()
    y ~ bernoulli(logit = e[item, z[person]], observed = TRUE)
  })
  dat_lc <- list(y = y_lc, person = grid_lc$person, item = grid_lc$item, N = N, J = J, x = x, k01 = c(0, 1))
  g_lc <- jaba.graph::jaba_graph(m_lc, dat_lc)
  comp_lc <- jaba.nuts:::nuts_compile_graph(g_lc, laplace = FALSE)

  Y_lc <- matrix(y_lc, N, J)
  eta_x <- g0_true + g1_true * x
  lw_lc <- cbind(stats::plogis(-eta_x, log.p = TRUE), stats::plogis(eta_x, log.p = TRUE))
  L_lc <- lw_lc + Y_lc %*% stats::plogis(e_true, log.p = TRUE) + (1 - Y_lc) %*% stats::plogis(-e_true, log.p = TRUE)
  ll_lc <- sum(apply(L_lc, 1L, function(r) { mx <- max(r); mx + log(sum(exp(r - mx))) }))
  lp_lc <- stats::dnorm(g0_true, 0, 1, log = TRUE) + stats::dnorm(g1_true, 0, 1, log = TRUE) +
    sum(stats::dnorm(e_true, 0, 2, log = TRUE))
  u_lc <- c(g0_true, g1_true, as.numeric(e_true))
  expect_equal(as.numeric(comp_lc$obj$fn(u_lc)), -(ll_lc + lp_lc), tolerance = 1e-10)

  # Single chain avoids inter-chain label switching and recovers |g1|
  f_lc <- suppressWarnings(jaba.graph::fit(
    g_lc,
    jaba.nuts::nuts(draws = 200L, warmup = 200L, chains = 1L, seed = 804L)
  ))
  expect_equal(nuts_diagnostics(f_lc)$divergent, 0L)
  expect_lt(abs(abs(coef(f_lc)[["g1"]]) - abs(g1_true)), 0.45)

  # 2. Two-level nested discrete MLCA (school h -> student z -> y) exact log-likelihood check
  S_n <- 10L
  n_per <- 4L
  N_m <- S_n * n_per
  J_m <- 4L
  school <- rep(seq_len(S_n), each = n_per)
  wh_t <- c(0.4, 0.6)
  wl_t <- rbind(c(0.25, 0.75), c(0.8, 0.2))
  e_m <- cbind(rep(-1.0, J_m), rep(1.2, J_m))
  h_sim <- stats::rbinom(S_n, 1L, wh_t[2L]) + 1L
  z_sim <- stats::rbinom(N_m, 1L, wl_t[h_sim[school], 2L]) + 1L
  grid_m <- expand.grid(person = seq_len(N_m), item = seq_len(J_m))
  y_m <- stats::rbinom(nrow(grid_m), 1L, stats::plogis(e_m[cbind(grid_m$item, z_sim[grid_m$person])]))

  m_mlca <- jaba.graph::jaba_model({
    wh ~ dirichlet(al)
    wl ~ dirichlet(al, dim = 2)
    e ~ normal(0, 2, dim = c(J, 2))
    h ~ categorical(wh, dim = S) |> enumerate()
    z ~ categorical(wl[h[school], ], dim = N) |> enumerate()
    y ~ bernoulli(logit = e[item, z[person]], observed = TRUE)
  })
  dat_m <- list(y = y_m, person = grid_m$person, item = grid_m$item, school = school,
                N = N_m, J = J_m, S = S_n, al = c(1, 1))
  g_m <- jaba.graph::jaba_graph(m_mlca, dat_m)
  comp_m <- jaba.nuts:::nuts_compile_graph(g_m, laplace = FALSE)

  Y_m <- matrix(y_m, N_m, J_m)
  ly_m <- Y_m %*% stats::plogis(e_m, log.p = TRUE) + (1 - Y_m) %*% stats::plogis(-e_m, log.p = TRUE)
  row_lse <- function(M) { mx <- apply(M, 1L, max); mx + log(rowSums(exp(M - mx))) }
  ll_mlca <- sum(row_lse(sapply(1:2, function(k) {
    log(wh_t[k]) + rowsum(row_lse(sweep(ly_m, 2L, log(wl_t[k, ]), "+")), school)
  })))
  lp_mlca <- sum(stats::dnorm(e_m, 0, 2, log = TRUE))
  u_m <- c(comp_m$transforms$wh$forward(wh_t),
           comp_m$transforms$wl$forward(wl_t),
           comp_m$transforms$e$forward(e_m))
  lj_m <- as.numeric(comp_m$transforms$wh$backward(comp_m$transforms$wh$forward(wh_t))$log_jac) +
    as.numeric(comp_m$transforms$wl$backward(comp_m$transforms$wl$forward(wl_t))$log_jac)
  expect_equal(as.numeric(comp_m$obj$fn(u_m)), -(ll_mlca + lp_mlca + lj_m), tolerance = 1e-10)

  # 3. Indirect discrete latent z -> theta -> y (mixture prior on continuous latent)
  N_sk <- 40L
  J_sk <- 5L
  w_sk <- c(0.4, 0.6)
  mu_sk <- c(-1.0, 1.5)
  s_sk <- 0.5
  b_sk <- seq(-0.8, 0.8, length.out = J_sk)
  z_sk <- sample.int(2L, N_sk, replace = TRUE, prob = w_sk)
  th_sk <- stats::rnorm(N_sk, mu_sk[z_sk], s_sk)
  grid_sk <- expand.grid(person = seq_len(N_sk), item = seq_len(J_sk))
  y_sk <- stats::rbinom(nrow(grid_sk), 1L, stats::plogis(th_sk[grid_sk$person] - b_sk[grid_sk$item]))

  m_sk <- jaba.graph::jaba_model({
    b ~ normal(0, 2, dim = J)
    w ~ dirichlet(al)
    mu ~ normal(0, 1, dim = 2) |> ordered()
    s ~ half_normal(1)
    z ~ categorical(w, dim = N) |> enumerate()
    theta ~ normal(mu[z], s, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  dat_sk <- list(y = y_sk, person = grid_sk$person, item = grid_sk$item, N = N_sk, J = J_sk, al = c(2, 2))
  g_sk <- jaba.graph::jaba_graph(m_sk, dat_sk)
  comp_sk <- jaba.nuts:::nuts_compile_graph(g_sk, laplace = FALSE)

  # Verify exact marginalized mixture prior on theta + y likelihood
  u_sk <- c(
    comp_sk$transforms$b$forward(b_sk),
    comp_sk$transforms$w$forward(w_sk),
    comp_sk$transforms$mu$forward(mu_sk),
    comp_sk$transforms$s$forward(s_sk),
    comp_sk$transforms$theta$forward(th_sk)
  )
  lj_sk <- sum(vapply(c("b", "w", "mu", "s", "theta"), function(nm) {
    tr <- comp_sk$transforms[[nm]]
    val <- list(b = b_sk, w = w_sk, mu = mu_sk, s = s_sk, theta = th_sk)[[nm]]
    as.numeric(tr$backward(tr$forward(val))$log_jac)
  }, numeric(1)))
  ll_y_sk <- sum(stats::dbinom(y_sk, 1L, stats::plogis(th_sk[grid_sk$person] - b_sk[grid_sk$item]), log = TRUE))
  lp_mix_th <- sum(log(w_sk[1L] * stats::dnorm(th_sk, mu_sk[1L], s_sk) +
                       w_sk[2L] * stats::dnorm(th_sk, mu_sk[2L], s_sk)))
  lp_hyp_sk <- sum(stats::dnorm(b_sk, 0, 2, log = TRUE)) +
    (lgamma(4) - 2 * lgamma(2) + sum(log(w_sk))) +
    sum(stats::dnorm(mu_sk, 0, 1, log = TRUE)) +
    (stats::dnorm(s_sk, 0, 1, log = TRUE) + log(2))
  expect_equal(as.numeric(comp_sk$obj$fn(u_sk)), -(ll_y_sk + lp_mix_th + lp_hyp_sk + lj_sk), tolerance = 1e-10)

  f_sk <- suppressWarnings(jaba.graph::fit(
    g_sk,
    jaba.nuts::nuts(draws = 150L, warmup = 150L, chains = 2L, seed = 805L)
  ))
  expect_equal(nuts_diagnostics(f_sk)$divergent, 0L)
  expect_lt(coef(f_sk)[["mu[1]"]], coef(f_sk)[["mu[2]"]])
})

test_that("nuts() automatically aligns symmetric multi-chain LCA label switching", {
  set.seed(909)
  N <- 160L
  J <- 6L
  K <- 2L
  p_true <- cbind(rep(0.2, J), rep(0.8, J))
  cls <- sample.int(K, N, replace = TRUE, prob = c(0.45, 0.55))
  grid_df <- expand.grid(person = seq_len(N), item = seq_len(J))
  y <- stats::rbinom(nrow(grid_df), 1L, p_true[cbind(grid_df$item, cls[grid_df$person])])

  m <- jaba.graph::jaba_model({
    w ~ dirichlet(al)
    p ~ beta(2, 2, dim = c(J, K))
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ bernoulli(p = p[item, z[person]], observed = TRUE)
  })
  dat <- list(y = y, person = grid_df$person, item = grid_df$item, N = N, J = J, K = K, al = c(2, 2))
  g <- jaba.graph::jaba_graph(m, dat)

  # Force opposite-label chain starts to guarantee label switching across chains
  comp <- jaba.nuts:::nuts_compile_graph(g, laplace = FALSE)
  u1 <- c(comp$transforms$w$forward(c(0.45, 0.55)),
          comp$transforms$p$forward(matrix(rep(c(0.2, 0.8), each = J), J, K)))
  u2 <- c(comp$transforms$w$forward(c(0.55, 0.45)),
          comp$transforms$p$forward(matrix(rep(c(0.8, 0.2), each = J), J, K)))

  f_raw <- suppressWarnings(jaba.graph::fit(
    g,
    jaba.nuts::nuts(draws = 150L, warmup = 150L, chains = 2L, seed = 910L,
                    init = list(u1, u2), align = FALSE)
  ))
  f_aln <- suppressWarnings(jaba.graph::fit(
    g,
    jaba.nuts::nuts(draws = 150L, warmup = 150L, chains = 2L, seed = 910L,
                    init = list(u1, u2), align = TRUE)
  ))

  expect_gt(nuts_diagnostics(f_raw)$max_rhat, 1.5)
  expect_lt(nuts_diagnostics(f_aln)$max_rhat, 1.08)
  expect_gt(nuts_diagnostics(f_aln)$min_ess_bulk, 100)
  expect_true(!is.null(f_aln$alignment) && f_aln$alignment$n_swapped_draws > 0L)
})
