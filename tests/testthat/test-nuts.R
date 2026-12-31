# Sampling: the results of fit(g, nuts()) and the methods that read them

skip_on_cran()
skip_if(is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE)), "CmdStan is not installed")

quiet <- function(x) suppressMessages(suppressWarnings(x))

test_that("a regression gives named results on the natural scale, and every method reads them", {
  set.seed(101)
  n <- 120L
  x <- rnorm(n)
  d <- list(x = x, y = rnorm(n, 1.5 - 0.8 * x, 0.6))
  m <- jaba_model({
    beta0 ~ normal(0, 5)
    beta1 ~ normal(0, 5)
    sigma ~ half_normal(2)
    mu <- beta0 + beta1 * x
    y ~ normal(mu, sigma, observed = TRUE)
  })
  g <- jaba_graph(m, d)
  f <- quiet(fit(g, nuts(draws = 300, warmup = 300, chains = 2, seed = 101)))
  expect_s3_class(f, c("jaba_graph_fit", "jaba_nuts_fit"), exact = TRUE)
  expect_named(coef(f), c("beta0", "beta1", "sigma"))
  expect_equal(unname(coef(f)), c(1.5, -0.8, 0.6), tolerance = 0.2)
  expect_equal(dim(vcov(f)), c(3L, 3L))
  expect_equal(sqrt(diag(vcov(f))), f$sd)
  ci <- confint(f)
  expect_true(all(ci[, 1L] < c(1.5, -0.8, 0.6) & ci[, 2L] > c(1.5, -0.8, 0.6)))
  expect_equal(dim(draws(f)), c(600L, 3L))
  expect_equal(dim(f$draws_array), c(300L, 2L, 3L))
  # chain after chain
  expect_equal(f$draws_array[, 2L, "sigma"], draws(f)[301:600, "sigma"])
  expect_named(f$summary, c("par", "mean", "sd", "q025", "q500", "q975", "rhat", "ess_bulk", "ess_tail"))
  info <- nuts_diagnostics(f)
  expect_equal(info$divergent, 0L)
  expect_lt(info$max_rhat, 1.05)
  expect_gt(info$min_ess_bulk, 50)
  expect_output(print(f), "jaba.nuts nuts fit \\(2 chains x 300 draws")
  expect_output(print(summary(f)), "Divergent transitions: 0")
  expect_gt(cor(predict(f), d$y), 0.7)
  expect_length(quiet(simulate(f, nsim = 2, seed = 1))[[1L]]$y, n)
  # the same model with other data uses the compiled program again
  expect_identical(c(stan_code(g)), c(stan_code(jaba_graph(m, lapply(d, head, 20L)))))
  # few draws: a message with the number and a better `draws`
  expect_message(fit(g, nuts(draws = 100, warmup = 300, chains = 2, seed = 1)),
    "effective draws for `.*For 400 use draws = [0-9]+00")
  # starting values: one list for all chains, a part of the parameters, or one for each chain
  expect_s3_class(quiet(fit(g, nuts(draws = 50, chains = 2, init = list(sigma = 1)))), "jaba_nuts_fit")
  expect_s3_class(quiet(fit(g, nuts(draws = 50, chains = 2, init = list(list(sigma = 1), list(beta0 = 0, sigma = 2))))),
    "jaba_nuts_fit")
  expect_error(quiet(fit(g, nuts(init = list(tau = 1)))), "`init` names `tau`")
  # a failure of Stan is an error with its text
  expect_error(quiet(fit(g, nuts(chains = 1, init = list(sigma = -1)))), "the sampler stopped")
  expect_error(quiet(fit(g, nuts(sampler = "cmdstan", chains = 1, init = list(sigma = -1)))), "1 of 1 chains stopped")
})

test_that("arguments that are gone stop and say what to use", {
  expect_error(nuts(laplace = TRUE), "`laplace`")
  expect_error(nuts(random = "theta"), "`random`")
  expect_error(nuts(cores = 2), "use `num_threads`")
  expect_error(nuts(start = list(a = 1)), "`start`")
  expect_error(nuts(control = list(adapt_delta = 0.9)), "`adapt_delta` and `max_treedepth` directly")
  expect_error(nuts(objective = "ml"), "no `objective`")
  expect_error(nuts(thin = 2), "unknown argument `thin`")
  expect_error(nuts(draws = 0), "`draws` must be a positive integer")
  expect_error(nuts(init = "random"), "`init` must be a named list")
  expect_error(nuts(chains = 3, init = list(list(a = 1), list(a = 2))), "2 lists for 3 chains")
})

test_that("a 2PL model: scores, predictions, and a graph with theta integrated out stops", {
  set.seed(202)
  N <- 60L
  J <- 6L
  theta <- rnorm(N)
  a <- c(0.8, 1.1, 1.3, 0.9, 1.2, 1)
  b <- c(-1, -0.4, 0, 0.5, 1, 0.2)
  d <- list(person = rep(1:N, J), item = rep(1:J, each = N), N = N, J = J)
  d$y <- rbinom(N * J, 1, plogis(a[d$item] * (theta[d$person] - b[d$item])))
  m <- jaba_model({
    a ~ lognormal(0, 0.5, dim = J)
    b ~ normal(0, 2, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
  })
  g <- jaba_graph(m, d)
  expect_error(fit(g |> integrate_out(theta), nuts()), "integrated out")
  expect_error(stan_code(g |> integrate_out(theta)), "`theta` is integrated out")
  f <- quiet(fit(g, nuts(seed = 2)))
  expect_named(coef(f), c(paste0("a[", 1:J, "]"), paste0("b[", 1:J, "]"), paste0("theta[", 1:N, "]")))
  expect_lt(f$diagnostics$max_rhat, 1.05)
  expect_gt(cor(coef(f)[7:12], b), 0.8)
  score <- predict(f, type = "theta")
  expect_equal(nrow(score), N)
  expect_gt(cor(score$mean, theta), 0.6)
  expect_true(all(predict(f) > 0 & predict(f) < 1))
  w <- fit_worlds(f)
  expect_lte(w$n, 400L)
  expect_named(w$values(1L), c("a", "b", "theta"))
})

test_that("chains of a latent class model get the same order of the classes", {
  set.seed(909)
  N <- 160L
  J <- 6L
  z <- sample(2L, N, TRUE, c(0.45, 0.55))
  d <- list(person = rep(1:N, J), item = rep(1:J, each = N), N = N, J = J, K = 2L, al = c(2, 2))
  d$y <- rbinom(N * J, 1, c(0.2, 0.8)[z[d$person]])
  m <- jaba_model({
    w ~ dirichlet(al)
    p ~ beta(2, 2, dim = c(J, K))
    z ~ categorical(w, dim = N) |> enumerate()
    y ~ bernoulli(p = p[item, z[person]], observed = TRUE)
  })
  g <- jaba_graph(m, d)
  # chains that start on opposite sides
  init <- list(list(w = c(0.45, 0.55), p = matrix(rep(c(0.2, 0.8), each = J), J)),
    list(w = c(0.55, 0.45), p = matrix(rep(c(0.8, 0.2), each = J), J)))
  raw <- quiet(fit(g, nuts(draws = 200, warmup = 200, chains = 2, init = init, align = FALSE)))
  f <- quiet(fit(g, nuts(draws = 200, warmup = 200, chains = 2, init = init)))
  expect_gt(raw$diagnostics$max_rhat, 1.5)
  expect_lt(f$diagnostics$max_rhat, 1.08)
  expect_gt(f$alignment$n_swapped_draws, 0L)
  expect_equal(f$disc_latents, "z")
  expect_equal(sort(unname(coef(f)[c("w[1]", "w[2]")])), c(0.45, 0.55), tolerance = 0.25)
  expect_equal(sum(coef(f)[c("w[1]", "w[2]")]), 1, tolerance = 1e-6)
})

test_that("matrices, cutpoints and fixed elements come back with their names and shapes", {
  set.seed(505)
  N <- 80L
  d <- list(N = N, J = 3L, person = rep(1:N, 3), item = rep(1:3, each = N), Psi = diag(2), grp = rep(1:2, N / 2))
  d$Y <- matrix(rnorm(2 * N), N) %*% chol(matrix(c(1, 0.9, 0.9, 2), 2))
  cut <- rbind(c(-1, 1), c(-0.5, 0.8), c(-1.2, 0.5))
  d$k3 <- 1L + rowSums(rlogis(3 * N) + rnorm(N)[d$person] > cut[d$item, ])
  d$t <- rnorm(N, c(0, 2)[d$grp], 0.5)
  m <- jaba_model({
    k ~ normal(0, 3, dim = c(J, 2)) |> ordered()
    theta ~ normal(0, 1, dim = N)
    k3 ~ ordered_logistic(theta[person], k[item, ], observed = TRUE)
    mu ~ normal(0, 3, dim = 2)
    s ~ half_normal(2, dim = 2)
    R ~ lkj_corr(2, dim = 2)
    Y ~ multi_normal(mu, sd = s, corr = R, observed = TRUE)
    b ~ normal(0, 2, dim = 2) |> fix(c(0, NA))
    e ~ uniform(0, 10)
    q ~ normal(0, 1, dim = 3) |> tie(c("a", "a", "b"))
    c0 ~ normal(0, 1, dim = 2) |> fix(c(0.1, 0.2))
    t ~ normal(b[grp] + 0.01 * q[grp] + 0.01 * q[3] + c0[1] - 0.1, e, observed = TRUE)
  })
  f <- quiet(fit(jaba_graph(m, d), nuts(chains = 2, seed = 3)))
  est <- coef(f)
  expect_true(all(est[c("k[1, 1]", "k[2, 1]", "k[3, 1]")] < est[c("k[1, 2]", "k[2, 2]", "k[3, 2]")]))
  expect_equal(unname(est[c("R[1, 1]", "R[2, 2]")]), c(1, 1))
  expect_equal(est[["R[2, 1]"]], est[["R[1, 2]"]])
  expect_equal(est[["R[2, 1]"]], 0.9 / sqrt(2), tolerance = 0.3)
  expect_equal(est[["b[1]"]], 0)
  expect_equal(est[["b[2]"]], 2, tolerance = 0.2)
  expect_equal(est[["q[1]"]], est[["q[2]"]])
  expect_false(any(grepl("free|raw|cov|cpc", names(est))))
  one <- fit_values(f)[[1L]]
  expect_equal(lapply(one[c("k", "R", "c0", "e")], dim), list(k = c(3L, 2L), R = c(2L, 2L), c0 = NULL, e = NULL))
  expect_equal(one$c0, c(0.1, 0.2))
  expect_length(predict(f)$k3, 3L * N)
})

test_that("a fully fixed parameter does not inform its hyperparameters, and smooth_curve() works", {
  set.seed(606)
  m <- jaba_model({
    tau ~ half_normal(1)
    b ~ normal(0, tau, dim = 4) |> fix(v)
    mu ~ normal(0, 1)
    y ~ normal(mu + b[k], 1, observed = TRUE)
  })
  d <- list(v = c(3, -3, 2.5, -2), k = 1:4, y = c(3, -3, 2.5, -2))
  f <- quiet(fit(jaba_graph(m, d), nuts(draws = 1000, chains = 2, seed = 1)))
  expect_equal(coef(f)[["tau"]], sqrt(2 / pi), tolerance = 0.1)
  age <- runif(60L, 6, 18)
  sm <- smooth_basis(age, k = 8L)
  m <- jaba_model({
    level ~ normal(0, 5)
    slope ~ normal(0, 2)
    curve_sd ~ gamma(2, 2)
    sigma ~ half_normal(2)
    w ~ normal(0, curve_sd, dim = K)
    curve <- level + slope * line + wiggle %*% w
    y ~ normal(curve, sigma, observed = TRUE)
  })
  d <- list(y = 1 + 0.6 * sin((age - 6) / 12 * pi) + rnorm(60, 0, 0.3), line = sm$line, wiggle = sm$wiggle, K = sm$K)
  f <- quiet(fit(jaba_graph(m, d), nuts(draws = 150, warmup = 150, chains = 2, adapt_delta = 0.9)))
  cv <- smooth_curve(f, sm, at = seq(7, 17, length.out = 11L))
  expect_equal(nrow(cv), 11L)
  expect_true(all(is.finite(cv$curve)))
})

test_that("condition_out() draws the item parameters without the persons", {
  set.seed(7)
  N <- 200L
  J <- 5L
  b <- c(0, -1, 0.5, 1, -0.5)
  d <- list(person = rep(1:N, J), item = rep(1:J, each = N), N = N, J = J)
  d$y <- rbinom(N * J, 1, plogis(rnorm(N, 1, 2)[d$person] - b[d$item]))
  m <- jaba_model({
    b ~ normal(0, 3, dim = J) |> fix(c(0, NA, NA, NA, NA))
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  f <- quiet(fit(jaba_graph(m, d) |> condition_out(theta), nuts(seed = 1)))
  expect_named(coef(f), paste0("b[", 1:J, "]"))
  expect_equal(unname(coef(f)), b, tolerance = 0.5)
  expect_error(predict(f), "conditioned out")
})

test_that("both samplers give the same posterior and the same kind of fit", {
  skip_if_not_installed("nutpieR")
  set.seed(1)
  d <- list(y = rnorm(40, 1, 2), N = 40)
  m <- jaba_model({
    mu ~ normal(0, 5)
    sigma ~ half_normal(5)
    y ~ normal(mu, sigma, observed = TRUE)
  })
  fits <- lapply(c("nutpie", "cmdstan"), \(s) quiet(fit(jaba_graph(m, d), nuts(sampler = s, draws = 1000, chains = 2, seed = 1))))
  expect_equal(coef(fits[[1]]), coef(fits[[2]]), tolerance = 0.05)
  expect_equal(names(fits[[1]]), names(fits[[2]]))
  expect_equal(names(fits[[1]]$diagnostics), names(fits[[2]]$diagnostics))
  expect_equal(fits[[1]]$diagnostics$warmup, 400)
  expect_length(fits[[1]]$diagnostics$ebfmi, 2)
})

test_that("install_nuts() asks before it installs, and finds what is there", {
  expect_length(nuts_missing(FALSE), as.integer(!requireNamespace("nutpieR", quietly = TRUE)) * (1L + (!nutpie_ready_made() && !nzchar(cargo_path()))))
  skip_if_not_installed("nutpieR")
  expect_output(works <- install_nuts(cmdstan = FALSE, ask = FALSE), "nutpie.*ready")
  expect_equal(works, c(nutpie = TRUE))
})
