# Structure of a model: sums over classes, missing and censored answers, fixed elements, functions, condition_out()

skip_on_cran()
skip_if(is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE)), "CmdStan is not installed")

long <- function(N, J) list(N = N, J = J, person = rep(seq_len(N), J), item = rep(seq_len(J), each = N))

test_that("one class for each person, with every way to write its prior and its answers", {
  set.seed(1)
  d <- c(long(4L, 2L), list(C = 3L, al = c(2, 1, 1.5), k01 = c(0, 1, 2), x = c(0.3, -0.6, 1, 0.2)))
  d$y <- rbinom(8, 1, 0.5)
  d$t <- rnorm(8)
  d$t[c(2, 5)] <- NA
  m <- jaba_model({
    pi ~ dirichlet(al)
    p ~ beta(2, 2, dim = c(J, C))
    c ~ categorical(p = pi, dim = N)
    mu ~ normal(0, 1, dim = C) |> ordered()
    s ~ half_normal(1)
    # a parameter whose distribution depends on the class
    th ~ normal(mu[c], s, dim = N)
    part <- mu[c[person]] * 0.5
    y ~ bernoulli(p = p[item, c[person]], observed = TRUE)
    t ~ normal(part + th[person] + part^2, 1, observed = TRUE)
  })
  expect_message(g <- jaba_graph(m, d) |> integrate_out(c), NA)
  expect_lt(density_gap(g), 1e-10)
  # the prior of the class from a covariate, a weight that does not add up to 1, and a class of 0 and 1
  m <- jaba_model({
    g0 ~ normal(0, 1)
    v ~ lognormal(0, 1, dim = C)
    e ~ normal(0, 1, dim = c(J, C))
    b ~ normal(0, 1)
    z ~ categorical(logit = k01[1:3] * (g0 + b * x), dim = N) |> enumerate()
    y ~ bernoulli(logit = e[item, z[person]] + ifelse(z[person] == 2, b, 0), observed = TRUE)
    u ~ categorical(v / sum(v), dim = J) |> enumerate()
    w ~ bernoulli(logit = b)
    t ~ normal(e[1, u[item]] * b, 1, observed = TRUE)
    y0 ~ normal(b + 2 * w + v[1], 1, observed = TRUE)
  })
  d$y0 <- c(0.3, 1)
  expect_lt(density_gap(jaba_graph(m, d) |> integrate_out(w)), 1e-10)
})

test_that("several attributes, a second class of the same person, and classes that depend on each other", {
  set.seed(2)
  d <- c(long(3L, 2L), list(K = 2L, Q = rbind(c(1, 1), c(0, 1)), y = c(1, 0, 0, 1, 1, 1), t = rnorm(6), t2 = rnorm(6),
    t3 = rnorm(4), from = c(5, 3, 1, 1)))
  m <- jaba_model({
    pk ~ beta(1, 1, dim = K)
    alpha ~ bernoulli(pk, dim = c(N, K)) |> enumerate()
    la ~ normal(0, 1)
    theta ~ normal(0, 1, dim = N)
    z ~ bernoulli(logit = la * theta + alpha[row, 1], dim = N) |> enumerate()
    g ~ beta(2, 8, dim = J)
    s ~ beta(2, 8, dim = J)
    m <- prod(alpha[person, ]^Q[item, ])
    y ~ bernoulli(p = m * (1 - s[item]) + (1 - m) * g[item], observed = TRUE)
    t ~ normal(z[person] * la + alpha[person, 2], 1, observed = TRUE)
    # the same computed quantity in the same rows, and in other rows
    t2 ~ normal(m * la, 1, observed = TRUE)
    t3 ~ normal(m[from] * la + m[from], 1, observed = TRUE)
  })
  d$row <- 1:3
  expect_lt(density_gap(jaba_graph(m, d)), 1e-10)
  # a chain of three occasions for each person
  d <- list(N = 3L, al = c(1, 1), person = rep(1:3, 3), time = rep(1:3, each = 3), y = rnorm(9))
  m <- jaba_model({
    p0 ~ dirichlet(al)
    P ~ dirichlet(al, dim = 2)
    mu ~ normal(0, 1, dim = 2)
    z ~ markov(p0, P, dim = c(N, 3)) |> enumerate()
    y ~ normal(mu[z[person, time]], 1, observed = TRUE)
  })
  expect_lt(density_gap(jaba_graph(m, d)), 1e-10)
})

test_that("classes of persons inside classes of schools", {
  set.seed(3)
  # more schools than persons, and a school without persons
  small <- list(N = 2L, S = 3L, al2 = c(1, 1), school = c(3, 1), y = c(0.2, 0.4), t = rnorm(3))
  m <- jaba_model({
    wh ~ dirichlet(al2)
    a ~ normal(0, 1, dim = 2)
    h ~ categorical(wh, dim = S) |> enumerate()
    z ~ bernoulli(logit = a[h[school]], dim = N) |> enumerate()
    t ~ normal(a[h], 1, observed = TRUE)
    y ~ normal(z * a[1], 1, observed = TRUE)
  })
  expect_lt(density_gap(jaba_graph(m, small)), 1e-10)
  d <- c(long(5L, 2L), list(S = 2L, school = c(1, 2, 1, 2, 1), al2 = c(1, 1), al3 = c(1, 2, 1), t = rnorm(2)))
  d$y <- c(1, 0, 1, NA, 1, 0, 0, 1, 1, 0)
  m <- jaba_model({
    wh ~ dirichlet(al2)
    wl ~ dirichlet(al3, dim = 2)
    e ~ normal(0, 2, dim = c(J, 3))
    a ~ normal(0, 1, dim = 2)
    h ~ categorical(wh, dim = S) |> enumerate()
    z ~ categorical(wl[h[school], ], dim = N) |> enumerate()
    t ~ normal(a[h], 1, observed = TRUE)
    y ~ bernoulli(logit = e[item, z[person]] + a[h[school[person]]], observed = TRUE)
  })
  expect_lt(density_gap(jaba_graph(m, d)), 1e-10)
})

test_that("a sum that cannot be written stops", {
  d <- list(N = 4L, K = 2L, al = c(1, 1), y = rnorm(4), a = c(1, 1, 2, 2), b = c(1, 2, 1, 2))
  crossed <- jaba_model({
    p ~ dirichlet(al)
    mu ~ normal(0, 1, dim = 2)
    z1 ~ categorical(p, dim = K) |> enumerate()
    z2 ~ categorical(p, dim = K) |> enumerate()
    y ~ normal(mu[z1[a]] + mu[z2[b]], 1, observed = TRUE)
  })
  expect_error(stan_code(jaba_graph(crossed, d)), "two units|one unit of")
  pair <- jaba_model({
    p ~ dirichlet(al)
    mu ~ normal(0, 1, dim = 2)
    z1 ~ categorical(p, dim = K) |> enumerate()
    y ~ normal(mu[z1[a]] + mu[z1[b]], 1, observed = TRUE)
  })
  expect_error(stan_code(jaba_graph(pair, d)), "two units")
  open <- jaba_model({
    p ~ dirichlet(al)
    mu ~ normal(0, 1, dim = 2)
    z1 ~ categorical(p, dim = K)
    y ~ normal(mu[z1[a]], 1, observed = TRUE)
  })
  expect_error(stan_code(jaba_graph(open, d)), "integrate_out\\(z1\\)")
})

test_that("censored, truncated and missing answers", {
  set.seed(4)
  n <- 12L
  d <- list(J = 3L, item = rep(1:3, 4), x = rnorm(n), top = 1.2)
  dists <- c("weibull", "normal", "lognormal", "exponential", "gamma", "beta", "logistic", "student_t", "inv_gamma", "shash",
    "double_exponential")
  for (k in seq_along(dists)) d[[paste0("c", k)]] <- if (dists[k] == "beta") pmin(pmax(rbeta(n, 2, 2), 0.3), 0.6) else
    pmin(pmax(rexp(n, 0.7), 0.4), 1.2)
  d$t1 <- abs(rnorm(n)) + 0.1
  d$t2 <- runif(n, 0.2, 2)
  d$t3 <- d$t1
  d$t1[3] <- NA
  d$x[3] <- NA
  d$t4 <- pmin(d$t2, 1)
  m <- jaba_model({
    b ~ normal(0, 1, dim = J)
    s ~ half_normal(1)
    c1 ~ weibull(s, exp(b[item]), observed = TRUE) |> censor(lower = 0.4, upper = top)
    c2 ~ normal(b[item], s, observed = TRUE) |> censor(lower = 0.4, upper = top)
    c3 ~ lognormal(b[item], s, observed = TRUE) |> censor(upper = top)
    c4 ~ exponential(s, observed = TRUE) |> censor(lower = 0.4, upper = top)
    c5 ~ gamma(s, exp(b[item]), observed = TRUE) |> censor(lower = 0.4, upper = top)
    c6 ~ beta(s, exp(b[item]), observed = TRUE) |> censor(lower = 0.3, upper = 0.6)
    c7 ~ logistic(b[item], s, observed = TRUE) |> censor(lower = 0.4, upper = top)
    c8 ~ student_t(4, b[item], s, observed = TRUE) |> censor(lower = 0.4, upper = top)
    c9 ~ inv_gamma(s, exp(b[item]), observed = TRUE) |> censor(lower = 0.4, upper = top)
    c10 ~ shash(b[item], s, 0.2, 0.9, observed = TRUE) |> censor(lower = 0.4, upper = top)
    c11 ~ double_exponential(b[item], s, observed = TRUE) |> censor(lower = 0.4, upper = top)
    # the row without an answer is left out, so its missing covariate does no harm
    t1 ~ normal(b[item] + x, s, lower = 0, observed = TRUE)
    t2 ~ normal(b[item], s, lower = 0.1, upper = 2, observed = TRUE)
    t3 ~ gamma(s, 2, lower = 0.1, observed = TRUE)
  })
  expect_lt(density_gap(jaba_graph(m, d)), 1e-10)
  bad <- jaba_model({
    b ~ normal(0, 1)
    t3 ~ normal(b * x, 1, observed = TRUE)
  })
  expect_error(stan_code(jaba_graph(bad, d)), "reads missing values")
  bad <- jaba_model({
    b ~ normal(0, 1)
    mu <- b * x
    t3 ~ normal(mu, 1, observed = TRUE)
  })
  expect_error(stan_code(jaba_graph(bad, d)), "reads missing values")
  good <- jaba_model({
    b ~ normal(0, 1)
    mu <- b * x
    t1 ~ normal(mu, 1, observed = TRUE)
  })
  expect_no_error(stan_code(jaba_graph(good, d)))
  # one missing value in a row of a matrix of covariates
  d$X <- cbind(d$t2, c(1, NA, rep(1, 10)))
  rows <- jaba_model({
    b ~ normal(0, 1, dim = 2)
    t1 ~ normal(X %*% b, 1, observed = TRUE)
  })
  expect_error(stan_code(jaba_graph(rows, d)), "reads missing values")
  d$t1[2] <- NA
  expect_no_error(stan_code(jaba_graph(rows, d)))
  out <- jaba_model({
    b ~ normal(0, 1)
    t3 ~ normal(b, 1, upper = 0.5, observed = TRUE)
  })
  expect_error(stan_code(jaba_graph(out, d)), "outside its `upper` bound")
})

test_that("fixed elements, with and without as_data = TRUE", {
  d <- list(J = 4L, K = 2L, v = c(3, -3, 2.5, -2), part = c(3, NA, 2.5, NA), only = c(0, 1, NA, 2), k = rep(1:4, 2),
    y = c(3, -3, 2, -2, 3, -2, 2.5, -1),
    M = rbind(c(1, 0), c(NA, 0), c(NA, NA), c(NA, 1)), al = c(1, 1), W = rbind(c(0.3, 0.7), c(NA, NA), c(NA, NA), c(0.5, 0.5)),
      m0 = c(0, 1), S = matrix(c(1, 0.5, 0.5, 2), 2))
  d$mf <- rbind(c(NA, NA), c(0.3, NA), c(NA, 1), c(0, 0))
  m <- jaba_model({
    tau ~ half_normal(1)
    b1 ~ normal(0, tau, dim = J) |> fix(v)
    b2 ~ normal(0, tau, dim = J) |> fix(part)
    b3 ~ normal(0, tau, dim = J) |> fix(v, as_data = TRUE)
    b4 ~ normal(0, tau, dim = J) |> fix(part, as_data = TRUE)
    b5 ~ normal(0, tau, dim = J, lower = -1, upper = 4) |> fix(only)
    a ~ normal(0, 1, dim = c(J, K)) |> fix(M)
    w ~ dirichlet(al, dim = J) |> fix(W)
    th ~ multi_normal(m0, cov = S, dim = J) |> fix(mf)
    q ~ normal(0, 2, dim = c(J, 2)) |> ordered() |> fix(cuts) |> tie(lab)
    y ~ normal(b1[k] + b2[k] + b3[k] + b4[k] + b5[k] + a[k, 1] * w[k, 1] + th[k, 2] + sum(q[k, ]), 1, observed = TRUE)
  })
  d$cuts <- rbind(c(-1, 1), c(NA, NA), c(NA, NA), c(NA, NA))
  d$lab <- rbind(c(NA, NA), c("a", "b"), c("a", "b"), c("c", "d"))
  g <- jaba_graph(m, d)
  expect_lt(density_gap(g), 1e-10)
  s <- jaba.nuts:::stan_program(g)
  expect_equal(s$constants$b1, d$v)
})

test_that("sums and other functions inside a row", {
  set.seed(5)
  P <- 4L
  J <- 3L
  own <- list(softp = function(x) log1p(exp(x)), curve = function(x, by = 2) {
    y <- x * by
    y <- y + 1
    return(ifelse(y > 0, y / 3, exp(y)))
  }, log_cosh = function(x) x / 2)
  old <- options(jaba.graph.custom_funs = own)
  on.exit(options(old))
  forms <- alist(sum(X[row, ] * b), sum(a[item, ] * w), sum(a[item, ] * th[person, ]), inprod(a[item, ], th[person, ]),
    mean(a[item, ]), prod(a[item, ]),
    max(a[item, ]), min(a[item, ]), sum(a[item, ] * th[person, 1]), sum(a[item, 1:2] * w[1:2]), sum(a[item, ] * exp(w)),
      sum((a[item, ] - mean(a[item, ]))^2),
    sum(X[row, ] * max(a[item, ])), exp(-sum(a[item, ]^2)) + x, X %*% b, max(b[1] * x, z) + min(a[item, 1], 0) + max(x, z),
      e[item] + sum(e0) + mean(x) + max(e0),
    softp(e0[item]) + curve(x) + log_cosh(x), pnorm(e0[item]) + plogis(x) * 2^e0[item],
      ifelse(x > 0, e0[item], 1) + (n1 / n2) + 1 / n2, x / 2 - (e0[item] - x) - 3 * (x / n2),
    log(e0[item]^2 + 1) + abs(x) + lgamma(z^2 + 1), (n1 + 1) %% 3 + round(x) + e0[(item + 1) %% 3 + 1], -e0[item]^2 + (-x)^2,
      stukel(e0[item], 0.3, -0.2), sum(e0[from:item]), sum(A3[item, , ]),
    sum(ifelse(w > 0, a[item, ], 0.5)) + mean(softp(a[item, ])) * max(curve(a[item, ]) + w), A3[item, 1, 2] * sum(A3[item, , 1]))
  names(forms) <- paste0("f", seq_along(forms))
  lines <- Map(function(v, f) bquote(.(as.name(v)) <- .(f)), names(forms), forms)
  seen <- Map(function(v, y) call("~", as.name(y), bquote(normal(.(as.name(v)), 1, observed = TRUE))), names(forms),
    paste0("y", seq_along(forms)))
  m <- model_of(c(alist(a ~ normal(0, 1, dim = c(J, K)), b ~ normal(0, 1, dim = K), th ~ normal(0, 1, dim = c(P, K)),
    e0 ~ normal(0, 1, dim = J),
    A3 ~ normal(0, 1, dim = c(J, 2, K))), list(quote(e <- e0 - mean(e0))), unname(lines), unname(seen)))
  # the usual case, one column, and one row
  for (K in c(2L, 3L)) {
    n <- P * J
    d <- list(P = P, J = J, K = K, person = rep(1:P, J), item = rep(1:J, each = P), row = 1:n, X = matrix(rnorm(n * K), n),
      x = rnorm(n), z = rnorm(n),
      w = rnorm(K), n1 = 1:n, n2 = 2L, from = rep(1L, n))
    for (k in seq_along(forms)) d[[paste0("y", k)]] <- rnorm(n)
    expect_lt(density_gap(jaba_graph(m, d)), 1e-10)
  }
})

test_that("a function that Stan does not have stops with its name", {
  d <- list(y = c(0.1, 0.4), x = c(1, 2))
  old <- options(jaba.graph.custom_funs = list(own = function(x) besselJ(x, 0)))
  on.exit(options(old))
  m <- jaba_model({
    b ~ normal(0, 1)
    y ~ normal(own(b) * x, 1, observed = TRUE)
  })
  expect_error(stan_code(jaba_graph(m, d)), "own.*besselJ")
})

test_that("condition_out() gives the probability of the answers given each total score", {
  set.seed(6)
  d <- long(5L, 3L)
  d$y <- rbinom(15, 1, 0.5)
  d$y[4] <- NA
  d$x <- rnorm(5)
  rasch <- jaba_model({
    b ~ normal(0, 1.5, dim = J) |> fix(c(0, NA, NA))
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
  })
  d$t <- sample(3, 15, TRUE)
  pcm <- jaba_model({
    st ~ normal(0, 1.5, dim = c(J, 2)) |> fix(rbind(c(0, NA), c(NA, NA), c(NA, NA)))
    theta ~ normal(0, 1, dim = N)
    t ~ partial_credit(theta[person], st[item, ], observed = TRUE)
  })
  # P(answers | total) by hand: the density over the sum of the densities of all answers with the same total, at any theta
  by_hand <- function(g, y, values, x, par) {
    ir <- reference(g)$ir
    prior <- Filter(function(d) d$kind == "prior" && d$target == par, ir$decls)
    rows <- ir_logjoint(ir, c(x, list(theta = rep(0.3, 5))), by = "row")
    lp <- function(ans) {
      ir$inputs[[y]][!is.na(d[[y]])] <- ans
      r <- ir_logjoint(ir, c(x, list(theta = rep(0.3, 5))), by = "row")
      r$logdens[r$kind == "lik"]
    }
    here <- which(!is.na(d[[y]]))
    out <- sum(rows$logdens[grepl(paste0("^", par), rows$node)])
    for (n in 1:5) {
      own <- which(d$person[here] == n)
      all <- as.matrix(expand.grid(rep(list(values), length(own))))
      now <- d[[y]][here]
      got <- apply(all, 1L, function(a) {
        now[own] <- a
        sum(lp(now)[here[own]])
      })
      same <- rowSums(all) == sum(now[own])
      mine <- colSums(t(all) == now[own]) == length(own)
      out <- out + got[mine] - log(sum(exp(got[same])))
    }
    unname(out)
  }
  for (k in 1:2) {
    g <- jaba_graph(list(rasch, pcm)[[k]], d)
    par <- c("b", "st")[k]
    x <- random_point(reference(g))[par]
    s <- jaba.nuts:::stan_program(g |> condition_out(theta))
    expect_equal(stan_logdens(s, list(x)), by_hand(g, c("y", "t")[k], list(0:1, 1:3)[[k]], x, par), tolerance = 1e-10)
  }
  two <- jaba_model({
    a ~ lognormal(0, 1, dim = J)
    theta ~ normal(0, 1, dim = N)
    y ~ bernoulli(logit = a[item] * theta[person], observed = TRUE)
  })
  expect_error(stan_code(suppressWarnings(jaba_graph(two, d) |> condition_out(theta))), "Rasch")
})

test_that("names that Stan does not take, labels, and sizes of one", {
  d <- list(real = c(0.3, -0.2, 0.5, 1.1), item = factor(c("b", "a", "b", "a")), who = c("x", "y", "y", "x"),
    data = c(1.5, 2, 0.1, 0.4), one = rep(1L, 4),
    x.1 = c(1, 0, 1, 1), al = c(1, 2), z1 = 0.7, W = matrix(1:4 / 4, 4, 1))
  m <- jaba_model({
    lower ~ normal(0, 1, dim = "item")
    target ~ normal(0, 1, dim = "who")
    n ~ normal(0, 1, dim = 1)
    k ~ normal(n[1], 1, dim = c(1, 1))
    offset ~ half_normal(1)
    b.1 ~ normal(0, 1, dim = c(1, 2))
    beta ~ normal(0, 1, dim = 1)
    vector ~ dirichlet(al)
    i ~ bernoulli(p = vector[1], dim = 1) |> enumerate()
    model <- lower[item] + target[who] * data + W %*% beta
    real ~ normal(model + n[one] + k[one, one] + b.1[1, 2] * x.1 + i, offset, observed = TRUE)
    z1 ~ normal(offset, 1, observed = TRUE)
  })
  g <- jaba_graph(m, d, coords = list(item = c("a", "b"), who = c("x", "y")))
  expect_lt(density_gap(g), 1e-10)
  expect_match(stan_code(g), "vector[N_item] lower_1;", fixed = TRUE)
})

test_that("sums with no clear meaning in a row stop", {
  n <- 12L
  d <- list(P = 4L, J = 3L, K = 2L, person = rep(1:4, 3), item = rep(1:3, each = 4), row = 1:n, X = matrix(rnorm(2 * n), n),
    w = c(1, 2), y = rnorm(n))
  old <- options(jaba.graph.custom_funs = list(share = function(x) x / sum(x)))
  on.exit(options(old))
  forms <- list(list(quote(sum(b[item])), "not the whole vector"), list(quote(sum(a[item, ] * b)), "same length"),
    list(quote(sum(cumsum(a[item, ]))), "whole vector"),
    list(quote(max(a[item, ], 0)), "empty index|whole slice"), list(quote(sum(X %*% w)), "not the whole vector"),
    list(quote(sum(share(a[item, ])^2)), "share"))
  for (f in forms) {
    m <- model_of(list(quote(a ~ normal(0, 1, dim = c(J, K))), quote(b ~ normal(0, 1, dim = J)),
      bquote(y ~ normal(.(f[[1L]]) + a[item, 1] + b[item], 1, observed = TRUE))))
    expect_error(stan_code(jaba_graph(m, d)), f[[2L]])
  }
})

test_that("modifiers that are not a posterior or have no counterpart stop", {
  d <- list(y = c(0.2, 0.5, 0.8))
  cut <- jaba_model({
    a ~ normal(0, 1) |> cut()
    y ~ normal(a, 1, observed = TRUE)
  })
  expect_error(stan_code(jaba_graph(cut, d)), "cut\\(\\)")
  top <- jaba_model({
    p ~ beta(1, 1, dim = 3) |> ordered()
    y ~ normal(p, 1, observed = TRUE)
  })
  expect_error(stan_code(jaba_graph(top, d)), "upper bound")
  wrong <- jaba_model({
    a ~ uniform(1, 0)
    y ~ normal(a, 1, observed = TRUE)
  })
  expect_error(stan_code(jaba_graph(wrong, d)), "not below its upper bound")
})
