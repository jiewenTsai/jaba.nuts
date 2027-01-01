# The distributions of jaba.graph in Stan, with every constant of the density

# Functions that Stan does not have. Only those that a model uses are written into its program
stan_functions <- list(
  mod = "// remainder with the sign of the divisor, as in R
int mod(int a, int b) {
  return ((a % b) + b) % b;
}
real mod(real a, real b) {
  return a - b * floor(a / b);
}",
  floor_div = "// a %/% b as in R: rounds down
int floor_div(int a, int b) {
  return (a - ((a % b) + b) % b) %/% b;
}
real floor_div(real a, real b) {
  return floor(a / b);
}",
  as_rows = "// an array of vectors as the rows of a matrix
matrix as_rows(array[] vector x) {
  matrix[size(x), num_elements(x[1])] out;
  for (i in 1:size(x)) out[i] = x[i]';
  return out;
}",
  last_slice = "// the matrix M[, , g]
matrix last_slice(array[] matrix M, int g) {
  matrix[size(M), rows(M[1])] out;
  for (i in 1:size(M)) out[i] = M[i, , g]';
  return out;
}",
  bernoulli_probit = "// P(y = 1) = Phi(eta), on the log scale: log(Phi(eta)) itself is -inf far in the tail
real bernoulli_probit_lpmf(int y, real eta) {
  return std_normal_lcdf((2 * y - 1) * eta | );
}
real bernoulli_probit_lpmf(array[] int y, vector eta) {
  return std_normal_lcdf((2 * to_vector(y) - 1) .* eta | );
}",
  binomial_probit = "real binomial_probit_lpmf(int y, int n, real eta) {
  return lchoose(n, y) + (y == 0 ? 0 : y * std_normal_lcdf(eta | )) + (y == n ? 0 : (n - y) * std_normal_lcdf(-eta | ));
}",
  zero_inflated_poisson = "// zi: probability of a structural zero
real zero_inflated_poisson_lpmf(int y, real lambda, real zi) {
  return y == 0 ? log_mix(zi, 0, -lambda) : log1m(zi) + poisson_lpmf(y | lambda);
}",
  partial_credit = "// partial credit: log P(y = k) is proportional to the sum of disc * (eta - steps[h]) over h < k
real partial_credit_lpmf(int y, real eta, vector steps, real disc) {
  return categorical_logit_lpmf(y | append_row(0, cumulative_sum(disc * (eta - steps))));
}
real partial_credit_lpmf(int y, real eta, vector steps, vector disc) {
  return categorical_logit_lpmf(y | append_row(0, cumulative_sum(disc .* (eta - steps))));
}",
  shash = "// sinh-arcsinh (Jones and Pewsey, 2009): sinh(tail * asinh(z) - skew) is standard normal
real shash_lpdf(real y, real mu, real sigma, real skew, real tail) {
  real z = (y - mu) / sigma;
  real u = tail * asinh(z) - skew;
  return std_normal_lpdf(sinh(u) | ) + abs(u) + log1p_exp(-2 * abs(u)) - log2() + log(tail) - 0.5 * log1p(z ^ 2) - log(sigma);
}
real shash_lcdf(real y, real mu, real sigma, real skew, real tail) {
  return std_normal_lcdf(sinh(tail * asinh((y - mu) / sigma) - skew) | );
}
real shash_lccdf(real y, real mu, real sigma, real skew, real tail) {
  return std_normal_lcdf(-sinh(tail * asinh((y - mu) / sigma) - skew) | );
}",
  pc_prec = "// precision with P(1 / sqrt(tau) > u) = alpha
real pc_prec_lpdf(real tau, real u, real alpha) {
  real lambda = -log(alpha) / u;
  return log(lambda / 2) - 1.5 * log(tau) - lambda / sqrt(tau);
}",
  half_t = "// t distribution cut at 0, for a standard deviation
real half_t_lpdf(real y, real df, real scale) {
  return student_t_lpdf(y | df, 0, scale) + log2();
}",
  half_t_var = "// the variance of a standard deviation with the half-t distribution
real half_t_var_lpdf(real y, real df, real scale) {
  return student_t_lpdf(sqrt(y) | df, 0, scale) - 0.5 * log(y);
}",
  score_total = "// log of the summed weights of all answer patterns with the total score s - 1, for s = 1, 2, ...
// z[j][k]: log weight of category k of answer j (Andersen, 1972)
vector score_total(array[] vector z) {
  int M = num_elements(z[1]) - 1;
  vector[1 + size(z) * M] g;
  g[1] = 0;
  for (j in 1:size(z)) {
    int top = (j - 1) * M;
    vector[top + 1] old = head(g, top + 1);
    for (s in 0:(top + M)) {
      int lo = max(0, s - top);
      int hi = min(M, s);
      vector[hi - lo + 1] term;
      for (k in lo:hi) term[k - lo + 1] = old[s - k + 1] + z[j][k + 1];
      g[s + 1] = log_sum_exp(term);
    }
  }
  return g;
}"
)

# One distribution: name in Stan, its arguments as R expressions, and
#   pmf    discrete
#   each   takes one value at a time, so it needs a loop
#   vec    which arguments are the K values of one row
stan_dist <- function(dist, a, p = NULL) {
  d <- function(f, ..., pmf = FALSE, each = FALSE, vec = integer(0)) {
    list(f = f, args = list(...), pmf = pmf, each = each, vec = vec)
  }
  is <- function(e, fn) call_name(e) == fn
  # scale = 1 / rate, as jaba.graph writes it, back to the rate
  inverse <- function(e) if (is(e, "/") && is.numeric(e[[2L]]) && e[[2L]] == 1) e[[3L]] else call("/", 1, e)
  switch(dist,
    dnorm = d("normal", a$mean, a$sd),
    dlnorm = d("lognormal", a$meanlog, a$sdlog),
    dt = d("student_t", a$df, a$mu, a$sigma),
    dexp = d("exponential", a$rate),
    dgamma = d("gamma", a$shape, inverse(a$scale)),
    dinvgamma = d("inv_gamma", a$shape, inverse(a$rate)),
    dbeta = {
      # beta_proportion(mu, phi) arrives as beta(mu * phi, (1 - mu) * phi)
      x <- a$shape1
      y <- a$shape2
      mean_form <- is(x, "*") && is(y, "*") && identical(x[[3L]], y[[3L]]) && identical(y[[2L]], call("-", 1, x[[2L]]))
      if (mean_form) d("beta_proportion", x[[2L]], x[[3L]]) else d("beta", x, y)
    },
    dunif = d("uniform", a$min, a$max),
    dlogis = d("logistic", a$location, a$scale),
    dweib = d("weibull", a$shape, a$scale),
    dpc_sd = d("exponential", bquote(-log(.(a$alpha)) / .(a$u))),
    dpc_prec = d("pc_prec", a$u, a$alpha, each = TRUE),
    dshash = d("shash", a$mu, a$sigma, a$nu, a$tau, each = TRUE),
    dald = {
      # double_exponential(mu, sigma) arrives with sigma / 2 and tau = 0.5
      even <- identical(a$tau, 0.5) && is(a$sigma, "/") && identical(a$sigma[[3L]], 2)
      if (even) d("double_exponential", a$mu, a$sigma[[2L]]) else d("skew_double_exponential", a$mu, call("*", 2, a$sigma), a$tau)
    },
    dbern = , dbern_logit = , dbern_probit = , dbern_cloglog = {
      e <- strip(a$prob %||% switch(dist, dbern_logit = call("ilogit", a$eta), dbern_probit = call("phi", a$eta),
        call("icloglog", a$eta)))
      if (is(e, "ilogit")) d("bernoulli_logit", e[[2L]], pmf = TRUE) else
        if (is(e, "phi")) d("bernoulli_probit", e[[2L]], pmf = TRUE) else d("bernoulli", e, pmf = TRUE)
    },
    dbin = {
      e <- strip(a$prob)
      if (is(e, "ilogit")) d("binomial_logit", a$size, e[[2L]], pmf = TRUE) else
        if (is(e, "phi")) d("binomial_probit", a$size, e[[2L]], pmf = TRUE, each = TRUE) else d("binomial", a$size, e, pmf = TRUE)
    },
    dpois = , dpois_log = {
      e <- strip(a$lambda %||% call("exp", a$log_lambda))
      if (is(e, "exp")) d("poisson_log", e[[2L]], pmf = TRUE) else d("poisson", e, pmf = TRUE)
    },
    dnegbin = {
      # mean and size arrive as prob = size / (size + mean)
      e <- strip(a$prob)
      ours <- is(e, "/") && is(e[[3L]], "+") && identical(e[[2L]], a$size) && identical(e[[3L]][[2L]], a$size)
      mu <- if (ours) strip(e[[3L]][[3L]]) else bquote(.(a$size) * (1 - .(e)) / .(e))
      if (is(mu, "exp")) d("neg_binomial_2_log", mu[[2L]], a$size, pmf = TRUE) else d("neg_binomial_2", mu, a$size, pmf = TRUE)
    },
    dzipois = d("zero_inflated_poisson", a$lambda, a$zi, pmf = TRUE, each = TRUE),
    dcat = {
      from <- if (is(a$prob, "[")) as.character(a$prob[[2L]]) else ""
      d("categorical", if (from %in% p$simplex) a$prob else call("/", a$prob, call("sum", a$prob)), pmf = TRUE, vec = 1L)
    },
    dcatlogit = d("categorical_logit", a$z, pmf = TRUE, vec = 1L),
    dordlogit = d("ordered_logistic", a$eta, a$cut, pmf = TRUE, vec = 2L),
    dordprobit = d("ordered_probit", a$eta, a$cut, pmf = TRUE, vec = 2L),
    dpcm = d("partial_credit", a$eta, a$cut, a$disc, pmf = TRUE, each = TRUE, vec = 2L),
    dtppcm = d("partial_credit", a$eta, a$cut, a$disc, pmf = TRUE, each = TRUE, vec = 2:3),
    ddirch = d("dirichlet", a$alpha, vec = 1L),
    dmnorm = if (is(a$cov, "inverse")) d("multi_normal_prec", a$mean, a$cov[[2L]], vec = 1:2) else
      d("multi_normal", a$mean, a$cov, vec = 1:2),
    dwish = d("wishart", a$df, a$scale, vec = 2L),
    dinvwish = d("inv_wishart", a$df, a$scale, vec = 2L),
    dlkj = d("lkj_corr", a$eta),
    d_half_t = d("half_t", a$df, a$scale, each = TRUE),
    d_half_t_var = d("half_t_var", a$df, a$scale, each = TRUE),
    halt("the distribution %s() has no density in Stan", sub("^d_?", "", dist))
  )
}

# The log density of `lhs`, one term or the sum over a whole column. `d` has dist, args and the bounds lower and upper.
# `part`: "density", or for a censored answer the probability below ("lcdf") or above ("lccdf") the limit in `lhs`
stan_density <- function(d, lhs, p, cx, part = "density") {
  if (d$dist == "dloglik") {
    x <- stan_expr(d$args$ll, p, cx)
    if (!is.null(cx$col) && !x$t %in% c("col", "ints")) fail(cx, "one number for all rows")
    return(if (one(x)) x else val(sprintf("sum(%s)", x$s)))
  }
  ds <- stan_dist(d$dist, d$args, p)
  if (ds$f %in% names(stan_functions)) p$use(ds$f)
  y <- if (is.list(lhs)) lhs else stan_expr(lhs, p, cx)
  col <- !is.null(cx$col)
  if (col && (ds$each || !y$t %in% c("ints", "col", "arows", "mat"))) fail(cx, "one value at a time")
  if (y$t == "ints" && !ds$pmf) y <- to_vec(y)
  if (y$t %in% c("real", "col") && ds$pmf) fail(cx, "`%s` must be whole numbers", deparse1(lhs))
  x <- lapply(seq_along(ds$args), function(k) {
    x <- stan_expr(ds$args[[k]], p, cx)
    count <- ds$f %in% c("binomial", "binomial_logit", "binomial_probit") && k == 1L
    if (!count) x <- to_vec(x)
    ok <- if (count) x$t %in% c("int", "ints") else if (k %in% ds$vec) x$t %in% c("k", "mat", "arows") else one(x) || x$t == "col"
    if (!ok) fail(cx, "an argument of %s() has a form that Stan does not take", ds$f)
    x
  })
  if (col && startsWith(ds$f, "categorical") && x[[1L]]$t == "arows") fail(cx, "one vector of probabilities for all rows")
  if (col && startsWith(ds$f, "ordered_") && one(x[[1L]])) fail(cx, "one location for a column of answers")
  args <- paste(vapply(x, `[[`, "", "s"), collapse = ", ")
  # Stan sums over the longest argument. When all are numbers, the constant is counted once for every value
  single <- all(vapply(x, one, NA))
  f <- function(what, at) sprintf("%s_%s(%s | %s)", ds$f, what, at, args)
  if (part != "density") {
    # A density of our own has no cumulative function unless its text has one
    own <- stan_functions[[ds$f]]
    if (ds$pmf || (!is.null(own) && !grepl("_lccdf", own)) ||
      ds$f %in% c("dirichlet", "multi_normal", "multi_normal_prec", "wishart", "inv_wishart", "lkj_corr")) {
      halt("censor() is not available for %s()", ds$f)
    }
    return(val(f(part, y$s)))
  }
  out <- f(if (ds$pmf) "lpmf" else "lpdf", y$s)
  b <- lapply(d[c("lower", "upper")], function(e) if (!is.null(e)) to_vec(stan_expr(e, p, cx)))
  if (is.null(b$lower) && is.null(b$upper)) return(val(out))
  if (!all(vapply(Filter(Negate(is.null), b), function(z) one(z) || z$t == "col", NA))) fail(cx, "bounds of this form")
  single <- single && all(vapply(Filter(Negate(is.null), b), one, NA))
  if (!is.null(b$lower) && !is.null(b$upper)) {
    if (col && !single) fail(cx, "two bounds that differ between rows")
    size <- sprintf("log_diff_exp(%s, %s)", f("lcdf", b$upper$s), f("lcdf", b$lower$s))
  } else {
    size <- if (is.null(b$upper)) f("lccdf", b$lower$s) else f("lcdf", b$upper$s)
  }
  if (col && single) size <- sprintf("num_elements(%s) * %s", sub("^to_vector\\((\\w+)\\)$", "\\1", y$s), size)
  val(paste(out, "-", size), "real", 5)
}
