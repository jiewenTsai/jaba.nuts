# AD-safe log-density evaluators for all jaba.graph DSL distributions
# Uses exact canonical argument names from jaba.graph/R/dsl.R and RTMB AD overloads.

# Broadcast a 1D vector or scalar to length n (AD-safe)
nuts_bcast <- function(v, n) {
  if (length(v) == n) return(v)
  if (length(v) == 1L) return(v[rep.int(1L, n)])
  rep_len(v, n)
}

# Extract column k of either a 2D (n x M) matrix or a shared 1D (length M) vector broadcast to length n
nuts_col_k <- function(mat_or_vec, k, n) {
  if (length(dim(mat_or_vec)) == 2L) {
    v <- mat_or_vec[, k]
    if (length(v) == 1L && n > 1L) v <- v[rep.int(1L, n)]
    return(v)
  }
  val <- mat_or_vec[k]
  if (n > 1L) val[rep.int(1L, n)] else val
}

# Smooth left-tail sign-flipped log(Phi(b) - Phi(a)) for a < b:
# Avoids catastrophic cancellation for large positive cutpoints without AD comparison errors.
nuts_log_diff_pnorm <- function(a, b) {
  m <- 0.5 * (a + b)
  d <- 0.5 * (b - a)
  # Smooth reflection to the left tail: -sqrt(m^2 + 1e-30) is C-infinity everywhere
  # and matches -|m| to machine precision. Since log(Phi(m+d)-Phi(m-d)) is even in m,
  # its derivative at m = 0 is identically 0.
  m_neg <- -sqrt(m * m + 1e-30)
  a_l <- m_neg - d
  b_l <- m_neg + d
  nuts_logspace_sub(nuts_pnorm(b_l, log.p = TRUE), nuts_pnorm(a_l, log.p = TRUE))
}

# Truncation log normalizing constant log(F(upper) - F(lower)) for truncatable distributions
nuts_trunc_logZ <- function(dist, args, lower, upper) {
  has_lo <- !is.null(lower) && any(is.finite(lower))
  has_hi <- !is.null(upper) && any(is.finite(upper))
  if (!has_lo && !has_hi) return(0)

  if (dist == "normal") {
    mu <- args$mu
    sg <- args$sigma
    if (has_lo && has_hi) {
      return(nuts_log_diff_pnorm((lower - mu) / sg, (upper - mu) / sg))
    }
    if (has_lo) return(nuts_pnorm(-(lower - mu) / sg, log.p = TRUE))
    return(nuts_pnorm((upper - mu) / sg, log.p = TRUE))
  }
  if (dist == "lognormal") {
    mu <- args$mu
    sg <- args$sigma
    if (has_lo && has_hi) {
      return(nuts_log_diff_pnorm((log(lower) - mu) / sg, (log(upper) - mu) / sg))
    }
    if (has_lo) return(nuts_pnorm(-(log(lower) - mu) / sg, log.p = TRUE))
    return(nuts_pnorm((log(upper) - mu) / sg, log.p = TRUE))
  }
  if (dist == "exponential") {
    lam <- args$lam
    if (has_lo && has_hi) return(nuts_logspace_sub(-lam * lower, -lam * upper))
    if (has_lo) return(-lam * lower)
    return(nuts_logspace_sub(0 * lam, -lam * upper))
  }
  if (dist == "gamma") {
    al <- args$alpha
    be <- args$beta
    if (has_lo && has_hi) {
      return(log(RTMB::pgamma(upper, shape = al, scale = 1 / be) -
                 RTMB::pgamma(lower, shape = al, scale = 1 / be)))
    }
    if (has_lo) return(log(1 - RTMB::pgamma(lower, shape = al, scale = 1 / be)))
    return(log(RTMB::pgamma(upper, shape = al, scale = 1 / be)))
  }
  if (dist == "beta") {
    al <- args$alpha
    be <- args$beta
    if (has_lo && has_hi) return(log(RTMB::pbeta(upper, al, be) - RTMB::pbeta(lower, al, be)))
    if (has_lo) return(log(1 - RTMB::pbeta(lower, al, be)))
    return(log(RTMB::pbeta(upper, al, be)))
  }
  if (dist == "student_t") {
    # Half-t when lower == 0 and mu == 0 is exact: log(0.5)
    if (has_lo && !has_hi && !inherits(lower, "advector") && all(lower == 0) &&
        !inherits(args$mu, "advector") && all(args$mu == 0)) {
      return(-log(2))
    }
    stop("jaba.nuts: general truncated student_t() with non-zero bounds is not supported in RTMB", call. = FALSE)
  }
  0
}

# AD-safe log CDF log F(x) for censored continuous univariate observations
nuts_eval_lcdf <- function(dist, x, args) {
  is_ad <- inherits(x, "advector") || any(vapply(args, inherits, logical(1), "advector"))
  switch(dist,
    weibull = {
      z <- args$shape * (log(x) - log(args$scale))
      nuts_logspace_sub(0 * z, -exp(z))
    },
    normal = {
      nuts_pnorm((x - args$mu) / args$sigma, log.p = TRUE)
    },
    lognormal = {
      nuts_pnorm((log(x) - args$mu) / args$sigma, log.p = TRUE)
    },
    exponential = {
      z <- -args$lam * x
      nuts_logspace_sub(0 * z, z)
    },
    logistic = {
      z <- (x - args$mu) / args$s
      -nuts_logspace_add(0 * z, -z)
    },
    gamma = {
      p <- if (is_ad) RTMB::pgamma(x, shape = args$alpha, scale = 1 / args$beta)
           else stats::pgamma(x, shape = args$alpha, scale = 1 / args$beta)
      log(p)
    },
    beta = {
      p <- if (is_ad) RTMB::pbeta(x, args$alpha, args$beta)
           else stats::pbeta(x, args$alpha, args$beta)
      log(p)
    },
    beta_proportion = {
      a1 <- args$mu * args$phi
      a2 <- (1 - args$mu) * args$phi
      p <- if (is_ad) RTMB::pbeta(x, a1, a2) else stats::pbeta(x, a1, a2)
      log(p)
    },
    stop(sprintf("jaba.nuts: censor() is not supported for distribution `%s()`", dist), call. = FALSE)
  )
}

# AD-safe log survival function log(1 - F(x)) for right-censored continuous univariate observations
nuts_eval_lccdf <- function(dist, x, args) {
  is_ad <- inherits(x, "advector") || any(vapply(args, inherits, logical(1), "advector"))
  switch(dist,
    weibull = {
      -exp(args$shape * (log(x) - log(args$scale)))
    },
    normal = {
      nuts_pnorm(-(x - args$mu) / args$sigma, log.p = TRUE)
    },
    lognormal = {
      nuts_pnorm(-(log(x) - args$mu) / args$sigma, log.p = TRUE)
    },
    exponential = {
      -args$lam * x
    },
    logistic = {
      z <- (x - args$mu) / args$s
      -nuts_logspace_add(0 * z, z)
    },
    gamma = {
      p <- if (is_ad) RTMB::pgamma(x, shape = args$alpha, scale = 1 / args$beta)
           else stats::pgamma(x, shape = args$alpha, scale = 1 / args$beta)
      log(1 - p)
    },
    beta = {
      p <- if (is_ad) RTMB::pbeta(x, args$alpha, args$beta)
           else stats::pbeta(x, args$alpha, args$beta)
      log(1 - p)
    },
    beta_proportion = {
      a1 <- args$mu * args$phi
      a2 <- (1 - args$mu) * args$phi
      p <- if (is_ad) RTMB::pbeta(x, a1, a2) else stats::pbeta(x, a1, a2)
      log(1 - p)
    },
    stop(sprintf("jaba.nuts: censor() is not supported for distribution `%s()`", dist), call. = FALSE)
  )
}

# Elementwise log-density vector (or scalar for matrix/multivariate distributions)
# Returns a vector of log-densities (one per element/row) so callers can either sum()
# or multiply by a sparse unit-aggregation matrix S_ov.
nuts_eval_lpdf <- function(dist, x, args, lower = NULL, upper = NULL, extra = NULL) {
  `[<-` <- RTMB::ADoverload("[<-")
  c <- RTMB::ADoverload("c")
  `diag<-` <- RTMB::ADoverload("diag<-")

  lp <- switch(dist,
    normal = {
      RTMB::dnorm(x, args$mu, args$sigma, log = TRUE)
    },
    lognormal = {
      RTMB::dlnorm(x, args$mu, args$sigma, log = TRUE)
    },
    half_normal = {
      RTMB::dnorm(x, 0, args$sigma, log = TRUE) + log(2)
    },
    student_t = {
      RTMB::dt((x - args$mu) / args$sigma, args$nu, log = TRUE) - log(args$sigma)
    },
    half_t = {
      RTMB::dt(x / args$sigma, args$nu, log = TRUE) - log(args$sigma) + log(2)
    },
    cauchy = {
      RTMB::dcauchy(x, args$mu %||% 0, args$sigma %||% 1, log = TRUE)
    },
    half_cauchy = {
      RTMB::dcauchy(x, 0, args$sigma %||% 1, log = TRUE) + log(2)
    },
    exponential = {
      RTMB::dexp(x, rate = args$lam, log = TRUE)
    },
    gamma = {
      RTMB::dgamma(x, shape = args$alpha, scale = 1 / args$beta, log = TRUE)
    },
    inv_gamma = {
      al <- args$alpha
      be <- args$beta
      al * log(be) - lgamma(al) - (al + 1) * log(x) - be / x
    },
    beta = {
      RTMB::dbeta(x, args$alpha, args$beta, log = TRUE)
    },
    beta_proportion = {
      mu <- args$mu
      phi <- args$phi
      RTMB::dbeta(x, mu * phi, (1 - mu) * phi, log = TRUE)
    },
    uniform = {
      0 * x - log(args$upper - args$lower)
    },
    weibull = {
      RTMB::dweibull(x, shape = args$shape, scale = args$scale, log = TRUE)
    },
    logistic = {
      RTMB::dlogis(x, location = args$mu, scale = args$s, log = TRUE)
    },
    double_exponential = {
      -log(2 * args$sigma) - abs(x - args$mu) / args$sigma
    },
    asymmetric_laplace = {
      p <- args$p
      u <- (x - args$mu) / args$sigma
      log(p) + log(1 - p) - log(args$sigma) - 0.5 * (abs(u) + (2 * p - 1) * u)
    },
    shash = {
      nu <- args$skew %||% 0
      tau <- args$tail %||% 1
      z <- (x - args$mu) / args$sigma
      u <- tau * asinh(z) - nu
      log_cosh <- nuts_logspace_add(u, -u) - log(2)
      log(tau) - log(args$sigma) - 0.5 * log(2 * pi) + log_cosh - 0.5 * log(1 + z * z) - 0.5 * sinh(u)^2
    },
    pc_sd = {
      al <- args$alpha %||% 0.01
      lam <- -log(al) / args$u
      log(lam) - lam * x
    },
    pc_prec = {
      al <- args$alpha %||% 0.01
      lam <- -log(al) / args$u
      log(lam / 2) - 1.5 * log(x) - lam / sqrt(x)
    },
    flat = ,
    half_flat = {
      0 * x
    },
    bernoulli = ,
    bern = {
      if (!is.null(args$logit)) {
        RTMB::dbinom_robust(x, 1, args$logit, log = TRUE)
      } else if (!is.null(args$probit)) {
        eta <- args$probit
        x * nuts_pnorm(eta, log.p = TRUE) + (1 - x) * nuts_pnorm(-eta, log.p = TRUE)
      } else {
        RTMB::dbinom(x, 1, args$p, log = TRUE)
      }
    },
    binomial = {
      sz <- args$n
      if (!is.null(args$logit)) {
        RTMB::dbinom_robust(x, sz, args$logit, log = TRUE)
      } else if (!is.null(args$probit)) {
        eta <- args$probit
        lgamma(sz + 1) - lgamma(x + 1) - lgamma(sz - x + 1) +
          x * nuts_pnorm(eta, log.p = TRUE) + (sz - x) * nuts_pnorm(-eta, log.p = TRUE)
      } else {
        RTMB::dbinom(x, sz, args$p, log = TRUE)
      }
    },
    poisson = {
      if (!is.null(args$log)) {
        lm <- args$log
        x * lm - exp(lm) - lgamma(x + 1)
      } else {
        mu <- args$mu
        x * log(mu + 1e-300) - mu - lgamma(x + 1)
      }
    },
    negative_binomial = ,
    neg_binomial = {
      phi <- args$phi
      log_phi <- log(phi)
      log_mu <- if (!is.null(args$log)) args$log else log(args$mu + 1e-300)
      lgamma(x + phi) - lgamma(phi) - lgamma(x + 1) +
        phi * log_phi + x * log_mu - (x + phi) * nuts_logspace_add(log_phi, log_mu)
    },
    zero_inflated_poisson = {
      zi <- args$zi
      zero <- as.numeric(x == 0)
      if (!is.null(args$log)) {
        lm <- args$log
        lam <- exp(lm)
        lp_p <- x * lm - lam - lgamma(x + 1)
      } else {
        lam <- args$mu
        lp_p <- x * log(lam + 1e-300) - lam - lgamma(x + 1)
      }
      zero * nuts_logspace_add(log(zi), log(1 - zi) - lam) + (1 - zero) * (log(1 - zi) + lp_p)
    },
    categorical = ,
    cat = {
      y_int <- as.integer(x)
      n <- length(y_int)
      if (!is.null(args$logit)) {
        z_arg <- args$logit
        K <- if (length(dim(z_arg)) == 2L) ncol(z_arg) else length(z_arg)
        cols <- lapply(seq_len(K), function(k) nuts_col_k(z_arg, k, n))
        lse <- cols[[1L]]
        for (k in 2L:K) lse <- nuts_logspace_add(lse, cols[[k]])
        all_z <- do.call(c, cols)
        all_z[seq_len(n) + (y_int - 1L) * n] - lse
      } else {
        p_arg <- args$p
        K <- if (length(dim(p_arg)) == 2L) ncol(p_arg) else length(p_arg)
        cols <- lapply(seq_len(K), function(k) nuts_col_k(p_arg, k, n))
        tot <- cols[[1L]]
        for (k in 2L:K) tot <- tot + cols[[k]]
        log_cols <- lapply(cols, function(pk) log(pk + 1e-300) - log(tot))
        all_lp <- do.call(c, log_cols)
        all_lp[seq_len(n) + (y_int - 1L) * n]
      }
    },
    ordered_logistic = {
      y_int <- as.integer(x)
      n <- length(y_int)
      eta <- nuts_bcast(args$eta, n)
      cuts <- args$cutpoints
      sc <- args$scale
      M <- if (length(dim(cuts)) == 2L) ncol(cuts) else length(cuts)
      c_cols <- lapply(seq_len(M), function(m) {
        cm <- nuts_col_k(cuts, m, n)
        if (!is.null(sc)) (cm - eta) / nuts_bcast(sc, n) else (cm - eta)
      })
      lp_cols <- vector("list", M + 1L)
      # k = 1: log plogis(a_1) = -logspace_add(0, -a_1)
      a1 <- c_cols[[1L]]
      lp_cols[[1L]] <- -nuts_logspace_add(0 * a1, -a1)
      if (M >= 2L) {
        for (k in 2L:M) {
          ak <- c_cols[[k]]
          bk <- c_cols[[k - 1L]]
          lp_cols[[k]] <- nuts_logspace_sub(ak, bk) -
            nuts_logspace_add(0 * ak, ak) - nuts_logspace_add(0 * bk, bk)
        }
      }
      # k = M + 1: log(1 - plogis(a_M)) = -logspace_add(0, a_M)
      aM <- c_cols[[M]]
      lp_cols[[M + 1L]] <- -nuts_logspace_add(0 * aM, aM)
      all_lp <- do.call(c, lp_cols)
      all_lp[seq_len(n) + (y_int - 1L) * n]
    },
    ordered_probit = {
      y_int <- as.integer(x)
      n <- length(y_int)
      eta <- nuts_bcast(args$eta, n)
      cuts <- args$cutpoints
      sc <- args$scale
      M <- if (length(dim(cuts)) == 2L) ncol(cuts) else length(cuts)
      c_cols <- lapply(seq_len(M), function(m) {
        cm <- nuts_col_k(cuts, m, n)
        if (!is.null(sc)) (cm - eta) / nuts_bcast(sc, n) else (cm - eta)
      })
      lp_cols <- vector("list", M + 1L)
      lp_cols[[1L]] <- nuts_pnorm(c_cols[[1L]], log.p = TRUE)
      if (M >= 2L) {
        for (k in 2L:M) {
          # Left-tail sign flip avoids catastrophic cancellation for large positive cutpoints
          lp_cols[[k]] <- nuts_log_diff_pnorm(c_cols[[k - 1L]], c_cols[[k]])
        }
      }
      lp_cols[[M + 1L]] <- nuts_pnorm(-c_cols[[M]], log.p = TRUE)
      all_lp <- do.call(c, lp_cols)
      all_lp[seq_len(n) + (y_int - 1L) * n]
    },
    partial_credit = {
      y_int <- as.integer(x)
      n <- length(y_int)
      eta <- nuts_bcast(args$eta, n)
      steps <- args$steps
      disc <- args$disc %||% 1
      M <- if (length(dim(steps)) == 2L) ncol(steps) else length(steps)
      disc_is_mat <- length(dim(disc)) == 2L || (length(disc) == M && M > 1L && length(disc) != n)
      z_cols <- vector("list", M + 1L)
      z_cols[[1L]] <- 0 * eta
      for (m in seq_len(M)) {
        sm <- nuts_col_k(steps, m, n)
        dm <- if (disc_is_mat) nuts_col_k(disc, m, n) else nuts_bcast(disc, n)
        z_cols[[m + 1L]] <- z_cols[[m]] + dm * (eta - sm)
      }
      lse <- z_cols[[1L]]
      for (k in 2L:(M + 1L)) lse <- nuts_logspace_add(lse, z_cols[[k]])
      all_z <- do.call(c, z_cols)
      all_z[seq_len(n) + (y_int - 1L) * n] - lse
    },
    dirichlet = {
      al <- args$alpha
      if (length(dim(x)) == 2L) {
        G <- nrow(x)
        K <- ncol(x)
        res <- nuts_alloc_like(rep(0, G), x)
        for (r in seq_len(G)) {
          al_r <- if (length(dim(al)) == 2L) al[r, ] else nuts_bcast(al, K)
          xr <- x[r, ]
          res[r] <- lgamma(sum(al_r)) - sum(lgamma(al_r)) + sum((al_r - 1) * log(xr))
        }
        res
      } else {
        K <- length(x)
        al <- nuts_bcast(al, K)
        lgamma(sum(al)) - sum(lgamma(al)) + sum((al - 1) * log(x))
      }
    },
    lkj_corr = {
      eta <- args$eta
      K <- nrow(x)
      log_det_R <- if (!is.null(extra$log_det)) extra$log_det else nuts_ad_logdet(x)
      # Exact LKJ normalizing constant (supports estimated eta as well as fixed eta)
      log_c <- 0
      for (j in seq_len(K - 1L)) {
        aj <- eta + (K - 1 - j) / 2
        log_c <- log_c - (K - j) * ((2 * aj - 1) * log(2) + 2 * lgamma(aj) - lgamma(2 * aj))
      }
      log_c + (eta - 1) * log_det_R
    },
    multi_normal = {
      mu <- args$mu
      K <- if (length(dim(x)) == 2L) ncol(x) else length(x)
      # Prefer exact log-space Cholesky factor when corr or cov came from lkj_corr / pd:
      # avoids RTMB::dmvnorm returning -Inf (lp__ = +Inf) if corr becomes numerically singular for |u| > 19.
      L_S <- NULL
      log_det_S <- NULL
      if (!is.null(args$sd) && !is.null(args$corr) && !is.null(extra$corr_L)) {
        sd_v <- nuts_bcast(args$sd, K)
        L_S <- sd_v * extra$corr_L
        log_det_S <- 2 * sum(log(sd_v)) + extra$corr_log_det
      } else if (!is.null(args$cov) && !is.null(extra$cov_L)) {
        L_S <- extra$cov_L
        log_det_S <- extra$cov_log_det
      }
      if (!is.null(L_S)) {
        if (length(dim(x)) == 2L) {
          xc <- if (length(dim(mu)) == 2L) t(x - mu) else t(x) - nuts_bcast(mu, K)
        } else {
          xc <- x - nuts_bcast(mu, K)
        }
        if (inherits(L_S, "advector") && !inherits(xc, "advector")) xc <- RTMB::AD(xc)
        Z <- solve(L_S, xc)
        quad <- if (length(dim(Z)) == 2L) {
          if (inherits(Z, "advector")) RTMB::colSums(Z * Z) else base::colSums(Z * Z)
        } else {
          sum(Z * Z)
        }
        -0.5 * (K * log(2 * pi) + log_det_S + quad)
      } else if (!is.null(args$prec)) {
        # Direct precision-matrix evaluation without inverting P = solve(prec):
        # log|P| = +prec_log_det (log-space exact), quad = ||L_P^T (x - mu)||^2 or (x - mu)^T P (x - mu).
        if (length(dim(x)) == 2L) {
          xc_t <- if (length(dim(mu)) == 2L) t(x - mu) else t(x) - nuts_bcast(mu, K)
        } else {
          xc_t <- x - nuts_bcast(mu, K)
        }
        if (!is.null(extra$prec_L)) {
          L_P <- extra$prec_L
          if (inherits(L_P, "advector") && !inherits(xc_t, "advector")) xc_t <- RTMB::AD(xc_t)
          Z <- t(L_P) %*% xc_t
          quad <- if (length(dim(x)) == 2L) {
            if (inherits(Z, "advector")) RTMB::colSums(Z * Z) else base::colSums(Z * Z)
          } else {
            sum(Z * Z)
          }
          log_det_P <- extra$prec_log_det
        } else {
          P <- args$prec
          if (inherits(P, "advector") && !inherits(xc_t, "advector")) xc_t <- RTMB::AD(xc_t)
          Px <- P %*% xc_t
          quad <- if (length(dim(x)) == 2L) {
            prod_x <- xc_t * Px
            if (inherits(prod_x, "advector")) RTMB::colSums(prod_x) else base::colSums(prod_x)
          } else {
            sum(xc_t * Px)
          }
          log_det_P <- nuts_ad_logdet(P)
        }
        -0.5 * (K * log(2 * pi) - log_det_P + quad)
      } else {
        if (!is.null(args$sd) && !is.null(args$corr)) {
          sd_v <- nuts_bcast(args$sd, K)
          Sigma <- tcrossprod(sd_v) * args$corr
        } else if (!is.null(args$cov)) {
          Sigma <- args$cov
        } else {
          stop("jaba.nuts: multi_normal() requires cov =, prec =, or both sd = and corr =", call. = FALSE)
        }
        if (length(dim(x)) == 2L) {
          if (length(dim(mu)) == 2L) {
            RTMB::dmvnorm(x - mu, rep(0, K), Sigma, log = TRUE)
          } else {
            RTMB::dmvnorm(x, nuts_bcast(mu, K), Sigma, log = TRUE)
          }
        } else {
          RTMB::dmvnorm(x, nuts_bcast(mu, K), Sigma, log = TRUE)
        }
      }
    },
    inv_wishart = {
      nu <- args$nu
      Psi <- args$Sigma
      K <- nrow(x)
      if (inherits(x, "advector") && !inherits(Psi, "advector")) Psi <- RTMB::AD(Psi)
      log_det_M <- if (!is.null(extra$log_det)) extra$log_det else nuts_ad_logdet(x)
      log_det_Psi <- nuts_ad_logdet(Psi)
      if (!is.null(extra$L)) {
        L <- extra$L
        A <- solve(L, Psi)
        B <- solve(L, t(A))
        tr_term <- sum(nuts_ad_diag(B))
      } else {
        tr_term <- sum(nuts_ad_diag(Psi %*% solve(x)))
      }
      lmgamma <- K * (K - 1) / 4 * log(pi) + sum(lgamma(nu / 2 + (1 - seq_len(K)) / 2))
      (nu / 2) * log_det_Psi - ((nu + K + 1) / 2) * log_det_M - 0.5 * tr_term - (nu * K / 2) * log(2) - lmgamma
    },
    wishart = {
      nu <- args$nu
      Sigma <- args$Sigma
      K <- nrow(x)
      if (inherits(x, "advector") && !inherits(Sigma, "advector")) Sigma <- RTMB::AD(Sigma)
      log_det_M <- if (!is.null(extra$log_det)) extra$log_det else nuts_ad_logdet(x)
      log_det_S <- nuts_ad_logdet(Sigma)
      tr_term <- if (!is.null(extra$L)) {
        L <- extra$L
        sum(L * solve(Sigma, L))
      } else {
        sum(nuts_ad_diag(solve(Sigma, x)))
      }
      lmgamma <- K * (K - 1) / 4 * log(pi) + sum(lgamma(nu / 2 + (1 - seq_len(K)) / 2))
      ((nu - K - 1) / 2) * log_det_M - 0.5 * tr_term - (nu * K / 2) * log(2) - (nu / 2) * log_det_S - lmgamma
    },
    loglik = {
      args$ll
    },
    ar1 = {
      rho <- args$rho
      sg <- args$sigma
      dx <- dim(x)
      if (!is.null(dx) && length(dx) > 2L) {
        stop("jaba.nuts: ar1() supports 1D or 2D (N x T) arrays only", call. = FALSE)
      }
      if (!is.null(dx) && length(dx) == 2L) {
        T_len <- dx[2L]
        lp <- RTMB::dnorm(x[, 1L], 0, sg / sqrt(1 - rho * rho), log = TRUE)
        if (T_len > 1L) {
          for (tt in 2L:T_len) {
            lp <- c(lp, RTMB::dnorm(x[, tt], rho * x[, tt - 1L], sg, log = TRUE))
          }
        }
        lp
      } else {
        T_len <- length(x)
        lp1 <- RTMB::dnorm(x[1L], 0, sg / sqrt(1 - rho * rho), log = TRUE)
        if (T_len > 1L) {
          lp_rest <- RTMB::dnorm(x[2L:T_len], rho * x[1L:(T_len - 1L)], sg, log = TRUE)
          c(lp1, lp_rest)
        } else {
          lp1
        }
      }
    },
    random_walk = {
      sg <- args$sigma
      sg0 <- args$init_sigma
      dx <- dim(x)
      if (!is.null(dx) && length(dx) > 2L) {
        stop("jaba.nuts: random_walk() supports 1D or 2D (N x T) arrays only", call. = FALSE)
      }
      if (!is.null(dx) && length(dx) == 2L) {
        T_len <- dx[2L]
        lp <- RTMB::dnorm(x[, 1L], 0, sg0, log = TRUE)
        if (T_len > 1L) {
          for (tt in 2L:T_len) {
            lp <- c(lp, RTMB::dnorm(x[, tt], x[, tt - 1L], sg, log = TRUE))
          }
        }
        lp
      } else {
        T_len <- length(x)
        lp1 <- RTMB::dnorm(x[1L], 0, sg0, log = TRUE)
        if (T_len > 1L) {
          lp_rest <- RTMB::dnorm(x[2L:T_len], x[1L:(T_len - 1L)], sg, log = TRUE)
          c(lp1, lp_rest)
        } else {
          lp1
        }
      }
    },
    stop(sprintf("jaba.nuts: unsupported distribution `%s()`", dist), call. = FALSE)
  )

  # Subtract truncation normalizing constant if lower/upper bounds are present
  if (!is.null(lower) || !is.null(upper)) {
    lp <- lp - nuts_trunc_logZ(dist, args, lower, upper)
  }
  lp
}
