# Unconstrained <-> Natural parameter bijections with exact AD-safe log-Jacobians

# Allocate vector initialized from vals matching the AD/numeric type of `like`
nuts_alloc_like <- function(vals, like) {
  if (inherits(like, "advector")) RTMB::AD(as.numeric(vals)) else as.numeric(vals)
}

# Build a parameter transform specification for a single continuous stochastic node.
# Every transform maps unconstrained u (length u_len) -> list(x, log_jac, extra)
# in a 100% AD-safe manner (also works on plain numeric vectors for draw post-processing).
nuts_build_transform <- function(name, dims, dist, lower = NULL, upper = NULL,
                                 ordered_axis = NULL, fix_vals = NULL) {
  dims <- as.integer(dims)
  n_elem <- as.integer(prod(dims))
  nat_names <- nuts_elem_names(name, dims)

  # Handle fix() mask
  has_fix <- !is.null(fix_vals)
  if (has_fix) {
    fix_vec <- as.numeric(fix_vals)
    if (length(fix_vec) == 1L) fix_vec <- rep(fix_vec, n_elem)
    if (length(fix_vec) != n_elem) {
      stop(sprintf("jaba.nuts: fix() for `%s` has length %d, expected %d", name, length(fix_vec), n_elem),
           call. = FALSE)
    }
    free_mask <- is.na(fix_vec)
    free_idx <- which(free_mask)
  } else {
    fix_vec <- rep(NA_real_, n_elem)
    free_mask <- rep(TRUE, n_elem)
    free_idx <- seq_len(n_elem)
  }

  # ---- 1. LKJ correlation matrix (K x K) via log-space CPC stick-breaking ----
  if (identical(dist, "lkj_corr")) {
    K <- if (length(dims) == 2L && dims[1L] == dims[2L]) dims[1L] else as.integer(prod(dims))
    if (K < 2L) stop(sprintf("jaba.nuts: lkj_corr `%s` requires K >= 2 (got %d)", name, K), call. = FALSE)
    dims <- c(K, K)
    nat_names <- nuts_elem_names(name, dims)
    n_u <- as.integer(K * (K - 1L) / 2L)

    if (has_fix && !any(free_mask)) {
      R_fix <- matrix(fix_vec, K, K)
      L_fix <- t(chol(R_fix))
      return(list(
        name = name, kind = "fixed", dims = dims, nat_names = nat_names, u_len = 0L,
        backward = function(u) list(x = R_fix, log_jac = 0, extra = list(L = L_fix, log_det = 2 * sum(log(diag(L_fix))))),
        forward = function(x) numeric(0)
      ))
    }
    if (has_fix && any(!free_mask)) {
      stop(sprintf("jaba.nuts: partial fix() on `%s` (%s) is not supported", name, dist), call. = FALSE)
    }

    backward <- function(u) {
      `[<-` <- RTMB::ADoverload("[<-")
      c <- RTMB::ADoverload("c")
      `diag<-` <- RTMB::ADoverload("diag<-")
      is_ad <- inherits(u, "advector")

      L <- if (is_ad) RTMB::matrix(RTMB::AD(0), K, K) else matrix(0, K, K)
      L[1L, 1L] <- 1
      log_jac <- if (is_ad) RTMB::AD(0) else 0
      sum_log_diag <- if (is_ad) RTMB::AD(0) else 0
      idx <- 0L

      for (i in 2L:K) {
        log_rem <- if (is_ad) RTMB::AD(0) else 0
        for (j in seq_len(i - 1L)) {
          idx <- idx + 1L
          u_ij <- u[idx]
          # Log-space sech^2(u) = -2 * log(cosh(u)) = -2 * (logspace_add(u, -u) - log(2))
          # Completely free of underflow/overflow even for |u| > 20
          log_sech2 <- -2 * (nuts_logspace_add(u_ij, -u_ij) - log(2))
          z_ij <- tanh(u_ij)
          L[i, j] <- z_ij * exp(0.5 * log_rem)
          # Jacobian of u_ij -> z_ij -> L[i, j]
          log_jac <- log_jac + log_sech2 + 0.5 * log_rem
          log_rem <- log_rem + log_sech2
        }
        log_L_ii <- 0.5 * log_rem
        L[i, i] <- exp(log_L_ii)
        sum_log_diag <- sum_log_diag + log_L_ii
        # Jacobian of L -> R = L L^T has factor L[i, i]^(K - i)
        if (K > i) {
          log_jac <- log_jac + (K - i) * log_L_ii
        }
      }
      R <- L %*% t(L)
      list(x = R, log_jac = log_jac, extra = list(L = L, log_det = 2 * sum_log_diag))
    }

    forward <- function(x) {
      R <- matrix(as.numeric(x), K, K)
      L <- t(chol(R))
      u <- numeric(n_u)
      idx <- 0L
      for (i in 2L:K) {
        rem <- 1
        for (j in seq_len(i - 1L)) {
          idx <- idx + 1L
          z <- max(min(L[i, j] / sqrt(max(rem, 1e-15)), 1 - 1e-7), -1 + 1e-7)
          u[idx] <- atanh(z)
          rem <- rem * (1 - z * z)
        }
      }
      u
    }

    return(list(name = name, kind = "lkj_corr", dims = dims, nat_names = nat_names,
                u_len = n_u, backward = backward, forward = forward))
  }

  # ---- 2. SPD matrix (wishart / inv_wishart) via log-Cholesky ----
  if (dist %in% c("wishart", "inv_wishart")) {
    K <- if (length(dims) == 2L && dims[1L] == dims[2L]) dims[1L] else as.integer(round(sqrt(n_elem)))
    dims <- c(K, K)
    nat_names <- nuts_elem_names(name, dims)
    lt_idx <- which(lower.tri(diag(K), diag = TRUE))
    dg_pos <- which(lt_idx %in% ((seq_len(K) - 1L) * (K + 1L) + 1L))
    n_u <- length(lt_idx)

    if (has_fix && !any(free_mask)) {
      M_fix <- matrix(fix_vec, K, K)
      L_fix <- t(chol(M_fix))
      return(list(
        name = name, kind = "fixed", dims = dims, nat_names = nat_names, u_len = 0L,
        backward = function(u) list(x = M_fix, log_jac = 0, extra = list(L = L_fix, log_det = 2 * sum(log(diag(L_fix))))),
        forward = function(x) numeric(0)
      ))
    }
    if (has_fix && any(!free_mask)) {
      stop(sprintf("jaba.nuts: partial fix() on `%s` (%s) is not supported", name, dist), call. = FALSE)
    }

    backward <- function(u) {
      `[<-` <- RTMB::ADoverload("[<-")
      c <- RTMB::ADoverload("c")
      `diag<-` <- RTMB::ADoverload("diag<-")
      is_ad <- inherits(u, "advector")

      log_d <- u[dg_pos]
      # Exact Stan covariance-matrix log-Cholesky Jacobian
      log_jac <- K * log(2) + sum((K - seq_len(K) + 2) * log_d)
      lt <- u
      lt[dg_pos] <- exp(log_d)
      L <- if (is_ad) RTMB::matrix(RTMB::AD(0), K, K) else matrix(0, K, K)
      L[lt_idx] <- lt
      M <- L %*% t(L)
      list(x = M, log_jac = log_jac, extra = list(L = L, log_det = 2 * sum(log_d)))
    }

    forward <- function(x) {
      M <- matrix(as.numeric(x), K, K)
      L <- t(chol(M))
      u <- L[lt_idx]
      u[dg_pos] <- log(pmax(u[dg_pos], 1e-8))
      u
    }

    return(list(name = name, kind = "pd", dims = dims, nat_names = nat_names,
                u_len = n_u, backward = backward, forward = forward))
  }

  # ---- 3. Simplex (dirichlet: single K-vector or G x K matrix of simplex rows) ----
  if (identical(dist, "dirichlet")) {
    if (length(dims) == 1L) {
      K <- dims[1L]
      blocks <- list(seq_len(K))
    } else if (length(dims) == 2L) {
      G <- dims[1L]
      K <- dims[2L]
      blocks <- lapply(seq_len(G), function(r) as.integer(r + (seq_len(K) - 1L) * G))
    } else {
      stop(sprintf("jaba.nuts: dirichlet `%s` supports 1D or 2D shapes (got %dD)", name, length(dims)), call. = FALSE)
    }
    if (has_fix && !any(free_mask)) {
      x_fix <- fix_vec
      if (length(dims) > 1L) dim(x_fix) <- dims
      return(list(
        name = name, kind = "fixed", dims = dims, nat_names = nat_names, u_len = 0L,
        backward = function(u) list(x = x_fix, log_jac = 0, extra = list()),
        forward = function(x) numeric(0)
      ))
    }
    if (has_fix && any(!free_mask)) {
      stop(sprintf("jaba.nuts: partial fix() on `%s` (%s) is not supported", name, dist), call. = FALSE)
    }
    n_u <- as.integer(length(blocks) * (K - 1L))

    backward <- function(u) {
      `[<-` <- RTMB::ADoverload("[<-")
      c <- RTMB::ADoverload("c")
      is_ad <- inherits(u, "advector")

      x <- nuts_alloc_like(rep(0, n_elem), u)
      log_jac <- if (is_ad) RTMB::AD(0) else 0
      off <- 0L
      for (pos in blocks) {
        u_b <- u[off + seq_len(K - 1L)]
        v <- c(u_b, 0)
        lse <- v[1L]
        for (k in 2L:K) lse <- nuts_logspace_add(lse, v[k])
        log_p <- v - lse
        p <- exp(log_p)
        x[pos] <- p
        log_jac <- log_jac + sum(log_p)
        off <- off + (K - 1L)
      }
      if (length(dims) > 1L) x <- RTMB::matrix(x, dims[1L], dims[2L])
      list(x = x, log_jac = log_jac, extra = list())
    }

    forward <- function(x) {
      xv <- as.numeric(x)
      unlist(lapply(blocks, function(pos) {
        p <- pmax(xv[pos], 1e-8)
        p <- p / sum(p)
        log(p[-K] / p[K])
      }), use.names = FALSE)
    }

    return(list(name = name, kind = "simplex", dims = dims, nat_names = nat_names,
                u_len = n_u, backward = backward, forward = forward))
  }

  # ---- Determine intrinsic + truncation support bounds (lo, hi) ----
  lo_base <- if (dist %in% nuts_positive_dists) 0 else if (dist %in% nuts_unit_dists) 0 else -Inf
  hi_base <- if (dist %in% nuts_unit_dists) 1 else Inf

  lo_vec <- rep(lo_base, n_elem)
  hi_vec <- rep(hi_base, n_elem)
  if (!is.null(lower)) {
    lv <- rep_len(as.numeric(lower), n_elem)
    lo_vec <- pmax(lo_vec, lv)
  }
  if (!is.null(upper)) {
    uv <- rep_len(as.numeric(upper), n_elem)
    hi_vec <- pmin(hi_vec, uv)
  }

  # ---- 4. Ordered vector/matrix (e.g. ordered_logistic / ordered_probit cutpoints) ----
  if (!is.null(ordered_axis)) {
    if (has_fix && !any(free_mask)) {
      x_fix <- fix_vec
      if (length(dims) > 1L) dim(x_fix) <- dims
      return(list(
        name = name, kind = "fixed", dims = dims, nat_names = nat_names, u_len = 0L,
        backward = function(u) list(x = x_fix, log_jac = 0, extra = list()),
        forward = function(x) numeric(0)
      ))
    }
    if (has_fix && any(!free_mask)) {
      stop(sprintf("jaba.nuts: partial fix() combined with ordered() on `%s` is not supported", name),
           call. = FALSE)
    }
    if (any(is.finite(hi_vec))) {
      stop(sprintf("jaba.nuts: ordered() with a finite upper bound on `%s` (%s) is not supported", name, dist),
           call. = FALSE)
    }
    ax <- if (identical(ordered_axis, "default")) NULL else as.integer(ordered_axis)
    blocks <- jaba.graph::ordered_blocks(dims, axis = ax)
    lo_scalar <- lo_vec[1L]
    has_lo <- is.finite(lo_scalar)
    n_u <- n_elem

    backward <- function(u) {
      `[<-` <- RTMB::ADoverload("[<-")
      c <- RTMB::ADoverload("c")
      is_ad <- inherits(u, "advector")

      x <- nuts_alloc_like(rep(0, n_elem), u)
      log_jac <- if (is_ad) RTMB::AD(0) else 0
      off <- 0L
      for (pos in blocks) {
        m <- length(pos)
        u_b <- u[off + seq_len(m)]
        if (has_lo) {
          cur <- lo_scalar + exp(u_b[1L])
          log_jac <- log_jac + u_b[1L]
        } else {
          cur <- u_b[1L]
        }
        x[pos[1L]] <- cur
        if (m > 1L) {
          for (k in 2L:m) {
            tk <- u_b[k]
            cur <- cur + exp(tk)
            x[pos[k]] <- cur
            log_jac <- log_jac + tk
          }
        }
        off <- off + m
      }
      if (length(dims) == 2L) {
        x <- if (is_ad) RTMB::matrix(x, dims[1L], dims[2L]) else matrix(x, dims[1L], dims[2L])
      } else if (length(dims) > 2L) {
        dim(x) <- dims
      }
      list(x = x, log_jac = log_jac, extra = list())
    }

    forward <- function(x) {
      xv <- as.numeric(x)
      unlist(lapply(blocks, function(pos) {
        vals <- xv[pos]
        first_u <- if (has_lo) log(pmax(vals[1L] - lo_scalar, 1e-6)) else vals[1L]
        if (length(vals) == 1L) first_u else c(first_u, log(pmax(diff(vals), 1e-6)))
      }), use.names = FALSE)
    }

    return(list(name = name, kind = "ordered", dims = dims, nat_names = nat_names,
                u_len = n_u, backward = backward, forward = forward))
  }

  # ---- 5. Elementwise transforms (identity / log / logit / general bounds, with optional fix) ----
  if (length(free_idx) == 0L) {
    x_fix <- fix_vec
    if (length(dims) > 1L) dim(x_fix) <- dims
    return(list(
      name = name, kind = "fixed", dims = dims, nat_names = nat_names, u_len = 0L,
      backward = function(u) list(x = x_fix, log_jac = 0, extra = list()),
      forward = function(x) numeric(0)
    ))
  }

  lo_f <- lo_vec[free_idx]
  hi_f <- hi_vec[free_idx]
  fin_lo <- is.finite(lo_f)
  fin_hi <- is.finite(hi_f)
  n_u <- length(free_idx)

  all_unbounded <- all(!fin_lo & !fin_hi)
  all_pos <- all(fin_lo & !fin_hi & lo_f == 0)
  all_unit <- all(fin_lo & fin_hi & lo_f == 0 & hi_f == 1)

  kind <- if (all_unbounded) "identity" else if (all_pos) "log" else if (all_unit) "logit" else "bounds"

  reshape_x <- function(x, is_ad) {
    if (length(dims) == 2L) {
      if (is_ad) RTMB::matrix(x, dims[1L], dims[2L]) else matrix(x, dims[1L], dims[2L])
    } else if (length(dims) > 2L) {
      dim(x) <- dims
      x
    } else {
      x
    }
  }

  backward <- function(u) {
    `[<-` <- RTMB::ADoverload("[<-")
    c <- RTMB::ADoverload("c")
    is_ad <- inherits(u, "advector")

    if (kind == "identity") {
      val <- u
      log_jac <- if (is_ad) RTMB::AD(0) else 0
    } else if (kind == "log") {
      val <- exp(u)
      log_jac <- sum(u)
    } else if (kind == "logit") {
      val <- nuts_plogis(u)
      log_jac <- sum(-nuts_logspace_add(0 * u, -u) - nuts_logspace_add(0 * u, u))
    } else {
      val <- nuts_alloc_like(rep(0, n_u), u)
      log_jac <- if (is_ad) RTMB::AD(0) else 0
      both <- which(fin_lo & fin_hi)
      lo_only <- which(fin_lo & !fin_hi)
      hi_only <- which(!fin_lo & fin_hi)
      neither <- which(!fin_lo & !fin_hi)
      if (length(both) > 0L) {
        ub <- u[both]
        w <- hi_f[both] - lo_f[both]
        val[both] <- lo_f[both] + w * nuts_plogis(ub)
        log_jac <- log_jac + sum(log(w) - nuts_logspace_add(0 * ub, -ub) - nuts_logspace_add(0 * ub, ub))
      }
      if (length(lo_only) > 0L) {
        ul <- u[lo_only]
        val[lo_only] <- lo_f[lo_only] + exp(ul)
        log_jac <- log_jac + sum(ul)
      }
      if (length(hi_only) > 0L) {
        uh <- u[hi_only]
        val[hi_only] <- hi_f[hi_only] - exp(uh)
        log_jac <- log_jac + sum(uh)
      }
      if (length(neither) > 0L) {
        val[neither] <- u[neither]
      }
    }

    if (has_fix) {
      x <- nuts_alloc_like(ifelse(free_mask, 0, fix_vec), u)
      x[free_idx] <- val
    } else {
      x <- val
    }
    list(x = reshape_x(x, is_ad), log_jac = log_jac, extra = list())
  }

  forward <- function(x) {
    xv <- as.numeric(x)[free_idx]
    if (kind == "identity") return(xv)
    if (kind == "log") return(log(pmax(xv, 1e-8)))
    if (kind == "logit") return(stats::qlogis(pmin(pmax(xv, 1e-8), 1 - 1e-8)))
    u <- xv
    both <- which(fin_lo & fin_hi)
    lo_only <- which(fin_lo & !fin_hi)
    hi_only <- which(!fin_lo & fin_hi)
    if (length(both) > 0L) {
      pr <- (xv[both] - lo_f[both]) / (hi_f[both] - lo_f[both])
      u[both] <- stats::qlogis(pmin(pmax(pr, 1e-8), 1 - 1e-8))
    }
    if (length(lo_only) > 0L) u[lo_only] <- log(pmax(xv[lo_only] - lo_f[lo_only], 1e-8))
    if (length(hi_only) > 0L) u[hi_only] <- log(pmax(hi_f[hi_only] - xv[hi_only], 1e-8))
    u
  }

  list(
    name = name, kind = kind, dims = dims, nat_names = nat_names,
    free_idx = free_idx, free_mask = free_mask, has_fix = has_fix,
    u_len = n_u, backward = backward, forward = forward
  )
}
