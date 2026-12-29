# S3 methods strictly on `jaba_nuts_fit` (and `summary.jaba_nuts_fit`).
# NEVER registers methods on `jaba_graph_fit` — jaba.graph owns `*.jaba_graph_fit` and delegates via NextMethod().

#' Extract posterior draws from a `jaba_nuts_fit`
#'
#' @param x A fitted object from `fit(g, jaba.nuts::nuts(...))`.
#' @param include_random Logical; when `laplace = TRUE`, if `TRUE`, returns
#'   the combined outer and conditionally recovered random-effect draws
#'   (on the subsampled conditional worlds). Defaults to `FALSE` (all Stan
#'   draws of the sampled parameters).
#' @param ... Unused.
#' @return A numeric matrix with one row per posterior draw and one column per
#'   natural-scale parameter.
#' @export
draws <- function(x, ...) UseMethod("draws")

#' @rdname draws
#' @export
draws.jaba_nuts_fit <- function(x, include_random = FALSE, ...) {
  if (isTRUE(include_random) && isTRUE(x$laplace) && !is.null(x$random_draws) && !is.null(x$worlds_idx)) {
    return(cbind(x$draws[x$worlds_idx, , drop = FALSE], x$random_draws))
  }
  x$draws
}

#' Extract HMC/NUTS sampler diagnostics from a `jaba_nuts_fit`
#'
#' @param x A fitted object from `fit(g, jaba.nuts::nuts(...))`.
#' @param ... Unused.
#' @return A named list containing `divergent`, `max_treedepth_hits`, `ebfmi`,
#'   `mean_accept_stat`, `max_rhat`, `min_ess_bulk`, `min_ess_tail`, per-parameter
#'   `rhat`, `ess_bulk`, `ess_tail`, and timing metadata.
#' @export
nuts_diagnostics <- function(x, ...) UseMethod("nuts_diagnostics")

#' @rdname nuts_diagnostics
#' @export
nuts_diagnostics.jaba_nuts_fit <- function(x, ...) x$diagnostics

#' @export
print.jaba_nuts_fit <- function(x, digits = 4L, ...) {
  d <- x$diagnostics
  cat(sprintf(
    "jaba.nuts %s fit (%d chains x %d draws, warmup = %d, sample = %.2fs)\n",
    x$method, d$chains, d$draws_per_chain, d$warmup, d$sample_sec
  ))
  if (isTRUE(x$laplace) && length(x$random_vars) > 0L) {
    cat(sprintf("  Laplace-marginalized random effects: %s\n", paste(x$random_vars, collapse = ", ")))
  }
  if (length(x$disc_latents) > 0L) {
    cat(sprintf("  Summed-out discrete latents: %s\n", paste(x$disc_latents, collapse = ", ")))
  }
  if (!is.null(x$alignment) && isTRUE(x$alignment$n_swapped_draws > 0L)) {
    cat(sprintf("  Symmetry alignment: %s\n", x$alignment$summary))
  }
  cat(sprintf(
    "  Diagnostics: divergent = %d, max_treedepth = %d, max R-hat = %.4f, min bulk ESS = %.0f\n",
    d$divergent, d$max_treedepth_hits, d$max_rhat, d$min_ess_bulk
  ))
  tab <- x$summary
  print(utils::head(tab, 20L), digits = digits, row.names = FALSE)
  if (nrow(tab) > 20L) {
    cat(sprintf("... (%d more parameters; use summary() or draws() to inspect all)\n", nrow(tab) - 20L))
  }
  invisible(x)
}

#' @export
summary.jaba_nuts_fit <- function(object, ...) {
  structure(
    list(
      method = object$method,
      laplace = object$laplace,
      random_vars = object$random_vars,
      table = object$summary,
      diagnostics = object$diagnostics
    ),
    class = "summary.jaba_nuts_fit"
  )
}

#' @export
print.summary.jaba_nuts_fit <- function(x, digits = 4L, ...) {
  d <- x$diagnostics
  cat(sprintf(
    "Summary of jaba.nuts %s fit (%d chains x %d draws, sample = %.2fs)\n",
    x$method, d$chains, d$draws_per_chain, d$sample_sec
  ))
  cat(sprintf(
    "  Divergent transitions: %d | Max treedepth hits: %d | Max R-hat: %.4f | Min bulk ESS: %.0f\n",
    d$divergent, d$max_treedepth_hits, d$max_rhat, d$min_ess_bulk
  ))
  print(x$table, digits = digits, row.names = FALSE)
  invisible(x)
}

#' @export
coef.jaba_nuts_fit <- function(object, ...) object$estimate

#' @export
vcov.jaba_nuts_fit <- function(object, ...) object$vcov

#' @export
confint.jaba_nuts_fit <- function(object, parm, level = 0.95, ...) {
  if (!is.numeric(level) || length(level) != 1L || !isTRUE(level > 0 && level < 1)) {
    stop("confint(): `level` must be a single number strictly between 0 and 1", call. = FALSE)
  }
  a <- (1 - level) / 2
  probs <- c(a, 1 - a)
  dr <- object$draws
  if (ncol(dr) == 0L) {
    ci <- matrix(numeric(0), 0L, 2L)
    colnames(ci) <- sprintf("%.1f %%", 100 * probs)
    return(ci)
  }
  ci <- t(apply(dr, 2L, stats::quantile, probs = probs, names = FALSE, na.rm = TRUE))
  rownames(ci) <- colnames(dr)
  colnames(ci) <- sprintf("%.1f %%", 100 * probs)
  if (!missing(parm)) {
    if (is.character(parm)) {
      idx <- unlist(lapply(parm, function(v) {
        hit <- which(rownames(ci) == v | startsWith(rownames(ci), paste0(v, "[")))
        if (length(hit) == 0L) stop(sprintf("confint(): parameter `%s` not found", v), call. = FALSE)
        hit
      }))
      ci <- ci[idx, , drop = FALSE]
    } else {
      ci <- ci[parm, , drop = FALSE]
    }
  }
  ci
}

#' @exportS3Method jaba.graph::smooth_curve
smooth_curve.jaba_nuts_fit <- function(fit, basis, slope = "slope", w = "w", at = NULL, level = 0.95, ...) {
  jaba.graph::smooth_curve(fit$draws, basis, slope = slope, w = w, at = at, level = level)
}

# Reconstruct named list of natural-scale parameter arrays from a flat draw vector
nuts_flat_to_list <- function(vec, par_shapes = NULL, fixed_only_vals = NULL) {
  out <- list()
  nms <- names(vec)
  base_nms <- sub("\\[.*$", "", nms)
  for (v in unique(base_nms)) {
    ix <- which(base_nms == v)
    vals <- unname(as.numeric(vec[ix]))
    shp <- par_shapes[[v]]
    if (!is.null(shp) && length(shp) >= 2L && prod(shp) == length(vals)) {
      dim(vals) <- shp
    }
    out[[v]] <- vals
  }
  if (!is.null(fixed_only_vals)) {
    for (v in names(fixed_only_vals)) {
      if (!v %in% names(out)) out[[v]] <- fixed_only_vals[[v]]
    }
  }
  out
}

#' @exportS3Method jaba.graph::fit_worlds
fit_worlds.jaba_nuts_fit <- function(f) {
  if (isTRUE(f$laplace) && !is.null(f$random_draws) && !is.null(f$worlds_idx)) {
    comb <- cbind(f$draws[f$worlds_idx, , drop = FALSE], f$random_draws)
    worlds <- lapply(seq_len(nrow(comb)), function(i) {
      nuts_flat_to_list(comb[i, ], f$par_shapes, f$fixed_only_vals)
    })
    return(list(n = length(worlds), weight = NULL, values = function(i) worlds[[i]]))
  }
  n_tot <- nrow(f$draws)
  keep <- unique(as.integer(round(seq(1, n_tot, length.out = min(400L, n_tot)))))
  worlds <- lapply(keep, function(i) {
    nuts_flat_to_list(f$draws[i, ], f$par_shapes, f$fixed_only_vals)
  })
  list(n = length(worlds), weight = NULL, values = function(i) worlds[[i]])
}

#' @exportS3Method jaba.graph::fit_values
fit_values.jaba_nuts_fit <- function(f, n = 1) {
  n <- as.integer(n)
  if (isTRUE(f$laplace) && !is.null(f$random_draws) && !is.null(f$worlds_idx)) {
    comb <- cbind(f$draws[f$worlds_idx, , drop = FALSE], f$random_draws)
    idx <- sample.int(nrow(comb), n, replace = n > nrow(comb))
    return(lapply(idx, function(i) nuts_flat_to_list(comb[i, ], f$par_shapes, f$fixed_only_vals)))
  }
  idx <- sample.int(nrow(f$draws), n, replace = n > nrow(f$draws))
  lapply(idx, function(i) nuts_flat_to_list(f$draws[i, ], f$par_shapes, f$fixed_only_vals))
}

#' @exportS3Method jaba.graph::fit_scores
fit_scores.jaba_nuts_fit <- function(f, v) {
  if (!is.null(f$random_summary) && v %in% names(f$random_summary)) {
    sm <- f$random_summary[[v]]
    return(data.frame(mean = sm$mean, sd = sm$sd))
  }
  NULL
}
