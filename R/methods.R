# Methods of `jaba_nuts_fit`. jaba.graph has those of `jaba_graph_fit` and hands on to these with NextMethod()

#' Posterior draws
#'
#' @param x A fit from `fit(g, nuts())`.
#' @param ... Not used.
#' @return A matrix with one row per draw, chain after chain, and one column per parameter on its natural scale.
#' @export
draws <- function(x, ...) UseMethod("draws")

#' @rdname draws
#' @export
draws.jaba_nuts_fit <- function(x, ...) x$draws

#' Diagnostics of the sampler
#'
#' @param x A fit from `fit(g, nuts())`.
#' @param ... Not used.
#' @return A list with `divergent`, `max_treedepth_hits`, `ebfmi`, `mean_accept_stat`, `max_rhat`, `min_ess_bulk`,
#'   `min_ess_tail`, the vectors `rhat`, `ess_bulk` and `ess_tail` with one value per parameter, and the times and settings.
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
vcov.jaba_nuts_fit <- function(object, ...) stats::cov(object$draws)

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

# One draw as a named list of arrays
nuts_flat_to_list <- function(x, shapes, constants) {
  part <- split(unname(x), factor(rep(names(shapes), vapply(shapes, prod, 1)), names(shapes)))
  c(Map(function(v, n) if (length(n) > 1L) array(v, n) else v, part, shapes), constants)
}

# 400 draws are enough for predictions, and each one is a pass through the whole model
#' @exportS3Method jaba.graph::fit_worlds
fit_worlds.jaba_nuts_fit <- function(f) {
  keep <- unique(round(seq(1, nrow(f$draws), length.out = min(400L, nrow(f$draws)))))
  list(n = length(keep), weight = NULL, values = function(i) nuts_flat_to_list(f$draws[keep[i], ], f$par_shapes, f$fixed_only_vals))
}

#' @exportS3Method jaba.graph::fit_values
fit_values.jaba_nuts_fit <- function(f, n = 1) {
  lapply(sample.int(nrow(f$draws), n, replace = n > nrow(f$draws)),
    function(i) nuts_flat_to_list(f$draws[i, ], f$par_shapes, f$fixed_only_vals))
}

#' @exportS3Method jaba.graph::fit_layers
fit_layers.jaba_nuts_fit <- function(f) {
  drawn <- setdiff(names(f$par_shapes), f$disc_latents)
  data.frame(var = c(drawn, f$disc_latents), layer = NA_character_,
    how = rep(c("drawn: NUTS, all together", "summed out"), c(length(drawn), length(f$disc_latents))))
}
