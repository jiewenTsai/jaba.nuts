#' Sample the posterior of a `jaba` graph with Stan
#'
#' `fit(g, nuts())` writes the graph as a Stan program ([stan_code()] shows it), compiles it with CmdStan and draws from the
#' posterior of all continuous unknowns with the No-U-Turn sampler. Discrete unknowns must be in
#' [jaba.graph::integrate_out()] and are summed out exactly.
#'
#' A program is compiled once and kept for later sessions; the sizes of the data are data of the program, so new data for the
#' same model do not compile again. The programs are in the user cache of the package (`tools::R_user_dir()`), or in the
#' directory of the cmdstanr option `cmdstanr_write_stan_file_dir`.
#'
#' For stable means and intervals, 400 effective draws are enough (Vehtari et al., 2021). When the worst parameter has fewer
#' (bulk or tail), a message gives the number and a value of `draws` that should be enough.
#'
#' @param draws Number of draws of each chain, after the warmup.
#' @param warmup Number of warmup iterations of each chain.
#' @param chains Number of chains.
#' @param seed Seed of the sampler.
#' @param init Starting values: `NULL` for random values, or a named list with values of some or all parameters on their
#'   natural scale, or one such list for each chain.
#' @param adapt_delta Target acceptance rate. A value nearer to 1 takes smaller steps and removes divergent transitions.
#' @param max_treedepth Largest depth of the tree of one draw.
#' @param num_threads Number of chains that run at the same time. The default is the option `mc.cores`, or all cores up to
#'   `chains`.
#' @param refresh Print the progress every `refresh` iterations; 0 prints nothing.
#' @param align If `TRUE`, draws of different chains are brought to the same order of the classes, the same signs and the
#'   same rotation, with [jaba.graph::align_draws()].
#' @param ... Not used; an unknown argument stops.
#' @return A method for [jaba.graph::fit()].
#' @examples
#' \dontrun{
#' library(jaba.graph)
#' m <- jaba_model({
#'   b ~ normal(0, 2, dim = J)
#'   theta ~ normal(0, 1, dim = N)
#'   y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
#' })
#' g <- jaba_graph(m, dat)
#' cat(stan_code(g))
#' f <- fit(g, nuts())
#' summary(f)
#' }
#' @export
nuts <- function(draws = 500, warmup = 500, chains = 4, seed = 1, init = NULL, adapt_delta = 0.8, max_treedepth = 10,
                 num_threads = getOption("mc.cores", min(chains, parallel::detectCores())), refresh = 0, align = TRUE, ...) {
  # jaba.graph::graph_method_dots() knows the former names that the packages share
  old <- c(cores = "use `num_threads`", control = "give `adapt_delta` and `max_treedepth` directly",
    laplace = "all continuous unknowns are drawn; for a Laplace approximation use another method",
    random = "all continuous unknowns are drawn; for a Laplace approximation use another method")
  hit <- intersect(names(list(...)), names(old))
  if (length(hit) > 0L) halt_nuts("there is no argument `%s`; %s", hit[1L], old[[hit[1L]]])
  jaba.graph::graph_method_dots("nuts", ...)
  counts <- list(draws = draws, warmup = warmup, chains = chains, num_threads = num_threads, max_treedepth = max_treedepth)
  for (nm in names(counts)) {
    x <- counts[[nm]]
    if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 1 || x != round(x)) halt_nuts("`%s` must be a positive integer", nm)
  }
  if (!is.null(init)) {
    if (!is.list(init) || length(init) == 0L) halt_nuts("`init` must be a named list of starting values, or one list for each chain")
    if (is.null(names(init)) && length(init) != chains) halt_nuts("`init` has %d lists for %d chains", length(init), chains)
  }
  others <- list(seed = seed, init = init, adapt_delta = adapt_delta, refresh = refresh, align = isTRUE(align))
  jaba.graph::graph_method("nuts", args = c(counts, others),
    capabilities = list(mode = "mcmc", supports_actions = c("integrate_out", "condition_out"), supports_crossed_mixed = TRUE,
      supports_fix_integrated = TRUE, has_marginal_lik = FALSE))
}

#' The Stan program of a graph
#'
#' @param g A graph from [jaba.graph::jaba_graph()], after [jaba.graph::integrate_out()] of the discrete unknowns.
#' @return The program as one string, with its data as the attribute `"data"`. Print it with `cat()`; write it to a file with
#'   `writeLines()` to change it and run it with cmdstanr.
#' @export
stan_code <- function(g) {
  s <- stan_program(g)
  # `|> latent()` in the model only says what the variable is; integrate_out() asks for something that NUTS does not do
  asked <- unlist(lapply(Filter(\(a) a$do == "integrate_out", g$actions), `[[`, "vars"))
  drawn <- intersect(names(s$pars), asked)
  if (length(drawn) > 0L) halt("`%s` is integrated out in the graph, but NUTS draws it. Take that back with undo(g, %s)", drawn[1L], drawn[1L])
  structure(s$code, data = s$data)
}

# Compiled once for each text and each version of CmdStan
stan_model <- function(code) {
  root <- getOption("cmdstanr_write_stan_file_dir", tools::R_user_dir("jaba.nuts", "cache"))
  dir <- file.path(root, paste0("cmdstan-", cmdstanr::cmdstan_version()))
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  cmdstanr::cmdstan_model(cmdstanr::write_stan_file(code, dir = dir), quiet = TRUE)
}

#' @exportS3Method jaba.graph::fit_graph
fit_graph.jaba_method_nuts <- function(method, g) {
  a <- method$args
  s <- stan_program(g)
  init <- if (!is.null(a$init)) lapply(if (is.null(names(a$init))) a$init else rep(list(a$init), a$chains), s$to_stan)
  t0 <- proc.time()[["elapsed"]]
  model <- stan_model(s$code)
  t1 <- proc.time()[["elapsed"]]
  say <- a$refresh > 0
  sample <- function() {
    model$sample(data = s$data, seed = a$seed, init = init, chains = a$chains, parallel_chains = min(a$num_threads, a$chains),
      iter_warmup = a$warmup, iter_sampling = a$draws, adapt_delta = a$adapt_delta, max_treedepth = a$max_treedepth,
      refresh = a$refresh, show_messages = say, show_exceptions = say, diagnostics = NULL)
  }
  # quiet: a failure is reported below, and `init` may leave some parameters to Stan
  hush <- function(x) utils::capture.output(utils::capture.output(x, type = "message"))
  if (say) stanfit <- sample() else hush(stanfit <- suppressWarnings(sample()))
  failed <- which(stanfit$return_codes() != 0)
  if (length(failed) > 0L) {
    said <- grep("^(Exception|Error|Initialization|Gradient|Stan)|^ .*(rror|rejected)", unlist(stanfit$output()[failed]), value = TRUE)
    said <- paste(utils::tail(unique(said), 8L), collapse = "\n  ")
    halt_nuts("%d of %d chains stopped. Stan says:\n  %s", length(failed), a$chains, said)
  }
  t2 <- proc.time()[["elapsed"]]

  # every element under the name that jaba.graph gives it, in the order of an R array
  names_in <- function(sep, id) {
    unlist(lapply(names(s$pars), function(v) elem_names(if (id) s$ids[[v]] else v, s$pars[[v]], sep)))
  }
  draws <- stanfit$draws(c("lp__", unname(s$ids)))
  lp <- as.vector(draws[, , "lp__"])
  at <- match(names_in(",", TRUE), posterior::variables(draws))
  # Stan writes x[1] for a vector of length one
  one <- is.na(at)
  at[one] <- match(paste0(names_in(",", TRUE)[one], "[1]"), posterior::variables(draws))
  draws <- matrix(as.numeric(draws[, , at]), ncol = length(at), dimnames = list(NULL, names_in(", ", FALSE)))
  align_info <- NULL
  if (a$align) {
    draws <- jaba.graph::align_draws(g, draws, chains = a$chains, log_post = lp)
    align_info <- attr(draws, "alignment")
    attr(draws, "alignment") <- NULL
  }
  arr <- array(draws, c(a$draws, a$chains, ncol(draws)), list(NULL, NULL, colnames(draws)))
  # constants, such as the diagonal of a correlation matrix, have none of these
  quick <- function(f) {
    vapply(seq_len(ncol(draws)), function(j) suppressWarnings(as.numeric(f(matrix(arr[, , j], ncol = a$chains)))), 1)
  }
  table <- data.frame(par = colnames(draws), mean = colMeans(draws), sd = apply(draws, 2L, stats::sd),
    t(apply(draws, 2L, stats::quantile, probs = c(0.025, 0.5, 0.975), names = FALSE)),
    rhat = quick(posterior::rhat), ess_bulk = quick(posterior::ess_bulk), ess_tail = quick(posterior::ess_tail), row.names = NULL)
  names(table)[4:6] <- c("q025", "q500", "q975")

  worst <- function(x, f) if (all(is.na(x))) NA_real_ else f(x, na.rm = TRUE)
  by_par <- function(x) stats::setNames(table[[x]], table$par)
  hmc <- stanfit$diagnostic_summary(quiet = TRUE)
  diagnostics <- list(
    divergent = as.integer(sum(hmc$num_divergent)), max_treedepth_hits = as.integer(sum(hmc$num_max_treedepth)), ebfmi = hmc$ebfmi,
    mean_accept_stat = mean(stanfit$sampler_diagnostics()[, , "accept_stat__"]), max_rhat = worst(table$rhat, max),
    min_ess_bulk = worst(table$ess_bulk, min), min_ess_tail = worst(table$ess_tail, min), rhat = by_par("rhat"),
    ess_bulk = by_par("ess_bulk"), ess_tail = by_par("ess_tail"), compile_sec = t1 - t0, sample_sec = t2 - t1,
    chains = a$chains, draws_per_chain = a$draws, warmup = a$warmup
  )
  nuts_say(diagnostics)
  structure(list(method = "nuts", disc_latents = s$summed, estimate = colMeans(draws), sd = stats::setNames(table$sd, table$par),
    draws = draws, draws_array = arr, summary = table, diagnostics = diagnostics, stanfit = stanfit,
    code = s$code, data = s$data, par_shapes = s$pars, fixed_only_vals = s$constants, alignment = align_info,
    converged = diagnostics$divergent == 0L && !isTRUE(diagnostics$max_rhat >= 1.05)), class = "jaba_nuts_fit")
}

halt_nuts <- function(...) stop("nuts(): ", sprintf(...), call. = FALSE)

elem_names <- function(v, n, sep) {
  if (length(n) == 1L && n == 1L) return(v)
  sprintf("%s[%s]", v, apply(arrayInd(seq_len(prod(n)), n), 1L, paste, collapse = sep))
}

# Says what stands in the way of using the draws, and what to do
nuts_say <- function(d, enough = 400) {
  if (d$divergent > 0L) {
    message(sprintf(paste("nuts(): %d divergent transitions: the draws may miss a part of the posterior.",
      "Try a larger `adapt_delta`, such as 0.95."), d$divergent))
  }
  if (isTRUE(d$max_rhat >= 1.05)) {
    message(sprintf("nuts(): the chains do not agree: R-hat of `%s` is %.2f. Try a longer `warmup` and more `draws`.",
      names(which.max(d$rhat)), d$max_rhat))
    return(invisible())
  }
  few <- pmin(d$ess_bulk, d$ess_tail)
  if (!any(few < enough, na.rm = TRUE)) return(invisible())
  more <- ceiling(d$draws_per_chain * enough / min(few, na.rm = TRUE) * 1.2 / 100) * 100
  message(sprintf("nuts(): %.0f effective draws for `%s`, the lowest number. For %d use draws = %d.", min(few, na.rm = TRUE),
    names(which.min(few)), enough, as.integer(more)))
}
