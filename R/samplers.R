# The two samplers. Each takes the Stan program of a graph and returns the same list: the draws, the log density of each, and what
# the sampler says about itself

run_nutpie <- function(s, init, a) {
  if (!requireNamespace("nutpieR", quietly = TRUE)) {
    halt_nuts("this sampler needs the package 'nutpieR'. Run install_nuts(), or use nuts(sampler = \"cmdstan\")")
  }
  say <- a$refresh > 0
  t0 <- proc.time()[["elapsed"]]
  model <- nutpieR::nutpie_compile_model(code = s$code, verbose = 0L)
  t1 <- proc.time()[["elapsed"]]
  # files, as for CmdStan: they keep the difference between a number and a vector of length one
  folder <- tempfile("nuts")
  dir.create(folder)
  on.exit(unlink(folder, recursive = TRUE))
  as_file <- function(x, name) {
    path <- file.path(folder, name)
    cmdstanr::write_stan_json(x, path)
    path
  }
  starts <- if (!is.null(init)) vapply(seq_along(init), \(k) as_file(init[[k]], sprintf("init%d.json", k)), "")
  fit <- tryCatch(
    nutpieR::nutpie_sample(model, data = as_file(s$data, "data.json"), num_draws = a$draws, num_warmup = a$warmup, num_chains = a$chains,
      seed = a$seed, max_treedepth = a$max_treedepth, target_accept = a$adapt_delta, init = starts,
      cores = min(a$num_threads, a$chains), refresh = a$refresh, progress = if (say) "text" else "none"),
    error = \(e) halt_nuts("the sampler stopped. It says:\n  %s", conditionMessage(e))
  )
  t2 <- proc.time()[["elapsed"]]
  d <- nutpieR::nutpie_diagnostics(fit)
  list(
    draws = fit, lp = d$logp, divergent = sum(d$diverging), deep = sum(d$maxdepth_reached), accept = mean(d$mean_tree_accept),
    ebfmi = unname(vapply(split(d$energy, d$chain), \(e) sum(diff(e)^2) / length(e) / stats::var(e), 1)),
    compile_sec = t1 - t0, sample_sec = t2 - t1, stanfit = fit
  )
}

run_cmdstan <- function(s, init, a) {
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
  hmc <- stanfit$diagnostic_summary(quiet = TRUE)
  draws <- stanfit$draws(c("lp__", unname(s$ids)))
  list(
    draws = draws, lp = as.vector(draws[, , "lp__"]), divergent = as.integer(sum(hmc$num_divergent)), deep = as.integer(sum(hmc$num_max_treedepth)),
    accept = mean(stanfit$sampler_diagnostics()[, , "accept_stat__"]), ebfmi = hmc$ebfmi,
    compile_sec = t1 - t0, sample_sec = t2 - t1, stanfit = stanfit
  )
}

# Compiled once for each text and each version of CmdStan
stan_model <- function(code) {
  root <- getOption("cmdstanr_write_stan_file_dir", tools::R_user_dir("jaba.nuts", "cache"))
  version <- cmdstanr::cmdstan_version(error_on_NA = FALSE)
  if (is.null(version)) halt_nuts("this sampler needs CmdStan. Run install_nuts(cmdstan = TRUE), or use nuts(sampler = \"nutpie\")")
  dir <- file.path(root, paste0("cmdstan-", version))
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  cmdstanr::cmdstan_model(cmdstanr::write_stan_file(code, dir = dir), quiet = TRUE)
}
