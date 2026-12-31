#' Install all that `nuts()` needs
#'
#' Looks at what is there, says what is missing, where it goes and how large it is, and installs it after you agree:
#'
#' * 'nutpieR', the default sampler. There are ready-made files for Windows and macOS. On Linux it is compiled, which needs Rust.
#' * Rust, only when 'nutpieR' must be compiled and there is no `cargo`: with the official installer, into your home directory
#'   (`~/.cargo` and `~/.rustup`), without a change to the settings of your shell.
#' * CmdStan, for `nuts(sampler = "cmdstan")`: into `~/.cmdstan`, by [cmdstanr::install_cmdstan()].
#'
#' What is there already is left alone. Both samplers need a C++ compiler: Rtools on Windows, the command line tools of Xcode on
#' macOS. At the end a small program is compiled and run with each sampler.
#'
#' @param cmdstan Install CmdStan too? With `FALSE`, only what the default sampler needs.
#' @param ask Ask before anything is installed? In a script, `ask = FALSE` is needed.
#' @return Invisibly, a named logical vector: which samplers work.
#' @export
install_nuts <- function(cmdstan = TRUE, ask = TRUE) {
  need <- nuts_missing(cmdstan)
  if (length(need) > 0L) {
    cat("nuts() needs:\n", sprintf("  - %s\n", need), sep = "")
    if (isTRUE(ask)) {
      if (!interactive()) stop("install_nuts(): run it in an interactive session, or with ask = FALSE to install the above", call. = FALSE)
      if (!isTRUE(utils::askYesNo("Install them now?"))) return(invisible(nuts_works(cmdstan)))
    }
    if ("rust" %in% names(need)) install_rust()
    if ("nutpieR" %in% names(need)) install_nutpie()
    if ("cmdstan" %in% names(need)) cmdstanr::install_cmdstan()
  }
  works <- nuts_works(cmdstan)
  cat(sprintf("nuts(sampler = \"%s\"): %s\n", names(works), ifelse(works, "ready", "does not work yet")), sep = "")
  invisible(works)
}

nutpie_repo <- "https://andytimm.r-universe.dev"

# Can R take a compiled nutpieR for this system?
nutpie_ready_made <- function() {
  if (identical(.Platform$pkgType, "source")) return(FALSE)
  "nutpieR" %in% rownames(tryCatch(utils::available.packages(repos = nutpie_repo, type = "binary"), error = \(e) NULL))
}

cargo_path <- function() {
  own <- path.expand(file.path("~", ".cargo", "bin", if (.Platform$OS.type == "windows") "cargo.exe" else "cargo"))
  found <- Sys.which("cargo")[[1L]]
  if (nzchar(found)) found else if (file.exists(own)) own else ""
}

nuts_missing <- function(cmdstan) {
  out <- character()
  if (!requireNamespace("nutpieR", quietly = TRUE)) {
    compiled <- nutpie_ready_made()
    if (!compiled && !nzchar(cargo_path())) out["rust"] <- "Rust, to compile nutpieR: official installer, into ~/.cargo and ~/.rustup (some hundred MB)"
    out["nutpieR"] <- sprintf("the R package 'nutpieR' from %s (%s)", nutpie_repo, if (compiled) "ready-made" else "compiled here, a minute or more")
  }
  if (cmdstan && is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE))) out["cmdstan"] <- "CmdStan, into ~/.cmdstan (compiled here, some minutes)"
  out
}

install_rust <- function() {
  if (.Platform$OS.type == "windows") {
    stop("install_nuts(): there is no ready-made 'nutpieR' for this version of R. Install Rust from https://rustup.rs, or use a current R", call. = FALSE)
  }
  script <- tempfile(fileext = ".sh")
  on.exit(unlink(script))
  utils::download.file("https://sh.rustup.rs", script, quiet = TRUE)
  if (system2("sh", c(script, "-y", "--profile", "minimal", "--no-modify-path")) != 0L || !nzchar(cargo_path())) {
    stop("install_nuts(): the installation of Rust failed; see the lines above", call. = FALSE)
  }
}

install_nutpie <- function() {
  # The compiler of Rust need not be on the path of the user: for the installation it is
  path <- Sys.getenv("PATH")
  on.exit(Sys.setenv(PATH = path))
  if (nzchar(cargo_path())) Sys.setenv(PATH = paste(dirname(cargo_path()), path, sep = .Platform$path.sep))
  utils::install.packages("nutpieR", repos = c(nutpie_repo, getOption("repos")))
  if (!requireNamespace("nutpieR", quietly = TRUE)) stop("install_nuts(): the installation of 'nutpieR' failed; see the lines above", call. = FALSE)
}

# Compile and run a small program
nuts_works <- function(cmdstan) {
  s <- list(code = "data {\n  real m;\n}\nparameters {\n  real x;\n}\nmodel {\n  x ~ normal(m, 1);\n}\n", data = list(m = 0), ids = c(x = "x"))
  a <- list(draws = 10, warmup = 50, chains = 1, seed = 1, num_threads = 1, adapt_delta = 0.8, max_treedepth = 10, refresh = 0)
  runs <- list(nutpie = run_nutpie, cmdstan = run_cmdstan)[c(TRUE, isTRUE(cmdstan))]
  vapply(runs, \(f) tryCatch(length(f(s, NULL, a)$lp) == 10L, error = \(e) FALSE), NA)
}
