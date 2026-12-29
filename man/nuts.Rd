\name{nuts}
\alias{nuts}
\alias{draws}
\alias{draws.jaba_nuts_fit}
\alias{nuts_diagnostics}
\alias{nuts_diagnostics.jaba_nuts_fit}
\title{Fit a jaba Graph with RTMB and Stan HMC/NUTS (tmbstan)}
\description{
Compiles a \code{jaba.graph::jaba_graph()} directly into an unconstrained
\code{RTMB::MakeADFun()} objective and samples the posterior using Stan's
No-U-Turn Sampler via \code{tmbstan::tmbstan()}.
}
\usage{
nuts(
  draws = 1000L,
  warmup = 1000L,
  chains = 4L,
  seed = 1L,
  laplace = FALSE,
  random = NULL,
  cores = 1L,
  adapt_delta = NULL,
  max_treedepth = NULL,
  control = list(),
  init = "random",
  start = NULL,
  refresh = 0L,
  align = TRUE,
  ...
)

draws(x, ...)

\method{draws}{jaba_nuts_fit}(x, include_random = FALSE, ...)

nuts_diagnostics(x, ...)

\method{nuts_diagnostics}{jaba_nuts_fit}(x, ...)
}
\arguments{
\item{draws}{Integer number of post-warmup draws per chain.}
\item{warmup}{Integer number of warmup (adaptation) iterations per chain.}
\item{chains}{Integer number of Markov chains.}
\item{seed}{Optional integer random seed passed directly to \code{tmbstan}.}
\item{laplace}{Logical; if \code{TRUE}, marginalize continuous random effects
using RTMB's sparse Laplace approximation inside \code{tmbstan}.}
\item{random}{Optional character vector of continuous parameter names to
marginalize via Laplace when \code{laplace = TRUE}. If \code{NULL}, continuous
variables marked with \code{jaba.graph::integrate_out()} are used.}
\item{cores}{Integer number of CPU cores. Values greater than 1 emit a warning
and are forced to \code{1L} for RTMB external pointer safety.}
\item{adapt_delta}{Optional target Metropolis acceptance rate forwarded inside
Stan's \code{control} list.}
\item{max_treedepth}{Optional maximum NUTS tree depth forwarded inside Stan's
\code{control} list.}
\item{control}{Named list of Stan HMC control settings or additional
\code{rstan::sampling()} arguments.}
\item{init}{Initialization passed to \code{tmbstan::tmbstan()} (default
\code{"random"}).}
\item{start}{Optional named list of natural-scale starting values.}
\item{refresh}{Integer progress print frequency passed to Stan (default
\code{0L}, silent).}
\item{align}{Logical; if \code{TRUE} (default), automatically aligns draws
across chains for detected graph symmetries (label-switching, sign-flipping,
and orthogonal Procrustes rotation) via \code{jaba.graph::align_draws()}.}
\item{...}{Unused; unknown arguments or \code{objective} raise an error.}
\item{x}{A fitted \code{jaba_nuts_fit} object returned by \code{fit(g, nuts(...))}.}
\item{include_random}{Logical; if \code{TRUE} on a \code{laplace = TRUE} fit,
include conditionally recovered draws for the marginalized random effects.}
}
\details{
Two sampling modes are supported:
\itemize{
  \item \code{laplace = FALSE}: joint HMC/NUTS over all continuous unknowns;
  discrete latent variables must be placed in \code{integrate_out()} and are
  summed out exactly using sparse unit-aggregation matrices.
  \item \code{laplace = TRUE}: RTMB sparse Laplace marginalization over
  \code{random} continuous variables inside \code{tmbstan}, with conditional
  posterior recovery for \code{predict()}, \code{simulate()}, and
  \code{fit_worlds()}.
}
}
\value{
\code{nuts()} returns a method object of class
\code{c("jaba_method_nuts_tmb", "jaba_method_nuts", "jaba_method")} for
\code{jaba.graph::fit()}.
\code{draws()} returns a numeric matrix of natural-scale posterior draws.
\code{nuts_diagnostics()} returns a named list of Stan convergence and HMC
sampler diagnostics.
}
\examples{
\dontrun{
library(jaba.graph)
library(jaba.nuts)

m <- jaba_model({
  b ~ normal(0, 2, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})
g <- jaba_graph(m, dat)
f <- fit(g |> integrate_out(theta), nuts(draws = 500, warmup = 500, chains = 2, laplace = TRUE))
summary(f)
nuts_diagnostics(f)
}
}
