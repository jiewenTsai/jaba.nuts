# jaba.nuts

**Lightweight `RTMB` + `tmbstan` HMC/NUTS inference backend for `jaba.graph` probabilistic graphs.**

Version: 0.1.0. Status: under active development (not yet on CRAN).

`jaba.nuts` compiles any [`jaba.graph`](https://github.com/jiewenTsai/jaba.graph) graph directly into an unconstrained `RTMB::MakeADFun()` objective with exact log-Jacobians and samples the posterior with Stan's No-U-Turn Sampler via `tmbstan::tmbstan()`. It supports both full joint HMC/NUTS and RTMB sparse Laplace marginalization over continuous random effects, covering both GLLVAM models and general non-GLLVAM models (such as `weibull`, `beta_proportion`, and arbitrary truncated distributions).

## Key Features

- **Direct `jaba_graph()` → `RTMB::MakeADFun()` → `tmbstan` Compilation**
  - Clean 3-export API: `nuts()`, `draws()`, and `nuts_diagnostics()`.
  - `laplace = FALSE` (default): joint HMC/NUTS over all continuous unknowns.
  - `laplace = TRUE`: RTMB sparse Laplace marginalization over continuous random effects (specified via `integrate_out()` or `random = ...`), sampling hyperparameters and fixed effects with `tmbstan` and recovering conditional modes, SDs, and `fit_worlds` for `predict()` and `simulate()`.
- **Exact Discrete Marginalization & Automatic Symmetry Alignment**
  - Discrete latent variables in `|> latent()` / `integrate_out()` (e.g., latent class, DINA/LCDM $2^K$ binary attributes, multilevel LCA, and spike-and-slab mixtures) are summed out exactly using precomputed sparse unit-aggregation matrices.
  - Multi-chain draws are automatically aligned (`align = TRUE`) via `jaba.graph::align_draws()` to resolve label-switching, sign-flipping, and factor-rotation indeterminacies.
- **Broad Distribution & Constraint Coverage**
  - Supports `normal`, `lognormal`, `half_normal`, `student_t`, `half_t`, `cauchy`, `half_cauchy`, `exponential`, `gamma`, `inv_gamma`, `wishart`, `inv_wishart`, `beta`, `beta_proportion`, `uniform`, `weibull`, `logistic`, `double_exponential`, `asymmetric_laplace`, `bernoulli`, `binomial`, `poisson`, `negative_binomial`, `zero_inflated_poisson`, `categorical`, `ordered_logistic`, `ordered_probit`, `partial_credit`, `dirichlet`, `lkj_corr`, `multi_normal`, `loglik`, `ar1`, `random_walk`, `fix()`, `ordered()`, and `lower`/`upper` truncation.
- **AD-Safe & Fork-Safe Engineering**
  - Built with `RTMB::ADoverload()`, log-space Cholesky `lkj_corr` + `multi_normal`, left-tail sign-flipped `ordered_probit`, nested Stan `control` forwarding (`adapt_delta`, `max_treedepth`), and single-core protection for RTMB `TMBad` external pointers.
  - Full `jaba.graph` S3 compatibility (`print()`, `summary()`, `coef()`, `vcov()`, `confint()`, `smooth_curve()`, `predict()`, `simulate()`) with zero S3 collision against legacy packages.

## Installation

```r
# install.packages("remotes")
remotes::install_github("jiewenTsai/jaba.graph")
remotes::install_github("jiewenTsai/jaba.nuts")
```

Requires R >= 4.4.0, `RTMB`, `tmbstan`, `rstan`, and `Matrix`.

## Quick Start

```r
library(jaba.graph)
library(jaba.nuts)

m <- jaba_model({
  b     ~ normal(0, 2, dim = J)
  theta ~ normal(0, 1, dim = N) |> latent()
  eta   <- theta[person] - b[item]
  y     ~ bernoulli(logit = eta) |> manifest()
})

g <- jaba_graph(m, dat)

# 1. Joint HMC/NUTS over all continuous parameters
f_joint <- fit(g, nuts(draws = 500, warmup = 500, chains = 2, seed = 1))

# 2. RTMB sparse Laplace-marginalized HMC/NUTS over theta
f_lap <- fit(
  g,
  nuts(draws = 500, warmup = 500, chains = 2, seed = 1, laplace = TRUE, adapt_delta = 0.9)
)

summary(f_lap)
nuts_diagnostics(f_lap)
```

## The `jaba` Big 5 Ecosystem

| Package | Language | Role |
|---|---|---|
| **[jaba.graph](https://github.com/jiewenTsai/jaba.graph)** | R | Shared model DSL, `jaba_graph()`, 5-slot GLLVAM view/spec exporter, and post-processing generics. |
| **[pyjaba](https://github.com/jiewenTsai/pyjaba)** | Python | Standalone float64 PyTorch + SciPy 3-layer GLLVAM & MADL inference engine (`cvb`, `gva`, `iwvi`). |
| **[jaba.torch](https://github.com/jiewenTsai/jaba.torch)** | R | Thin R bridge (`cmdstanr`-style) driving `pyjaba` via a fork-safe persistent worker (`cvb()`, `gva()`, `iwvi()`). |
| **[jaba.nuts](https://github.com/jiewenTsai/jaba.nuts)** | R | **This package.** Lightweight direct `jaba_graph()` → `RTMB` → `tmbstan` HMC/NUTS backend (`laplace = FALSE/TRUE`). |
| **[jaba](https://github.com/jiewenTsai/jaba)** | R / Rcpp | Self-contained C++ `gibbs()` (universal MCMC fallback) and `ecm()` (MAP/ML/CML) engine plus psychometric scoring, SE, and diagnostic tools. |

## License

`jaba.nuts` is free software under the GNU General Public License, version 3 or later (`GPL (>= 3)`); see [LICENSE.md](LICENSE.md). Copyright (C) 2026 Jie-Wen Tsai.
