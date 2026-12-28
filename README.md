# jaba.nuts

`jaba.nuts` is a lightweight RTMB-to-`tmbstan` HMC/NUTS backend for `jaba.ir` probabilistic graphs.

## Features

- Direct compilation of any `jaba.ir::jaba_graph()` into an unconstrained `RTMB::MakeADFun()` objective with exact log-Jacobians.
- Sampling via Stan's No-U-Turn Sampler (`tmbstan::tmbstan()`):
  - `laplace = FALSE` (default): joint HMC/NUTS over all continuous unknowns.
  - `laplace = TRUE`: RTMB sparse Laplace marginalization over `random` continuous effects (resolved from `random = ...` or `integrate_out()`), with conditional recovery for `predict()`, `simulate()`, and `fit_worlds()`.
- Exact marginalization of discrete latent variables in `integrate_out()` via sparse unit-aggregation matrices.
- Full coverage of general continuous and discrete `jaba.ir` distributions (including `weibull`, `beta_proportion`, `ordered_logistic`, `ordered_probit`, `partial_credit`, `lkj_corr`, `multi_normal`, `inv_wishart`, `dirichlet`, and truncated distributions).
- Zero S3 collision with `jaba.rtmb::nuts()`.

## Usage

```r
library(jaba.ir)
library(jaba.nuts)

m <- jaba_model({
  b ~ normal(0, 2, dim = J)
  theta ~ normal(0, 1, dim = N)
  y ~ bernoulli(logit = theta[person] - b[item], observed = TRUE)
})

g <- jaba_graph(m, dat)

# Joint HMC/NUTS
f_joint <- fit(g, jaba.nuts::nuts(draws = 500, warmup = 500, chains = 2, seed = 1))

# Laplace-marginalized HMC/NUTS over theta
f_lap <- fit(g |> integrate_out(theta),
             jaba.nuts::nuts(draws = 500, warmup = 500, chains = 2, seed = 1, laplace = TRUE))

summary(f_lap)
nuts_diagnostics(f_lap)
```
