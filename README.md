# jaba.nuts

Writes a [`jaba.graph`](https://github.com/jiewenTsai/jaba.graph) model as a readable Stan program and draws from its posterior with the No-U-Turn sampler of [nutpie](https://github.com/pymc-devs/nutpie), or of CmdStan.

Version 0.2.0. Under development, not on CRAN.

`jaba.nuts` is the reference engine of the `jaba` family: the other engines are checked against its draws, and its density is checked against `jaba.graph::ir_logjoint()`, with every constant.

## Installation

```r
# install.packages("remotes")
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
remotes::install_github("jiewenTsai/jaba.graph")
remotes::install_github("jiewenTsai/jaba.nuts")
jaba.nuts::install_nuts()   # looks for nutpie, Rust and CmdStan, and installs what is missing after you agree
```

## Use

```r
library(jaba.graph)
library(jaba.nuts)

m <- jaba_model({
  a     ~ lognormal(0, 0.5, dim = J)
  b     ~ normal(0, 2, dim = J)
  theta ~ normal(0, 1, dim = N)
  y     ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
})
g <- jaba_graph(m, dat)   # y, person, item, N, J

f <- fit(g, nuts())
summary(f)
draws(f)                  # one row per draw, one column per parameter
nuts_diagnostics(f)
predict(f, type = "theta")
```

`stan_code(g)` gives the program, to read or to change and run with cmdstanr. Its data are the attribute `"data"`.

```stan
data {
  int<lower=0> J;
  int<lower=0> N;
  int<lower=0> N_y;
  array[N_y] int<lower=0, upper=1> y;
  array[N_y] int<lower=1, upper=J> item;
  array[N_y] int<lower=1, upper=N> person;
}
parameters {
  vector<lower=0>[J] a;
  vector[J] b;
  vector[N] theta;
}
model {
  target += lognormal_lpdf(a | 0, 0.5);
  target += normal_lpdf(b | 0, 2);
  target += normal_lpdf(theta | 0, 1);
  target += bernoulli_logit_lpmf(y | a[item] .* (theta[person] - b[item]));
}
```

A program is compiled once and kept. The sizes are data of the program, so other data for the same model do not compile again.

## How many draws

The default is 4 chains with 500 warmup iterations and 500 draws each. When the worst parameter has fewer than 400 effective draws (bulk or tail), a message says how many it has and which value of `draws` should be enough.

## What it covers

- All distributions of `jaba.graph`, with `lower =`, `upper =` (numbers, data or parameters), `censor()`, `ordered()`, `fix()`, `tie()`, `mixture()`, `loglik()`, and missing answers.
- Discrete unknowns in `integrate_out()` are summed out exactly: one class per person, several attributes per person (all patterns, at most 4096), a few occasions of a `markov()` chain, and classes of persons inside classes of groups.
- `condition_out(theta)`: the conditional likelihood of Rasch and partial credit models.
- Your own functions in the model, when each call in their body has a counterpart in Stan.

What has no exact form in Stan stops with a message that names it.

## License

GPL (>= 3), see [LICENSE.md](LICENSE.md). Copyright (C) 2026 Jie-Wen Tsai.
