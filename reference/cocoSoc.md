# Computes Scores for Various Models Maintaining a Common Sample

This function computes log, quadratic and ranked probability scores for
Poisson and Generalized Poisson models.

## Usage

``` r
cocoSoc(
  data,
  models = "all",
  print.progress = TRUE,
  max_x_score = 50,
  julia = FALSE,
  order = 1:2,
  legacy = FALSE,
  ...
)
```

## Arguments

- data:

  A numeric vector containing the data to be used for modeling, with at
  least `max(order) + 2` observations.

- models:

  A character string specifying which innovation distributions to use:
  `"all"` (default; Poisson and GP models), `"Poisson"` or `"GP"`.

- print.progress:

  A logical value indicating whether to print progress messages
  (Default: `TRUE`).

- max_x_score:

  An integer which is used as the maximum count for the computation of
  the score (default: `50`)

- julia:

  if TRUE, `cocoSoc` is run with julia (default: FALSE).

- order:

  The model orders to fit, a subset of 1 to 4 (default: `1:2`).

- legacy:

  logical, passed to `cocoReg`: if TRUE, the orders 1 and 2 are fitted
  by the dedicated implementation (default: FALSE; an error for orders 3
  and 4).

- ...:

  Additional arguments to be passed to the `cocoReg` function (for
  example `xreg`, `link_function`, `cores`).

## Value

A list of class `"cocoSoc"` (with `print`, `summary` and `plot` methods:
lowest criteria, table of all criteria, criteria across the orders)
containing:

- fits:

  A list of fitted model objects.

- scores_list:

  A list of score objects for each model.

- scores_df:

  A data frame containing the logarithmic, quadratic, and ranked
  probability scores for each model.

## Details

Supports model selection by computing score over a range of models while
maintaining a common sample and a common specification. The Poisson
model of order `o` is named `PAR<o>` and the Generalized Poisson model
`GP<o>` (for example `PAR1`, `GP2`). The model of order `o` is fitted to
`data[(max(order) + 1 - o):n]`, so that all models are scored on the
same observations, namely those after the first `max(order)`.

## Author

Manuel Huth
