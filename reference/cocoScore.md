# Scoring Rule Based Model Assessment Procedure

The function computes log, quadratic and ranked probability scores for
assessing relative performance of a fitted model.

## Usage

``` r
cocoScore(coco, max_x = 50, julia = FALSE)
```

## Arguments

- coco:

  An object of class coco

- max_x:

  An integer which is used as the maximum count for the computation of
  the score (default: `50`). For orders 3 and 4 it is the smallest upper
  limit of the summation range, which is extended until the predictive
  pmf carries a mass of at least 1 - 1e-10 (at most 170).

- julia:

  if TRUE, the scores are computed with julia (default: FALSE). All
  orders are available; `max_x` is the lower limit of the growing
  summation range as on the RCPP backend. It takes effect only if the
  fit contains the julia handle (fitted with `julia = TRUE` or
  `julia_installed = TRUE`); otherwise the R/C++ code is used.

## Value

an object of class `cocoScore`, a list with the elements `log.score`,
`quad.score`, `rps.score` (the three scores, averaged over the in-sample
predictions), `aic`, `bic` and `obs.scores`, a data frame with the three
scores of every scored observation (columns `t`, `log`, `quad`, `rps`;
`NULL` if the scores are computed with julia). `print` gives a short
summary, `summary` the distribution of the per-observation scores and
`plot` the scores over time.

## Details

Scoring rules assign a numerical score based on the predictive
distribution and the observed data to measure the quality of
probabilistic predictions. They are provided here as a model selection
tool and are computed as averages over the relevant set of (in-sample)
predictions. Scoring rules are, generally, negatively oriented penalties
that one seeks to minimize. The literature has developed a large number
of scoring rules and, unless there is a unique and clearly defined
underlying decision problem, there is no automatic choice of a (proper)
scoring rule to be used in any given situation. Therefore, the use of a
variety of scoring rules may be appropriate to take advantage of
specific emphases and strengths. Three proper scoring rules (for a
definition of the concept of propriety see Gneiting and Raftery, 2007),
which Jung, McCabe and Tremayne (2016) found to be particularly useful,
are implemented. For more information see the references listed below.

## References

Czado, C. and Gneitling, T. and Held, L. (2009) Predictive Model
Assessment for Count Data. *Biometrics*, **65**, 1254–1261.

Gneiting, T. and Raftery, A. E. (2007) Strictly proper scoring rules,
prediction, and estimation. *Journal of the American Statistical
Association*, 102:359-378.

Jung, R. C., McCabe, B.P.M. and Tremayne, A.R. (2016). Model validation
and diagnostics. *In Handbook of Discrete Valued Time Series*. Edited by
Davis, R.A., Holan, S.H., Lund, R. and Ravishanker, N.. Boca Raton:
Chapman and Hall, pp. 189–218.

Jung, R. C. and Tremayne, A. R. (2011) Convolution-closed models for
count time series with applications. *Journal of Time Series Analysis*,
**32**, 268–280.

## Author

Manuel Huth

## Examples

``` r
lambda <- 1
alpha <- 0.4
set.seed(12345)
data <- cocoSim(order = 1, type = "Poisson", par = c(lambda, alpha), length = 100)
fit <- cocoReg(order = 1, type = "Poisson", data = data)

# scoring rules - R implementation
score_r <- cocoScore(fit)
```
