# Residual Based Model Assessment Procedure

Calculates the (Pearson) residuals of a fitted model for model
evaluation purposes.

## Usage

``` r
cocoResid(coco, val.num = 1e-10)
```

## Arguments

- coco:

  An object of class "coco

- val.num:

  Not used any more and kept for compatibility. The conditional moments
  are exact (summed over the whole finite support of the part shared
  with the past).

## Value

a list that includes the (Pearson) residuals, conditional expectations,
conditional variances, and information on the model specifications.

## Details

The Pearson residuals are computed as the scaled deviation of the
observed count from its conditional expectation given the relevant past
history, including covariates, if applicable. If a fitted model is
correctly specified, the Pearson residuals should exhibit mean zero,
variance one, and no significant serial correlation. The conditional
mean and variance are those of the one-step predictive distribution (all
orders, one code path). In versions up to and including 2.0.5 the
order-1 conditional variance of Generalized-Poisson models was
\\\alpha(1-\alpha)y+\lambda/(1-\eta)^3\\, which is too small for
\\\eta\>0\\.

## Author

Manuel Huth
