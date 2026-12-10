# installJuliaPackages

checks for needed julia packages and installs them if not installed.

## Usage

``` r
installJuliaPackages()
```

## Value

no return value, called to install julia packages in julia.

## Details

A julia installation is required. If the julia package Coconots.jl is
absent from the active julia project or older than version 0.3.0, the
latest 0.3.x release is installed from the julia General registry into
the active project. The function then loads `Coconots` and `Random` in
the julia session. It is needed only for `julia = TRUE` and
`julia_installed = TRUE`.
