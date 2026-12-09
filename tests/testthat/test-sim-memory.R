# Memory budget of the order-3/4 simulators: the draws do not depend on it, a table above it is
# reported, and a table above the cap is refused with the history named. Small budgets only.

ho <- asNamespace("coconots")
a3 <- c(.3, .05, .05, .05, .02, .02, .02)

test_that("draws do not depend on the budget of the simulators and a small budget gives a warning", {
  par <- c(1.2 * (1 - sum(a3)), a3, 0.3)
  run <- function(budget) {
    old <- ho$ho_sim_budget(budget)
    on.exit(ho$ho_sim_budget(old))
    set.seed(11)
    ho$cocoSim_ho("GP", 3, par, 40, nrep = 25)
  }
  expect_silent(ref <- run(0))
  expect_warning(small <- run(10), "window table")
  expect_identical(small, ref)
  expect_identical(ho$ho_sim_notice(), "")   # consumed by the warning
  # one path
  par1 <- par
  set.seed(12); r1 <- ho$cocoSim_ho("GP", 3, par1, 40)
  old <- ho$ho_sim_budget(10); set.seed(12)
  expect_warning(s1 <- ho$cocoSim_ho("GP", 3, par1, 40), "window table")
  ho$ho_sim_budget(old)
  expect_identical(s1, r1)
})

test_that("covariate simulation does not depend on the budget", {
  set.seed(3)
  n <- 40
  X <- cbind(1, runif(n + 3))
  par <- c(a3, 0.3, 0.4, 0.3)
  run <- function(budget, nrep) {
    old <- ho$ho_sim_budget(budget)
    on.exit(ho$ho_sim_budget(old))
    set.seed(21)
    suppressWarnings(ho$cocoSim_ho("GP", 3, par, n, xreg = X[1:n, ], init = c(2, 3, 2), nrep = nrep))
  }
  for (nrep in c(1, 12)) {
    ref <- run(0, nrep)
    small <- suppressWarnings(run(10, nrep))
    expect_identical(small, ref)
  }
})

test_that("a table above the cap is refused with the history, the path and the time", {
  par <- c(1.2 * (1 - sum(a3)), a3, 0.3)
  old <- ho$ho_mem_limit(-1e6)     # exactly 1 MB (negative: no lower bound, for tests)
  on.exit(ho$ho_mem_limit(-old))
  D <- matrix(NA_integer_, 1, 6); D[, 1:3] <- c(30L, 30L, 30L)
  U <- matrix(0.5, 1, 6); I <- matrix(0L, 1, 6)
  expect_error(ho$simHOmulti(3L, TRUE, par[1], a3, 0.3, 6L, 3L, D, U, I),
               "history \\(30 30 30\\), path 1, time 4")
  # with covariates
  X <- cbind(1, rep(0.2, 6))
  expect_error(ho$simHOcovmulti(3L, TRUE, a3, 0.3, c(0.5, 0.3), 6L, 3L, D, X, U, I, "log"),
               "history \\(30 30 30\\), path 1")
})
