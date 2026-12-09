# Size check of the window tables of orders 3 and 4: the refusal of an oversized history comes before the
# closure is built, the bound it uses never exceeds the size counted after the build, and the faster closure
# gives the sets of the earlier one.

ho <- asNamespace("coconots")
stats <- function(win, K, p, single) {
  old <- ho$ho_mem_limit(-1e15)   # no limit: the sizes are only read
  on.exit(ho$ho_mem_limit(-old))
  ho$ho_layout_stats(p + 1L, matrix(as.integer(win), ncol = p + 1L, byrow = TRUE), as.integer(K), as.integer(p), single)
}

test_that("the lower bound of the size check is at most the size counted (orders 2-4, Poisson and GP)", {
  set.seed(7)
  n <- 0
  for (p in 2:4) for (it in 1:25) {
    hmax <- c(`2` = 30, `3` = 18, `4` = 10)[as.character(p)]
    h <- sample(0:hmax, p, TRUE)
    if (it %% 3 == 0) h[sample(p, 1)] <- 0L
    if (it %% 5 == 0) h[] <- h[1]
    x <- sample(0:12, 1)
    for (cfg in list(c(1, 1), c(170, 1), c(170, 0))) {
      win <- c(h, x)
      if (cfg[2] == 0) win <- c(win, pmax(0, h + sample(-2:2, p, TRUE)), sample(0:9, 1))
      s <- stats(win, cfg[1], p, cfg[2] == 1)
      expect_lte(s[5], s[4] + 1e-9)   # bound <= bytes counted
      n <- n + 1
    }
  }
  expect_equal(n, 225)
})

test_that("for equal counts the bound is the exact size and the closure is the number of leader steps", {
  for (p in 2:4) for (h in c(3, 8, 11)) {
    s <- stats(rep(h, p + 1), 170, p, TRUE)
    expect_equal(s[5], s[4])
    expect_equal(s[2], sum((0:h + 1)^(p - 1)))
  }
})

test_that("closure sizes (prefixes, cells) are those of the closure with all steps k = 1, ..., min", {
  s <- stats(c(5, 7, 9, 10, 3), 170, 4, TRUE);  expect_equal(s[2:3], c(1105, 4420))
  s <- stats(c(6, 4, 9, 2), 1, 3, TRUE);        expect_equal(s[2:3], c(112, 336))
  s <- stats(c(6, 4, 9, 2, 3, 7, 0, 5, 8, 2, 2, 1, 0, 0, 4, 6), 170, 3, FALSE); expect_equal(s[2:3], c(200, 600))
  s <- stats(c(12, 3, 2), 170, 2, TRUE);        expect_equal(s[2:3], c(19, 57))
  s <- stats(c(8, 8, 8, 8, 5), 170, 4, TRUE);   expect_equal(s[2:3], c(2025, 12150))
})

test_that("an oversized history is refused at once, before the closure is built", {
  p <- 4L
  a <- c(.2, rep(.02, 14))
  old <- ho$ho_mem_limit(-1e9)   # exactly 1 GB
  on.exit(ho$ho_mem_limit(-old))
  D <- matrix(NA_integer_, 1, 6); D[, 1:4] <- 100L   # its closure has about 26.5 million prefixes (minutes to build)
  U <- matrix(0.5, 1, 6); I <- matrix(0L, 1, 6)
  tm <- system.time(
    expect_error(ho$simHOmulti(p, TRUE, 0.6, a, 0.3, 5L, 4L, D, U, I),
                 "needs at least .* GB.*above the cap of 1.0.*history \\(100 100 100 100\\), path 1, time 5")
  )[["elapsed"]]
  expect_lt(tm, 5)
})

test_that("draws do not depend on how far the window of a large table is extended", {
  set.seed(5)
  p <- 3L
  a3 <- c(.3, .05, .05, .05, .02, .02, .02)
  n <- 15; T <- 8L
  D <- matrix(NA_integer_, n, T); D[, 1:p] <- 30L
  D[1:3, 1:p] <- matrix(sample(0:6, 9, TRUE), 3)
  U <- matrix(runif(n * T), n, T); I <- matrix(rpois(n * T, 1), n, T)
  run <- function(budget) {
    old <- ho$ho_sim_budget(budget)
    on.exit(ho$ho_sim_budget(old))
    suppressWarnings(ho$simHOmulti(p, TRUE, 1.2 * (1 - sum(a3)), a3, 0.3, T, p, D, U, I))
  }
  ref <- run(0)
  expect_identical(run(1e6), ref)
  expect_identical(run(10), ref)
})
