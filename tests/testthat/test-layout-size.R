# Size check of the window tables of orders 3 and 4: the refusal of an oversized history comes before the
# closure is built, the bound it uses never exceeds the size counted after the build, and the closure has the
# prefixes and run lengths of its definition.

ho <- asNamespace("coconots")
stats <- function(win, K, p, deriv) {
  old <- ho$ho_mem_limit(-1e15)   # no limit: the sizes are only read
  on.exit(ho$ho_mem_limit(-old))
  ho$ho_layout_stats(p + 1L, matrix(as.integer(win), ncol = p + 1L, byrow = TRUE), as.integer(K), as.integer(p), deriv)
}
# prefixes and cells by the definition: the prefixes of the windows (rows of win), for the likelihood also those of its
# derivatives (Poisson: less one or two steps 1_S; Generalized Poisson: all below), and from every prefix the steps
# k 1_S, k <= K, S any set with the coordinate that the recursion reduces (the first largest one, K = 1, or the first
# smallest positive one); the run length is the longest of the windows that lead to the prefix
closure <- function(win, K, p, deriv) {
  win <- matrix(win, ncol = p + 1, byrow = TRUE)
  sets <- as.matrix(expand.grid(rep(list(0:1), p)))
  len <- array(0, apply(win[, 1:p, drop = FALSE], 2, max) + 1)
  put <- function(y, l) if (all(y >= 0)) len[matrix(y + 1, 1)] <<- max(len[matrix(y + 1, 1)], l)
  for (i in seq_len(nrow(win))) {
    y <- win[i, 1:p]; l <- win[i, p + 1] + 1
    put(y, l)
    if (deriv && K == 1) for (a in 1:nrow(sets)) for (b in 1:nrow(sets)) put(y - sets[a, ] - sets[b, ], l)
    if (deriv && K > 1) { z <- as.matrix(expand.grid(lapply(y, function(m) 0:m))); for (a in 1:nrow(z)) put(z[a, ], l) }
  }
  idx <- arrayInd(seq_along(len), dim(len)) - 1
  for (r in order(-rowSums(idx))) {   # every step lowers the sum: the run length of a prefix is final when it is reached
    y <- idx[r, ]; l <- len[r]
    if (l == 0 || !any(y > 0)) next
    j <- if (K == 1) which.max(y) else which(y == min(y[y > 0]))[1]
    for (a in which(sets[, j] == 1 & apply(sets, 1, function(s) all(y[s == 1] > 0)))) {
      for (k in seq_len(min(K, y[sets[a, ] == 1]))) put(y - k * sets[a, ], l)
    }
  }
  c(sum(len > 0), sum(len))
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
    for (cfg in list(c(1, 0), c(170, 0), c(1, 1), c(170, 1))) {
      win <- c(h, x)
      if (cfg[2] == 1) win <- c(win, pmax(0, h + sample(-2:2, p, TRUE)), sample(0:9, 1))
      s <- stats(win, cfg[1], p, cfg[2] == 1)
      expect_lte(s[5], s[4] + 1e-9)   # bound <= bytes counted
      n <- n + 1
    }
  }
  expect_equal(n, 300)
})

test_that("for equal counts the bound is the exact size and the closure is the number of leader steps", {
  for (p in 2:4) for (h in c(3, 8, 11)) {
    s <- stats(rep(h, p + 1), 170, p, FALSE)
    expect_equal(s[5], s[4])
    expect_equal(s[2], sum((0:h + 1)^(p - 1)))
  }
})

test_that("closure sizes (prefixes, cells) are those of the closure with all steps k = 1, ..., min", {
  expect_equal(stats(c(5, 7, 9, 10, 3), 170, 4, FALSE)[2:3], c(1105, 4420))
  expect_equal(stats(c(8, 8, 8, 8, 5), 170, 4, FALSE)[2:3], c(2025, 12150))
  for (w in list(list(2, c(12, 3, 2)), list(3, c(6, 4, 9, 2)), list(3, c(6, 4, 9, 2, 3, 7, 0, 5, 6, 4, 9, 4, 2, 1, 0, 0, 0, 0, 4, 6)),
                 list(4, c(3, 1, 4, 2, 3, 0, 3, 1, 1, 6)))) {
    for (K in c(1, 170)) for (deriv in c(FALSE, TRUE)) {
      expect_equal(stats(w[[2]], K, w[[1]], deriv)[2:3], closure(w[[2]], K, w[[1]], deriv), info = paste(w[[1]], K, deriv))
    }
  }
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
