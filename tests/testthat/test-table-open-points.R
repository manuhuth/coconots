# Window tables of orders 3 and 4: the early size bound for Poisson (rule 1), the retry at the largest extent that
# fits, and the threaded fill of the simulators (draws do not depend on the number of threads).

ho <- asNamespace("coconots")
stats <- function(win, K, p, single) {
  old <- ho$ho_mem_limit(-1e15)   # no limit: the sizes are only read
  on.exit(ho$ho_mem_limit(-old))
  ho$ho_layout_stats(p + 1L, matrix(as.integer(win), ncol = p + 1L, byrow = TRUE), as.integer(K), as.integer(p), single)
}

test_that("Poisson windows have a lower bound of the size, at most the size counted, close to it for unequal counts", {
  set.seed(3)
  ratio <- numeric(0)
  for (p in 2:4) for (it in 1:30) {
    h <- sample(0:c(`2` = 40, `3` = 25, `4` = 14)[as.character(p)], p, TRUE)
    if (it %% 4 == 0) h[sample(p, 1)] <- 0L
    s <- stats(c(h, sample(0:12, 1)), 1, p, TRUE)
    expect_gt(s[5], 0)
    expect_lte(s[5], s[4] + 1e-9)
    ratio <- c(ratio, s[5] / s[4])
  }
  expect_gt(median(ratio), 0.5)
  # two prefix coordinates of equal counts: the bound is the closure (the leader steps 2h + 1 prefixes)
  for (h in c(2, 9, 20)) {
    s <- stats(rep(h, 3), 1, 2, TRUE)
    expect_equal(s[2], 2 * h + 1)
    expect_equal(s[5], s[4])
  }
})

test_that("the bounds of rules 0 and 2 are at most the size counted and not below the earlier bound for equal counts", {
  for (p in 2:4) for (h in c(4, 9)) {
    s <- stats(rep(h, p + 1), 170, p, TRUE)
    expect_equal(s[5], s[4])
  }
  set.seed(4)
  for (it in 1:40) {   # unequal counts, shared table (rule 0) and single windows (rule 2)
    p <- sample(2:4, 1)
    h <- sample(0:c(`2` = 40, `3` = 20, `4` = 10)[as.character(p)], p, TRUE)
    for (single in c(TRUE, FALSE)) {
      s <- stats(c(h, sample(0:9, 1)), 170, p, single)
      expect_lte(s[5], s[4] + 1e-9)
    }
  }
})

test_that("an oversized Poisson history of unequal counts is refused before the closure is built", {
  old <- ho$ho_mem_limit(-1e9)
  on.exit(ho$ho_mem_limit(-old))
  expect_error(ho$ho_density(4L, rep(0.05, 32), 0, FALSE, c(170L, 120L, 60L, 20L), 170L), "needs at least")
})

test_that("a table extent above the limit falls back to the largest extent that fits, draws unchanged", {
  p <- 3L
  a <- c(.3, .05, .05, .05, .02, .02, .02)
  h <- 40L
  chk <- function(r) {   # bytes counted for the window (h, r) and, with it held, for the lag window h
    old <- ho$ho_mem_limit(-1e15)
    on.exit(ho$ho_mem_limit(-old))
    ho$ho_layout_stats(4L, matrix(c(rep(h, 3), r), 1), 170L, 3L, TRUE)[4]
  }
  # extents tried by the simulator: 5, 8, 13, 20, 31, 47, 71 (growth by half); the limit admits 47 .. 70 only
  lim <- (chk(60) + chk(71)) / 2
  D <- matrix(NA_integer_, 1, 5); D[, 1:3] <- h
  I <- matrix(0L, 1, 5)
  run <- function(u, limit) {
    old <- ho$ho_mem_limit(-limit); oldb <- ho$ho_sim_budget(1e6)   # (small box: the history is served by window tables)
    on.exit({ ho$ho_mem_limit(-old); ho$ho_sim_budget(oldb) })
    suppressWarnings(ho$simHOmulti(p, TRUE, 1.2 * (1 - sum(a)), a, 0.3, 4L, 3L, D, matrix(u, 1, 5), I))
  }
  us <- c(.5, .9, .999, .99999)
  ref <- sapply(us, function(u) run(u, 1e9)[1, 4])
  expect_gt(max(ref), 36)   # beyond the extent 31, so that the next extent tried is 47 and then 71
  expect_equal(sapply(us, function(u) run(u, lim)[1, 4]), ref)
  # no extent above the one tried fits: the error is the size error of the table asked for
  expect_error(run(.99999, chk(8)), "recursion needs")
})

test_that("draws do not depend on the number of threads of the fill (orders 3 and 4, with and without covariates)", {
  set.seed(9)
  for (p in 3:4) for (gp in c(TRUE, FALSE)) {
    nal <- 2^p - 1
    a <- c(.2, rep(.3 / (nal - 1), nal - 1))
    h <- if (p == 3) 26L else 17L
    n <- 4; T <- 6L
    D <- matrix(NA_integer_, n, T); D[, 1:p] <- h
    D[1:2, 1:p] <- matrix(sample(5:h, 2 * p, TRUE), 2)
    U <- matrix(runif(n * T), n, T); I <- matrix(rpois(n * T, 1), n, T)
    run <- function(cores) ho$simHOmulti(p, gp, 1.2 * (1 - sum(a)), a, 0.3 * gp, T, p, D, U, I, cores)
    ref <- run(1L)
    for (cores in c(2L, 5L)) expect_identical(run(cores), ref)
    # one path, and several paths, with a covariate
    xr <- matrix(1, T, 1)
    runc <- function(rows, cores) ho$simHOcovmulti(p, gp, a, 0.3 * gp, 0.2, T, p, D[rows, , drop = FALSE], xr, U[rows, , drop = FALSE],
                                                   I[rows, , drop = FALSE], "log", cores)
    for (rows in list(1L, 1:n)) {
      refc <- runc(rows, 1L)
      for (cores in c(2L, 5L)) expect_identical(runc(rows, cores), refc)
    }
  }
})
