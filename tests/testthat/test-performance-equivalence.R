test_that("cached partitions preserve reference subsampling and RNG across cutoffs", {
  x <- data.frame(xlinkedResPair = factor(rep(letters[1:12], each = 3),
                                          levels = rev(letters)),
                  Decoy2 = rep(c("Target", "Decoy"), each = 18))
  cache <- new.env(parent = emptyenv())
  set.seed(37)
  state <- .Random.seed
  full <- makeCrossfitSplit(x, 5, seed = 11, cache = cache)
  keep <- seq_len(nrow(x)) %% 3 != 0
  limited <- makeCrossfitSplit(x, 5, seed = 11, eligible = keep, cache = cache)
  # Recorded with ffd2445 and the default R >= 3.6 sampling algorithm.
  expect_equal(full$train.1, c(13:15, 28:30))
  expect_equal(full$train.2, c(7:9, 34:36))
  expect_equal(limited$train.1, c(13, 14, 16, 17, 28, 29))
  expect_equal(limited$train.2, c(7, 8, 19, 20, 34, 35))
  expect_false(limited$score.1[15])
  expect_identical(.Random.seed, state)
  expect_identical(makeCrossfitSplit(x, 5, seed = 12, cache = cache),
                   makeCrossfitSplit(x, 5, seed = 12))
})

test_that("factor keys, mixed labels and missing URPs preserve group identity", {
  x <- data.frame(xlinkedResPair = rep(c("12", "a", NA, "4", "X", "Y"), each = 2),
                  Decoy2 = rep(c("Target", "Decoy"), 6))
  y <- x
  y$xlinkedResPair <- factor(y$xlinkedResPair, levels = c("X", "Y", "unused", "4", "12", "a"))
  expect_identical(makeCrossfitSplit(x, 3), makeCrossfitSplit(y, 3))
  expect_identical(crossfitGroupId(y, "xlinkedResPair")[5], "-1:")
})

test_that("URP ranking preserves first ties, group order and missing-score handling", {
  x <- data.frame(xlinkedResPair = factor(c("b", "a", "b", "a", NA), levels = c("b", "a")),
                  score = c(4, 1, 4, 5, 2), row = 1:5, batch = c(1, 1, 2, 2, 2))
  expect_identical(bestResPair(x, score)$row, c(1L, 4L, 5L))
  grouped <- dplyr::group_by(x, batch)
  expect_identical(bestResPair(grouped, score)$row, 1:5)
  x$score[3] <- NA_real_
  expect_identical(bestResPair(x, score)$row, c(4L, 5L))
})

test_that("binned counts match inclusive thresholding at ties and empty tails", {
  x <- data.frame(score = c(-1, 0, 0, 0, 1, 1, 1, 2),
                  Decoy = factor(c("Target", "Decoy", "DoubleDecoy", "Target",
                                   "DoubleDecoy", "DoubleDecoy", "Target", "Decoy")),
                  xlinkClass = rep(c("intraProtein", "interProtein"), 4))
  thresholds <- c(-2, 0, 1, 1.5, 2, 3)
  counts <- thresholdCounts(x$score, x$Decoy, thresholds)
  for (scale in c(1, 5)) {
    actual <- decoyFractionsFromCounts(counts$target, counts$mixed, counts$double, scale)
    expected <- t(vapply(thresholds, function(t) {
      calculateDecoyFractions(x[x$score >= t, ], scale)
    }, numeric(3)))
    expect_equal(as.matrix(as.data.frame(actual)), expected)
    for (fn in list(generateErrorTable, generateErrorTable.sep)) {
      # A wrapped callback uses the original per-threshold implementation.
      old <- fn(x, "score", errorFUN = function(...) calculateFDR.unseparated(...),
                scalingFactor = scale)
      expect_identical(fn(x, "score", scalingFactor = scale), old)
    }
  }
})
