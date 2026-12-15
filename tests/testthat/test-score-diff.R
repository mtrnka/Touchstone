test_that("log grid is nested, normalized and clips infeasible points", {
  grid <- scoreDiffGrid(.01)
  expect_equal(grid$fdr[c(1, 5, 9)], c(.01/3, .01, .03))
  expect_equal(grid$weight, c(1:5, 4:1)/25)
  expect_equal(scoreDiffGrid(.01, 5)$fdr, grid$fdr[seq(1, 9, 2)])
  high <- scoreDiffGrid(.8)
  expect_true(all(high$fdr < 1))
  expect_equal(sum(high$weight), 1)
  curve <- data.frame(fdr = c(.02, .01, 0), TT = c(30, 20, 0),
                      thresh = 1:3, fdr.orig = c(.03, .015, 0))
  rec <- scoreDiffRecovery(curve, grid)
  expect_equal(rec$hits, c(rep(0, 4), rep(20, 3), 30, 30))
  expect_equal(rec$objective, (20*12 + 30*3)/25)
  expect_equal(rec$empirical, .015)
  curve$fdr <- NA_real_
  expect_error(scoreDiffRecovery(curve, grid), "finite")
})

test_that("restriction preserves grouped fold membership and sample limits", {
  x <- data.frame(xlinkedResPair = rep(1:100, each = 2),
                  Decoy2 = rep(c("Target", "Decoy"), each = 100))
  full <- makeCrossfitSplit(x)
  keep <- seq_len(200) %% 3 != 0
  restricted <- makeCrossfitSplit(x, eligible = keep)
  for (fold in c("train.1", "train.2")) {
    expect_equal(restricted[[fold]], intersect(full[[fold]], which(keep)))
  }
})

test_that("close candidates repeat on full scored input and rank by ensemble recovery and stability", {
  x <- data.frame(ppm = 1:800, Score.Diff = rep(c(5, 15, 20, 25), each = 200),
                  Decoy2 = rep(c("Target", "Decoy"), 400),
                  xlinkedResPair = 1:800, xlinkClass = "interProtein")
  x$Decoy <- x$Decoy2
  calls <- 0L
  fits <- 0L
  recovery <- c(100, 96, 100, 93, 80, 96, 100, 99)
  testthat::local_mocked_bindings(
    scoreCrossfit = function(datTab, params, scoreName, trainingRows, split, ...) {
      expect_equal(nrow(datTab), 800L)
      expect_true(all(trainingRows[c(split$train.1, split$train.2)]))
      fits <<- fits + 1L
      datTab$SVM.score <- datTab$Score.Diff + fits^2
      datTab
    },
    generateDecoyTable = function(datTab, ...) {
      calls <<- calls + 1L
      expect_equal(nrow(datTab), 800L)
      if (calls > 6) {
        offsets <- if (calls == 7) c(1, 3, 5) else c(2, 4, 6)
        expect_equal(datTab$SVM.score, datTab$Score.Diff + mean(offsets^2))
      }
      curve <- data.frame(TT = recovery[calls],
                          fdr = .001, fdr.orig = .002, thresh = 1)
      attr(curve, "thresholdMethod") <- "mock"
      curve
    }, .package = "touchstone"
  )
  select <- function(repeats = 3) {
    calls <<- fits <<- 0L
    chooseScoreDiffPrefilter(x, c(5, 15, 20), .01, "Score.Diff",
                                 "SVM.score", 1, 20000, .001, repeats, 1, NULL, FALSE)
  }
  out <- select()
  expect_equal(calls, 8L)
  expect_equal(fits, 6L)
  expect_equal(out$ensembles$recovery5, c(100, 99))
  expect_equal(out$preFilter.summary$nearBest, c(TRUE, TRUE, FALSE))
  expect_false("scores" %in% names(out$splits))
  expect_equal(out$bestPreFilter, 15)
  expect_equal(out$preFilter.summary$repeats, c(3, 3, 1))
  expect_equal(out$splits$target1[1:2] + out$splits$target2[1:2], c(400, 300))
  expect_false(out$preFilter.summary$valid.training[3])
  recovery[8] <- 98
  expect_equal(select()$bestPreFilter, 5)
  recovery <- rep(100, 8)
  expect_equal(select()$bestPreFilter, 5)
  expect_equal(select(1)$bestPreFilter, 5)
  expect_equal(calls, 2L)
  recovery[2] <- 95
  expect_equal(select()$bestPreFilter, 5)
  expect_equal(calls, 8L)
  recovery[2] <- 94
  expect_equal(select()$bestPreFilter, 5)
  expect_equal(calls, 2L)
  recovery <- c(100, 96, 100, 0, 80, 96, 90, 100)
  expect_equal(select()$bestPreFilter, 15)
  recovery[8] <- 0
  expect_equal(select()$bestPreFilter, 5)
  recovery[1:2] <- 0
  expect_warning(fallback <- select(), "No qualifying recovery")
  expect_equal(fallback$basis, "fallback")
})

test_that("an unsupported fold is rejected even with enough total decoys", {
  x <- data.frame(Score.Diff = 20, xlinkedResPair = 1:800,
                  Decoy2 = rep(c("Target", "Decoy"), each = 400))
  split <- makeCrossfitSplit(x)
  x$Score.Diff[intersect(split$train.1, 401:800)] <- 0
  out <- screenScoreDiff(x, 10, 1, scoreDiffGrid(.01), .01, "Score.Diff",
                         "SVM.score", 1, 20000, .001, NULL, FALSE)
  expect_false(out$valid.training)
  expect_equal(out$decoy1, 0)
  expect_match(out$error, "fold")
})

test_that("intra fallback respects tied scores and scaled decoy estimates", {
  x <- data.frame(score = c(5, 4, 4, 3), Decoy = c("Target", "Target", "Decoy", "DoubleDecoy"))
  expect_equal(empiricalIntraHits(x, "score", 1, .1), 1)
  expect_equal(empiricalIntraHits(x, "score", 2, .15), 2)
})

test_that("screening fits a linear model and scores below-cutoff rows", {
  x <- data.frame(Score.Diff = c(rep(2, 40), seq(10, 40, length.out = 600)),
                  ppm = sin(1:640), xlinkedResPair = 1:640,
                  xlinkClass = "interProtein")
  x$Decoy <- ifelse(seq_len(640) %% 3 == 0 & x$Score.Diff < 30, "Decoy", "Target")
  x$Decoy2 <- factor(x$Decoy)
  out <- screenScoreDiff(x, 10, 1, scoreDiffGrid(.01), .01, "Score.Diff",
                         "SVM.score", 1, 20000, .001, NULL, FALSE)
  expect_true(out$valid.result, info = out$error)
  expect_equal(out$rowsScored, 640)
  expect_equal(out$n.total, 600)
  expect_true(is.finite(out$objective))
})
