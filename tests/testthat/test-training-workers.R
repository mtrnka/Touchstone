test_that("training and reporting default to four workers within the allocation", {
  for (fn in list(trainCrosslinkScore, tuneSVM, reportCrosslinkResults)) {
    expect_identical(formals(fn)$workers, 4L)
  }
  expect_identical(defaultWorkers(4L, TRUE, "", "", FALSE), 4L)
  expect_identical(defaultWorkers(4L, FALSE, "8", "", TRUE), 1L)
  expect_identical(defaultWorkers(4L, TRUE, "2", "", TRUE), 2L)
  expect_identical(defaultWorkers(4L, TRUE, "", "3", TRUE), 3L)
  expect_identical(defaultWorkers(4L, TRUE, "", "8", TRUE), 4L)
  expect_identical(defaultWorkers(4L, TRUE, "", "", TRUE), 1L)
  expect_identical(defaultWorkers(4L, TRUE, "invalid", "", TRUE), 1L)
})

test_that("all public SVM training entry points default to direct prediction", {
  for (fn in list(trainCrosslinkScore, tuneSVM, tuneSVM.helper, buildSVM)) {
    expect_identical(formals(fn)$fastLinear, TRUE)
  }
})

test_that("training worker limits and seeded execution are explicit", {
  expect_identical(trainingWorkers(1, NULL), 1L)
  for (bad in list(FALSE, 0, 1.2, NA, Inf, c(1, 2))) {
    expect_error(trainingWorkers(bad, 1), "positive integer")
  }
  expect_error(trainingWorkers(2, NULL), "fixed seed")
})

test_that("parallel screening, tuning and repeats reproduce serial training", {
  skip_on_os("windows")
  skip_if(interactive() || .Platform$GUI == "AQUA")
  skip_on_cran()
  set.seed(716)
  x <- data.frame(xlinkedResPair = factor(rep(1:600, each = 2)),
                  xlinkClass = rep(c("interProtein", "intraProtein"), each = 600),
                  Acc.1 = "A", Acc.2 = rep(c("B", "A"), each = 600),
                  ppm = rnorm(1200), percMatched = runif(1200))
  x$Decoy <- sample(c("Target", "Decoy", "DoubleDecoy"), nrow(x),
                    replace = TRUE, prob = c(.68, .27, .05))
  x$Decoy2 <- factor(ifelse(x$Decoy == "Target", "Target", "Decoy"))
  x$Score.Diff <- rnorm(nrow(x), ifelse(x$Decoy == "Target", 15, 7), 5)
  fit <- function(workers, fast = FALSE) trainCrosslinkScore(
    x, params = c("Score.Diff", "massError", "percMatched"), targetER = .02,
    scalingFactor = 5, sampleNo = 150, cost_values = c(.001, .01),
    sd_values = c(0, 5, 10), seed = 1, ensembleRepeats = 3, workers = workers, fastLinear = fast)
  serial <- fit(1)
  expect_identical(serial$settings$fastLinear, FALSE)
  expect_equal(nrow(serial$recommended$CSMs), nrow(x))
  expect_identical(fit(2), serial)
  direct <- fit(1, TRUE)
  expect_identical(direct$settings$fastLinear, TRUE)
  expect_identical(fit(2, TRUE), direct)
  expect_identical(direct$prefilter$selectedScoreDiff, serial$prefilter$selectedScoreDiff)
  expect_identical(direct$recommended$cost, serial$recommended$cost)
  expect_equal(direct$recommended$CSMs$SVM.score, serial$recommended$CSMs$SVM.score,
               tolerance = 1e-10)
})
