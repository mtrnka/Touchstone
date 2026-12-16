test_that("direct binary linear scores preserve formula encoding and scaling", {
  set.seed(231)
  x <- data.frame(a = rnorm(150), b = runif(150), group = factor(rep(1:3, 50)))
  y <- factor(ifelse(x$a + x$b > .5, "Target", "Decoy"))
  for (scaled in c(TRUE, FALSE)) {
    for (cols in list("a", c("a", "b"), names(x))) {
      features <- x[cols]
      fit <- e1071::svm(y ~ ., features, kernel = "linear", scale = scaled,
                         class.weights = c(Target = .8, Decoy = .2))
      original <- svmDecisionScores(fit, features, FALSE)
      direct <- svmDecisionScores(fit, features, TRUE)
      expect_identical(svmDecisionScores(fit, features), direct)
      expect_equal(direct, original, tolerance = 1e-10)
      expect_identical(sign(direct), sign(original))
    }
  }
  radial <- e1071::svm(y ~ ., x, kernel = "radial")
  expect_identical(svmDecisionScores(radial, x, FALSE), svmDecisionScores(radial, x))
  expect_error(svmDecisionScores(radial, x, 1), "TRUE or FALSE")
})
