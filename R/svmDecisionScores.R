# Use the same formula expansion and scaling as predict.svm. For a binary
# linear kernel, sum the weighted support vectors once instead of per CSM.
svmDecisionScores <- function(fit, features, fastLinear = TRUE) {
  if (!is.logical(fastLinear) || length(fastLinear) != 1L || is.na(fastLinear)) {
    stop("fastLinear must be TRUE or FALSE.", call. = FALSE)
  }
  standard <- function() {
    prediction <- stats::predict(fit, features, decision.values = TRUE)
    as.numeric(attr(prediction, "decision.values"))
  }
  if (!fastLinear || fit$kernel != 0L || fit$nclasses != 2L ||
      fit$type != 0L || fit$sparse || !inherits(fit, "svm.formula") ||
      anyNA(features) || !is.null(attr(features, "na.action"))) {
    return(standard())
  }
  design <- stats::model.matrix(stats::delete.response(stats::terms(fit)),
                                as.data.frame(features), xlev = fit$xlevels)
  if (!identical(colnames(design), colnames(fit$SV))) return(standard())
  scaled <- fit$scaled
  if (any(scaled)) {
    design[, scaled] <- scale(design[, scaled, drop = FALSE],
                              center = fit$x.scale[["scaled:center"]],
                              scale = fit$x.scale[["scaled:scale"]])
  }
  weights <- crossprod(fit$SV, fit$coefs)
  as.numeric(design %*% weights) - fit$rho
}
