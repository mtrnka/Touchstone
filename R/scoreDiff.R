scoreDiffGrid <- function(targetER, points = 9L) {
  offsets <- seq_len(points) - (points + 1) / 2
  q <- targetER * 3^(offsets / max(offsets))
  weights <- (points + 1) / 2 - abs(offsets)
  keep <- q > 0 & q < 1
  data.frame(fdr = q[keep], weight = weights[keep] / sum(weights[keep]),
             center = offsets[keep] == 0)
}

# Use the most permissive supported threshold. Empty tails never count as
# evidence that the requested error rate was reached.
scoreDiffRecovery <- function(curve, grid) {
  valid <- is.finite(curve$fdr) & curve$TT > 0
  if (any(curve$TT > 0) && !any(valid)) stop("No finite FDR estimates")
  indices <- vapply(grid$fdr, function(q) {
    which(valid & curve$fdr <= q)[1]
  }, integer(1))
  hits <- curve$TT[indices]
  hits[is.na(indices)] <- 0
  center <- indices[grid$center]
  list(hits = hits, objective = sum(hits * grid$weight),
       threshold = curve$thresh[center], empirical = curve$fdr.orig[center],
       modeled = curve$fdr[center])
}

screenScoreDiff <- function(datTab, sd, seed, grid, targetER, params, scoreName,
                            scalingFactor, sampleNo, cost, splitBy, verbose,
                            cache = NULL, fastLinear = TRUE) {
  rows <- !is.na(datTab$Score.Diff) & datTab$Score.Diff >= sd
  support.columns <- intersect(names(datTab), c("Score.Diff", "Decoy2"))
  support <- assessScoreDiffPrefilter(datTab[rows, support.columns, drop = FALSE])
  result <- tibble::tibble(
    sd.thresh = sd, seed = if (is.null(seed)) NA_integer_ else seed,
    cost = cost, n.total = support$total, n.target = support$target,
    n.decoy = support$decoy, target1 = NA_integer_, decoy1 = NA_integer_,
    target2 = NA_integer_, decoy2 = NA_integer_, rowsScored = 0L,
    scores = list(NULL), valid.training = FALSE, valid.result = FALSE, interHits = 0,
    intraHits = 0, pairsAtUrpThreshold = NA_integer_,
    objective = NA_real_, empiricalFDR = NA_real_,
    modeledFDR = NA_real_, method = NA_character_, error = NA_character_
  )
  for (i in seq_len(nrow(grid))) result[[paste0("recovery", i)]] <- NA_real_
  if (!support$eligible) {
    result$error <- support$reason
    return(result)
  }
  tryCatch({
    split <- makeCrossfitSplit(datTab, sampleNo, splitBy, seed, eligible = rows, cache = cache)
    labels <- datTab$Decoy2
    result$target1 <- sum(labels[split$train.1] == "Target")
    result$decoy1 <- sum(labels[split$train.1] == "Decoy")
    result$target2 <- sum(labels[split$train.2] == "Target")
    result$decoy2 <- sum(labels[split$train.2] == "Decoy")
    if (min(result$target1, result$decoy1, result$target2, result$decoy2) < 1) {
      stop("Each training fold needs both targets and decoys")
    }
    result$valid.training <- TRUE
    scored <- scoreCrossfit(datTab, params, scoreName, rows, split,
                            verbose = verbose, cost = cost, kernel = "linear",
                            fastLinear = fastLinear)
    if (any(!is.finite(scored[[scoreName]]))) stop("Non-finite scores")
    result$rowsScored <- nrow(scored)
    result$scores <- list(scored[[scoreName]])
    measureScoreDiff(scored, result, grid, targetER, scoreName, scalingFactor)
  }, error = function(e) {
    result$error <- conditionMessage(e)
    result
  })
}

measureScoreDiff <- function(scored, result, grid, targetER, scoreName, scalingFactor) {
  tryCatch({
    urps <- do.call(bestResPair, list(datTab = scored, classifier = scoreName))
    intra <- urps[urps$xlinkClass == "intraProtein", , drop = FALSE]
    if (nrow(intra)) {
      result$intraHits <- empiricalIntraHits(intra, scoreName, scalingFactor, targetER)
    }
    inter <- urps[urps$xlinkClass == "interProtein", , drop = FALSE]
    if (nrow(inter) && any(inter$Decoy == "Target")) {
      curve <- generateDecoyTable(inter, targetER, scalingFactor,
                                  classifier = scoreName, plot = FALSE)
      recovery <- scoreDiffRecovery(curve, grid)
      result$method <- attr(curve, "thresholdMethod")
      result$objective <- recovery$objective
      result$interHits <- recovery$hits[grid$center]
      if ("xlinkedProtPair" %in% names(inter) && result$interHits > 0) {
        accepted <- inter$Decoy == "Target" & inter[[scoreName]] >= recovery$threshold
        result$pairsAtUrpThreshold <- length(unique(inter$xlinkedProtPair[accepted]))
      }
      result$empiricalFDR <- recovery$empirical
      result$modeledFDR <- recovery$modeled
      for (i in seq_along(recovery$hits)) {
        result[[paste0("recovery", i)]] <- recovery$hits[i]
      }
    }
    result$valid.result <- TRUE
    result
  }, error = function(e) {
    result$error <- conditionMessage(e)
    result
  })
}

chooseScoreDiffPrefilter <- function(datTab, sd_values, targetER, params,
                                     scoreName, scalingFactor, sampleNo, cost,
                                     repeats, seed, splitBy, verbose, workers = 1L,
                                     fastLinear = TRUE) {
  if (!is.numeric(sd_values) || !length(sd_values) || any(!is.finite(sd_values))) {
    stop("sd_values must contain finite numeric cutoffs.", call. = FALSE)
  }
  grid <- scoreDiffGrid(targetER)
  # Even an unseeded single run needs one shared partition across cutoffs.
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1)
  datTab$massError <- abs(datTab$ppm - mean(datTab$ppm))
  splitBy <- resolveCrossfitColumns(datTab, splitBy)
  if (is.character(params)) {
    # Keep all rows, but avoid copying annotations into each screening fit.
    fields <- c(params, splitBy, "Score.Diff", "Decoy", "Decoy2", "xlinkClass",
                "xlinkedResPair", "xlinkedProtPair", "ppm", "massError")
    datTab <- datTab[, intersect(names(datTab), fields), drop = FALSE]
  }
  cache <- new.env(parent = emptyenv())
  evaluate <- function(values, split.seed) {
    if (workers > 1L && length(values) > 1L) {
      # Populate the read-only partition before fork. Invalid splits are
      # diagnosed per candidate below, just as in serial screening.
      tryCatch(makeCrossfitSplit(datTab, sampleNo, splitBy, split.seed,
                                 cache = cache, prepareOnly = TRUE),
               error = function(e) NULL)
    }
    rows <- trainingMap(values, workers, function(sd) {
      if (verbose) message("Screening Score.Diff >= ", sd, " with seed ", split.seed)
      if (verbose) started <- proc.time()[["elapsed"]]
      result <- screenScoreDiff(datTab, sd, split.seed, grid, targetER, params, scoreName,
                                scalingFactor, sampleNo, cost, splitBy, verbose, cache, fastLinear)
      if (verbose) {
        message("  ", if (result$valid.result) "Scored" else result$error,
                " (", round(proc.time()[["elapsed"]] - started, 2), " seconds)")
      }
      result
    })
    dplyr::bind_rows(rows)
  }
  first <- evaluate(sort(unique(sd_values)), seed)
  inter <- any(first$valid.result & first$interHits > 0)
  basis <- if (inter) "inter" else "intra"
  metric <- if (inter) "objective" else "intraHits"
  hits <- if (inter) "interHits" else "intraHits"
  valid <- first$valid.result & first[[hits]] > 0
  # Weighted sums can round just below an inclusive percentage boundary.
  reaches <- function(value, best, fraction) {
    value >= best * (fraction - 8 * .Machine$double.eps)
  }
  contenders <- numeric()
  if (any(valid)) {
    best <- max(first[[metric]][valid])
    contenders <- first$sd.thresh[valid & reaches(first[[metric]], best, 0.95)]
  }
  first$scores[!first$sd.thresh %in% contenders] <- list(NULL)
  splits <- first
  if (length(contenders) > 1 && repeats > 1) {
    extra <- purrr::map_dfr(seq_len(repeats - 1L), function(i) {
      evaluate(contenders, seed + i)
    })
    splits <- dplyr::bind_rows(first, extra)
  }
  # Average aligned full-input CSM scores before choosing a representative
  # for each URP. Reuse the first curve when no repeat was needed.
  ensembles <- purrr::map_dfr(contenders, function(sd) {
    trials <- splits[splits$sd.thresh == sd, ]
    fields <- c("sd.thresh", "rowsScored", "valid.result", "interHits",
                "intraHits", "pairsAtUrpThreshold", "objective", "empiricalFDR",
                "modeledFDR", "method", "error", paste0("recovery", seq_len(nrow(grid))))
    result <- trials[1, fields]
    result$repeats <- nrow(trials)
    if (nrow(trials) == 1) return(result)
    result[1, setdiff(fields, "sd.thresh")] <- NA
    result$valid.result <- FALSE
    if (!all(trials$valid.result)) {
      result$error <- paste(unique(stats::na.omit(trials$error)), collapse = " | ")
      return(result)
    }
    scored <- datTab
    scored[[scoreName]] <- Reduce(`+`, trials$scores) / nrow(trials)
    result$rowsScored <- nrow(scored)
    result$interHits <- result$intraHits <- 0
    measureScoreDiff(scored, result, grid, targetER, scoreName, scalingFactor)
  })
  splits$scores <- NULL
  summary <- purrr::map_dfr(first$sd.thresh, function(sd) {
    trials <- splits[splits$sd.thresh == sd, ]
    row <- trials[1, c("sd.thresh", "n.total", "n.target", "n.decoy",
                       "valid.training", "valid.result", "rowsScored",
                       "interHits", "intraHits", "error")]
    row$valid.training <- all(trials$valid.training)
    row$valid.result <- all(trials$valid.result)
    row$repeats <- nrow(trials)
    row$basis <- basis
    screened <- sd %in% contenders
    if (screened) {
      combined <- ensembles[ensembles$sd.thresh == sd, ]
      row$valid.result <- combined$valid.result
      row$error <- combined$error
      row$interHits <- combined$interHits
      row$intraHits <- combined$intraHits
    }
    row$targetReached <- row$valid.result && row[[hits]] > 0
    row$eligible <- screened && row$targetReached
    row$ensembleRecovery <- if (screened) combined[[metric]] else NA_real_
    row$medianRecovery <- stats::median(trials[[metric]])
    row$spread <- diff(range(trials[[metric]]))
    row$reason <- if (!row$valid.result) {
      row$error
    } else if (!row$targetReached) {
      "No recovery at target FDR"
    } else if (!screened) "Outside repeat screen" else "Outside 1% of best recovery"
    row
  })
  summary$nearBest <- FALSE
  if (any(summary$eligible)) {
    best <- max(summary$ensembleRecovery[summary$eligible])
    summary$nearBest <- summary$eligible & reaches(summary$ensembleRecovery, best, 0.99)
    ranked <- summary[summary$nearBest, ]
    winner <- order(ranked$spread, ranked$sd.thresh)[1]
    chosen <- ranked$sd.thresh[winner]
    summary$reason[summary$nearBest] <- "Larger split range or higher cutoff"
    reason <- paste("Within 1% of best", basis, "recovery, then smallest split range and lowest cutoff")
  } else {
    usable <- summary$valid.result
    chosen <- if (any(usable)) min(summary$sd.thresh[usable]) else -Inf
    basis <- "fallback"
    reason <- "No qualifying recovery; using mildest valid cutoff or unfiltered training"
    warning(reason, call. = FALSE)
  }
  summary$selected <- summary$sd.thresh == chosen
  summary$reason[summary$selected] <- reason
  list(bestPreFilter = chosen, preFilter.summary = summary,
       splits = splits, ensembles = ensembles, grid = grid, basis = basis)
}

# Evaluate whole tied score groups using calculateDecoyFractions' correction.
empiricalIntraHits <- function(intra, scoreName, scalingFactor, targetER) {
  scores <- intra[[scoreName]]
  index <- order(scores, decreasing = TRUE)
  last <- !duplicated(scores[index], fromLast = TRUE)
  count <- function(label) cumsum(intra$Decoy[index] == label)[last]
  targets <- count("Target")
  mixed <- count("Decoy") / scalingFactor
  double <- count("DoubleDecoy") / scalingFactor^2
  incorrect <- pmax(mixed - double, mixed / 2)
  max(c(0, targets[incorrect <= targetER * targets]))
}
