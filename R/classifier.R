#' Train and select a crosslink-scoring SVM
#'
#' Performs feature selection, optional Score.Diff training-subset selection,
#' and a reproducible grid search. Score.Diff filtering affects which CSMs fit
#' the SVM but all input CSMs are subsequently scored. Linear SVMs are the
#' conservative default. Candidate
#' models must reach the requested FDR in at least one crosslink class and retain
#' a positive within-class relationship between SVM.score and Score.Diff.
#' Within each requested kernel family, candidates must retain a specified
#' fraction of the best recovery among credible models. Interprotein recovery is
#' used when available; otherwise selection falls back to intraprotein recovery.
#' The recommendation then favors the strongest correlation in the candidate's
#' weakest evaluable crosslink class, followed by less flexible
#' hyperparameters. The overall recommendation is the best eligible linear
#' model. When radial kernels are
#' requested, their separate recommendation is returned as `recommendedRadial`.
#'
#' @param datTab Parsed CLMS search results
#' @param params Character vector specifying names of the features in `datTab` used to train model.
#' @param complexity Dataset-complexity profile used for automatic feature
#'   selection and prefilter behavior. `"auto"` selects a profile from proteins
#'   with plausible target CSM evidence (`Score.Diff > 10`) from both
#'   intra- and inter-protein crosslinks, while retaining a dominant-protein
#'   safeguard for simple systems with sparse background matches. It can be
#'   overridden with `"small"`, `"medium"`, or `"large"`.
#' @param complexityBreaks Two increasing protein-count boundaries used by
#'   `complexity = "auto"`. The defaults assign up to 20 proteins to `"small"`,
#'   21--200 to `"medium"`, and more than 200 to `"large"`.
#' @param scoreName Name for the new scoring function.
#' @param scalingFactor An integer k. The multiple by which the decoy database
#'   is larger than the target database. Defaults to the value established for
#'   the current analysis by [setDecoyScalingFactor()]. Touchstone initializes
#'   this value to 1 when the package is loaded.
#' @param targetER Desired FDR for classification of CSMs
#' @param sampleNo Size of the training dataset (integer).
#' @param cost_values Numeric vector of cost values used for hyperparameter tuning of the SVM model
#' @param gamma_values Numeric vector of gamma values used only when radial
#'   kernels are explicitly requested.
#' @param sd_values Numeric vector of Score.Diff thresholds considered for the
#'   SVM training subset. Rows below the selected value are excluded from model
#'   fitting but remain in the scored results. Automatic screening uses a
#'   linear SVM at cost 0.001 with shared grouped splits. See Details.
#' @param scoreDiffPrefilter Optional fixed Score.Diff training threshold. When
#'   supplied, it bypasses automatic prefilter selection. All input rows are
#'   still scored. This is useful for prespecified analyses and validation
#'   comparisons.
#' @param recoveryFraction Minimum fraction of the best recovery within a kernel
#'   family required for a credible candidate to remain under consideration.
#'   Interprotein recovery is used when available; otherwise intraprotein
#'   recovery is used. Among these near-best candidates, stronger within-class
#'   correlation with Score.Diff is preferred. Defaults to 0.9.
#' @param minLinearCorrelation Minimum acceptable worst within-class Spearman
#'   correlation for linear candidates. Defaults to 0.2.
#' @param minRadialCorrelation Minimum acceptable worst within-class Spearman
#'   correlation for radial candidates. Defaults to 0.5 because radial models
#'   can produce flexible, non-monotonic score relationships.
#' @param kernels Character vector of SVM kernels to evaluate. The conservative
#'   default is `"linear"`; include `"radial"` to evaluate radial candidates.
#'   Each requested kernel family receives its own recommendation, while the
#'   overall recommendation prefers an eligible linear candidate.
#' @param seed Integer seed used to make cross-fitting reproducible.
#' @param ensembleRepeats Number of cross-fitted score estimates to average for
#'   each recommended model. Hyperparameter tuning and Score.Diff prefilter
#'   selection are performed once. Additional repeats refit only the selected
#'   model specification, using consecutive seeds beginning with `seed`.
#'   Defaults to 3; use 1 for the previous single-fit behavior.
#' @param splitBy Character vector naming columns whose rows must remain together
#'   during cross-fitting. The default uses residue pairs when available, then a
#'   spectrum identifier, and finally individual rows.
#' @param workers Maximum concurrent fits on one host. Defaults to four in
#'   noninteractive Linux and macOS runs with a fixed seed, subject to the
#'   SGE or Slurm CPU allocation. Otherwise defaults to one. Use 1 for serial
#'   execution. Explicit parallel requests require a fixed seed and Rscript.
#' @param fastLinear Use direct linear decision scores for dense binary SVMs.
#'   Defaults to TRUE. Set to FALSE for standard prediction. Rounding can affect ties.
#'   Other kernels continue to use the standard prediction method.
#' @param verbose Print progress and the candidate table.
#' @seealso [tuneSVM()], [tuneSVM.helper()], [buildSVM()]
#' @returns A `touchstone_training` object containing the recommended linear
#'   model, an optional recommended radial model, a self-contained candidate
#'   audit table, compact candidate scores and evaluation metadata, prefilter
#'   information, and training settings. The source CSM table is stored once;
#'   complete scored CSM and URP tables are materialized for recommended models
#'   and reconstructed on demand for numbered alternate candidates. Candidate
#'   diagnostics report Spearman
#'   correlations between SVM.score and Score.Diff separately for target inter-
#'   and intraprotein CSMs, both across the full score range and within the upper
#'   half ranked by Score.Diff. A candidate's weakest available correlation must
#'   meet the configured minimum for its kernel family.
#' @details Eligible cutoffs retain at least 500 CSMs including 50 targets
#'   and 50 decoys, with both classes represented in each training fold.
#'   One modeled interprotein URP curve per split supplies target counts at
#'   nine log-spaced FDRs from targetER/3 to 3*targetER, weighted 1 through
#'   5 then back to 1. Rates outside (0, 1) are omitted and remaining weights
#'   normalized. Unreachable points contribute zero. If no cutoff recovers
#'   interprotein targets at targetER, use empirical intraprotein recovery.
#'   When multiple candidates reach 95 percent of the best first-split
#'   objective, repeat those candidates using ensembleRepeats total splits.
#'   Average full-input cross-fitted CSM scores before URP summarization.
#'   Require recovery at targetER on the resulting curve. Among candidates
#'   within 1 percent of the best recovery, prefer the smallest range of
#'   split objectives, then the lowest cutoff. Inspect prefilter$grid,
#'   prefilter$splits, prefilter$ensembles and prefilter$candidates.
#' @export
trainCrosslinkScore <- function(datTab,
                                params = NULL,
                                complexity = "auto",
                                complexityBreaks = c(20, 200),
                                scoreName="SVM.score",
                                scalingFactor = the$decoyScalingFactor,
                                targetER = 0.01,
                                sampleNo = 20000,
                                cost_values = c(0.001, 0.01, 0.1, 1, 10),
                                gamma_values = c(0.001, 0.01, 0.05, 0.1),
                                sd_values = seq(0, 30, by = 5),
                                scoreDiffPrefilter = NULL,
                                recoveryFraction = 0.9,
                                minLinearCorrelation = 0.2,
                                minRadialCorrelation = 0.5,
                                kernels = "linear",
                                seed = 1,
                                ensembleRepeats = 3,
                                splitBy = NULL,
                                verbose = FALSE,
                                workers = 4L,
                                fastLinear = TRUE) {
  if (missing(workers)) workers <- if (is.null(seed)) 1L else defaultWorkers(workers)
  workers <- trainingWorkers(workers, seed)
  datTab <- dplyr::ungroup(datTab)

  if (length(ensembleRepeats) != 1 || !is.finite(ensembleRepeats) ||
      ensembleRepeats < 1 || ensembleRepeats != as.integer(ensembleRepeats)) {
    stop("ensembleRepeats must be one positive integer.", call. = FALSE)
  }
  ensembleRepeats <- as.integer(ensembleRepeats)
  if (ensembleRepeats > 1 &&
      (length(seed) != 1 || !is.finite(seed) || seed != as.integer(seed))) {
    stop(
      "seed must be one finite integer when ensembleRepeats is greater than 1.",
      call. = FALSE
    )
  }

  if (length(scalingFactor) != 1 || !is.finite(scalingFactor) ||
      scalingFactor <= 0) {
    stop("scalingFactor must be one positive, finite number.", call. = FALSE)
  }
  correlation.minimums <- c(
    linear = minLinearCorrelation,
    radial = minRadialCorrelation
  )
  if (any(lengths(list(minLinearCorrelation, minRadialCorrelation)) != 1) ||
      any(!is.finite(correlation.minimums)) ||
      any(correlation.minimums < 0 | correlation.minimums > 1)) {
    stop(
      "minLinearCorrelation and minRadialCorrelation must each be one finite number between 0 and 1.",
      call. = FALSE
    )
  }

  complexity.info <- resolveDatasetComplexity(
    datTab,
    complexity = complexity,
    complexityBreaks = complexityBreaks
  )

  if (is.null(params)) {
    params <- complexityFeatureProfile(complexity.info$selected, datTab)
    feature.source <- "complexity-profile"
  } else {
    feature.source <- "user"
  }

  available.features <- union(names(datTab), "massError")
  missing.features <- setdiff(params, available.features)
  if (length(missing.features) > 0) {
    stop(
      "Selected training feature(s) are missing from datTab: ",
      paste(missing.features, collapse = ", "),
      call. = FALSE
    )
  }

  # prefiltering
  if (!is.numeric(targetER) || length(targetER) != 1 || !is.finite(targetER) ||
      targetER <= 0 || targetER >= 1) {
    stop("targetER must be between zero and one.", call. = FALSE)
  }
  prefilter <- NULL
  preFilter.summary <- NULL
  bestPreFilter <- NULL
  prefilter.assessment <- assessScoreDiffPrefilter(datTab)
  fixed.prefilter <- !is.null(scoreDiffPrefilter)
  if (fixed.prefilter) {
    if (length(scoreDiffPrefilter) != 1 ||
        !is.finite(scoreDiffPrefilter)) {
      stop("scoreDiffPrefilter must be NULL or one finite number.",
           call. = FALSE)
    }
    prefilter.assessment$eligible <- TRUE
    prefilter.assessment$reason <- "fixed by the user"
  }
  prefilter.applied <- fixed.prefilter || prefilter.assessment$eligible
  training.rows <- rep(TRUE, nrow(datTab))

  if (fixed.prefilter) {
    bestPreFilter <- as.numeric(scoreDiffPrefilter)
    training.rows <- !is.na(datTab$Score.Diff) &
      datTab$Score.Diff >= bestPreFilter
    if (!any(training.rows)) {
      stop("scoreDiffPrefilter selected no training rows.", call. = FALSE)
    }
    preFilter.summary <- tibble::tibble(
      sd.thresh = bestPreFilter,
      n.total = sum(training.rows),
      n.target = sum(datTab$Decoy2[training.rows] == "Target", na.rm = TRUE),
      n.decoy = sum(datTab$Decoy2[training.rows] != "Target", na.rm = TRUE),
      selected = TRUE,
      source = "fixed"
    )
  } else if (prefilter.applied) {
    prefilter <- chooseScoreDiffPrefilter(
      datTab = datTab,
      sd_values = sd_values,
      targetER = targetER,
      params = params,
      scoreName = scoreName,
      scalingFactor = scalingFactor,
      sampleNo = sampleNo,
      cost = 0.001,
      repeats = ensembleRepeats,
      seed = seed,
      splitBy = splitBy,
      workers = workers,
      fastLinear = fastLinear,
      verbose = verbose
    )

    preFilter.summary <- prefilter$preFilter.summary
    bestPreFilter <- prefilter$bestPreFilter
    training.rows <- !is.na(datTab$Score.Diff) &
      datTab$Score.Diff >= bestPreFilter
  }

  # Hyperparameter optimization
  if (verbose) {
    message("Hyperparameter optimization...")
  }
  tuned <- tuneSVM(datTab,
                   params=params,
                   scoreName=scoreName,
                   scalingFactor = scalingFactor,
                   targetER = targetER,
                   sampleNo = sampleNo,
                   cost_values = cost_values,
                   gamma_values = gamma_values,
                   kernels = kernels,
                   seed = seed,
                   splitBy = splitBy,
                   trainingRows = training.rows,
                   compact = TRUE,
                   workers = workers,
                   fastLinear = fastLinear,
                   verbose = verbose)
  tuned.parse <- tuned %>%
    purrr::imap_dfr(function(x,i) {
      fdr.columns <- c(scoreName, "Decoy", "xlinkClass")
      achieved.fdr <- if (!is.null(x$achievedFDR)) {
        as_scalar_numeric(x$achievedFDR)
      } else if (is.data.frame(x$URPs) &&
                          all(fdr.columns %in% names(x$URPs))) {
        tryCatch(
          as_scalar_numeric(calculateFDR(
            x$URPs,
            threshold = x$thresh,
            classifier = scoreName,
            scalingFactor = scalingFactor
          )),
          error = function(e) NA_real_
        )
      } else {
        NA_real_
      }
      thresholds <- candidateThresholds(x$thresh)
      inter.hits <- as_scalar_numeric(x$interHits, default = 0)
      intra.hits <- as_scalar_numeric(x$intraHits, default = 0)
      diagnostics <- if (!is.null(x$scoreDiagnostics)) {
        x$scoreDiagnostics
      } else {
        summarizeScoreBehavior(x$CSMs, scoreName = scoreName)
      }
      dplyr::bind_cols(tibble::tibble(
        "index" = i,
        "kernel" = x$kernel,
        "cost" = x$cost,
        "gamma" = x$gamma,
        "interThreshold" = thresholds$inter,
        "intraThreshold" = thresholds$intra,
        "interHits" = inter.hits,
        "intraHits" = intra.hits,
        "totalHits" = inter.hits + intra.hits,
        "achievedFDR" = achieved.fdr,
        "interTargetFDRReached" = any(
          x$errorTable$fdr.inter <= targetER & x$errorTable$inter > 0,
          na.rm = TRUE
        ),
        "intraTargetFDRReached" = any(
          x$errorTable$fdr.intra <= targetER & x$errorTable$intra > 0,
          na.rm = TRUE
        )
      ), diagnostics)
    }) %>%
    mutate(
      targetFDRReached = .data$interTargetFDRReached |
        .data$intraTargetFDRReached,
      minimumCorrelationRequired = dplyr::if_else(
        .data$kernel == "radial",
        minRadialCorrelation,
        minLinearCorrelation
      ),
      correlationCredible = .data$correlationAvailable &
        .data$worstClassCorrelation >= .data$minimumCorrelationRequired,
      eligible = .data$targetFDRReached & .data$correlationCredible,
      rejectionReason = dplyr::case_when(
        !.data$targetFDRReached ~
          "Target FDR was not reached with nonzero intra- or interprotein hits",
        !.data$correlationAvailable ~
          "Within-class score correlation could not be calculated",
        !.data$correlationCredible ~
          "Worst within-class score correlation was below the required minimum",
        TRUE ~ NA_character_
      )
    )

  selection <- selectSVMCandidates(
    tuned.parse,
    recoveryFraction = recoveryFraction
  )
  tuned.parse <- selection$candidates %>%
    mutate(
      complexity = complexity.info$selected,
      requestedComplexity = complexity.info$requested,
      featureSource = feature.source,
      featureCount = length(params),
      features = paste(params, collapse = ", "),
      scoreDiffPrefilterEvaluated = prefilter.applied,
      scoreDiffPrefilterReason = prefilter.assessment$reason,
      scoreDiffPrefilter = if (is.null(bestPreFilter)) {
        NA_real_
      } else {
        as.numeric(bestPreFilter)
      },
      rowsBeforePrefilter = complexity.info$rowCount,
      rowsAfterPrefilter = sum(training.rows),
      rowsScored = nrow(datTab),
      targetFDR = targetER,
      scalingFactor = scalingFactor,
      recoveryFraction = recoveryFraction,
      validation = if (is.null(splitBy)) {
        "two-fold grouped cross-fit (automatic groups)"
      } else {
        paste0("two-fold grouped cross-fit: ", paste(splitBy, collapse = ", "))
      },
      selectionReason = dplyr::case_when(
        .data$recommended ~ "Recommended linear candidate",
        .data$recommendedRadial ~ "Recommended radial candidate",
        !.data$eligible ~ .data$rejectionReason,
        !.data$nearBestRecovery ~
          "Recovery below the within-kernel selection range",
        TRUE ~
          "Near-best recovery; another candidate won the selection tie-breaks"
      )
    ) %>%
    arrange(.data$index)
  recommended.index <- selection$recommended
  recommended.radial.index <- selection$recommendedRadial

  materialize <- function(index) {
    if (is.na(index)) return(NULL)
    ensembleRecommendedSVMFit(
      fit = tuned[[index]],
      datTab = datTab,
      params = params,
      scoreName = scoreName,
      scalingFactor = scalingFactor,
      targetER = targetER,
      sampleNo = sampleNo,
      seed = seed,
      ensembleRepeats = ensembleRepeats,
      workers = workers,
      fastLinear = fastLinear,
      splitBy = splitBy,
      trainingRows = training.rows,
      verbose = verbose
    )
  }

  if (verbose) {
    print(tuned.parse)
  }

  training <- structure(
    list(
      recommended = materialize(recommended.index),
      recommendedRadial = materialize(recommended.radial.index),
      candidates = tuned.parse,
      models = tuned,
      sourceCSMs = datTab,
      prefilter = list(
        applied = prefilter.applied,
        selectedScoreDiff = bestPreFilter,
        candidates = preFilter.summary,
        splits = prefilter$splits,
        ensembles = prefilter$ensembles,
        grid = prefilter$grid,
        selectionBasis = prefilter$basis,
        rowsBefore = complexity.info$rowCount,
        rowsAfter = sum(training.rows),
        rowsScored = nrow(datTab),
        trainingOnly = TRUE,
        assessment = prefilter.assessment
      ),
      settings = list(
        targetER = targetER,
        scalingFactor = scalingFactor,
        recoveryFraction = recoveryFraction,
        minLinearCorrelation = minLinearCorrelation,
        minRadialCorrelation = minRadialCorrelation,
        kernels = kernels,
        scoreName = scoreName,
        sampleNo = sampleNo,
        costValues = cost_values,
        gammaValues = gamma_values,
        scoreDiffValues = sd_values,
        fixedScoreDiffPrefilter = if (fixed.prefilter) {
          bestPreFilter
        } else {
          NULL
        },
        scoreDiffPrefilterTrainingOnly = TRUE,
        seed = seed,
        ensembleRepeats = ensembleRepeats,
        ensembleSeeds = if (ensembleRepeats == 1) {
          seed
        } else {
          seed + seq.int(0L, ensembleRepeats - 1L)
        },
        splitBy = splitBy,
        features = params,
        featureSource = feature.source,
        complexity = complexity.info
      )
    ),
    class = "touchstone_training"
  )
  training$settings$fastLinear <- fastLinear
  training
}

#' Print a Touchstone training result
#'
#' @param x A result returned by [trainCrosslinkScore()].
#' @param ... Additional arguments passed to `print()` for the candidate table.
#' @return `x`, invisibly.
#' @export
print.touchstone_training <- function(x, ...) {
  linear.index <- x$candidates$index[x$candidates$recommended]
  radial.index <- x$candidates$index[x$candidates$recommendedRadial]
  if (is.null(x$recommended)) {
    cat("Touchstone training result: no eligible linear model.\n")
  } else {
    cat("Touchstone training result: recommended linear candidate ",
        linear.index[[1]], ".\n", sep = "")
  }
  if (!is.null(x$settings$scalingFactor)) {
    cat("Decoy scaling factor: ", x$settings$scalingFactor, ".\n", sep = "")
  }
  if (!is.null(x$settings$complexity)) {
    cat(
      "Complexity profile: ", x$settings$complexity$selected,
      " (", x$settings$complexity$proteinCount,
      " supported proteins; ", x$settings$complexity$intraProteinCount,
      " with intra-protein support; ",
      x$settings$complexity$rawProteinCount,
      " raw target accessions).\n",
      sep = ""
    )
    if (isTRUE(x$settings$complexity$dominanceOverride)) {
      cat("Complexity reduced to small because one protein dominates the plausible CSM evidence.\n")
    }
  }
  if (!is.null(x$settings$features)) {
    cat("Features: ", paste(x$settings$features, collapse = ", "), ".\n",
        sep = "")
  }
  if (!is.null(x$settings$ensembleRepeats)) {
    cat(
      "Recommended scores average ", x$settings$ensembleRepeats,
      " cross-fitted estimate",
      if (x$settings$ensembleRepeats == 1) ".\n" else "s.\n",
      sep = ""
    )
  }
  if (isTRUE(x$prefilter$applied)) {
    cat(
      "Selected Score.Diff prefilter: ",
      format(x$prefilter$selectedScoreDiff), ".\n",
      sep = ""
    )
  } else {
    cat(
      "Score.Diff prefilter tuning was not applied: ",
      x$prefilter$assessment$reason, ".\n",
      sep = ""
    )
  }
  if (!is.null(x$recommendedRadial)) {
    cat("Recommended radial candidate: ", radial.index[[1]], ".\n", sep = "")
  }
  compact.columns <- intersect(
    c(
      "index", "kernel", "cost", "gamma", "interHits", "intraHits",
      "achievedFDR", "interCorrelation", "intraCorrelation",
      "interTailCorrelation", "intraTailCorrelation",
      "worstClassCorrelation", "minimumCorrelationRequired",
      "selectionBasis", "eligible", "recommended",
      "recommendedRadial"
    ),
    names(x$candidates)
  )
  print(x$candidates[, compact.columns, drop = FALSE], ...)
  cat("Full candidate audit: $candidates\n")
  invisible(x)
}

candidateThresholds <- function(thresholds) {
  if (is.numeric(thresholds) && length(thresholds) == 1) {
    return(list(inter = as.numeric(thresholds), intra = as.numeric(thresholds)))
  }
  if (is.list(thresholds) && !is.null(thresholds$globalThresh)) {
    value <- as_scalar_numeric(thresholds$globalThresh)
    return(list(inter = value, intra = value))
  }
  list(
    inter = if (is.list(thresholds)) {
      as_scalar_numeric(thresholds$interThresh)
    } else {
      NA_real_
    },
    intra = if (is.list(thresholds)) {
      as_scalar_numeric(thresholds$intraThresh)
    } else {
      NA_real_
    }
  )
}

resolveDatasetComplexity <- function(datTab,
                                     complexity = "auto",
                                     complexityBreaks = c(20, 200)) {
  complexity <- match.arg(complexity, c("auto", "small", "medium", "large"))
  if (length(complexityBreaks) != 2 ||
      any(!is.finite(complexityBreaks)) ||
      any(complexityBreaks < 1) ||
      any(complexityBreaks != as.integer(complexityBreaks)) ||
      complexityBreaks[[1]] >= complexityBreaks[[2]]) {
    stop(
      "complexityBreaks must contain two increasing positive integers.",
      call. = FALSE
    )
  }
  required <- c("Acc.1", "Acc.2", "Decoy", "Score.Diff", "xlinkClass")
  missing.columns <- setdiff(required, names(datTab))
  if (length(missing.columns) > 0) {
    stop(
      "Dataset complexity requires column(s): ",
      paste(missing.columns, collapse = ", "),
      call. = FALSE
    )
  }

  target.rows <- datTab[
    !is.na(datTab$Decoy) & datTab$Decoy == "Target",
    ,
    drop = FALSE
  ]
  raw.proteins <- unique(c(
    as.character(target.rows$Acc.1),
    as.character(target.rows$Acc.2)
  ))
  raw.proteins <- raw.proteins[!is.na(raw.proteins) & nzchar(raw.proteins)]

  plausible.csms <- target.rows[
    !is.na(target.rows$Score.Diff) & target.rows$Score.Diff > 10 &
      !is.na(target.rows$xlinkClass) &
      grepl("^(intraProtein|interProtein)", target.rows$xlinkClass),
    ,
    drop = FALSE
  ]
  plausible.intra.csms <- plausible.csms[
    plausible.csms$xlinkClass == "intraProtein",
    ,
    drop = FALSE
  ]
  intra.proteins <- unique(c(
    as.character(plausible.intra.csms$Acc.1),
    as.character(plausible.intra.csms$Acc.2)
  ))
  intra.proteins <- intra.proteins[
    !is.na(intra.proteins) & nzchar(intra.proteins)
  ]

  protein.support <- plausible.csms %>%
    dplyr::mutate(.csmRow = dplyr::row_number()) %>%
    tidyr::pivot_longer(
      cols = c("Acc.1", "Acc.2"),
      names_to = ".peptide",
      values_to = ".protein"
    ) %>%
    dplyr::mutate(.protein = as.character(.data$.protein)) %>%
    dplyr::filter(!is.na(.data$.protein), nzchar(.data$.protein)) %>%
    dplyr::distinct(.data$.csmRow, .data$.protein) %>%
    dplyr::count(.data$.protein, name = "highScoringCSMs") %>%
    dplyr::arrange(dplyr::desc(.data$highScoringCSMs), .data$.protein)
  protein.count <- nrow(protein.support)
  dominance.ratio <- if (protein.count >= 2) {
    protein.support$highScoringCSMs[[1]] /
      protein.support$highScoringCSMs[[2]]
  } else if (protein.count == 1) {
    Inf
  } else {
    NA_real_
  }
  dominance.override <- complexity == "auto" && protein.count >= 2 &&
    protein.support$highScoringCSMs[[1]] >
      100 * protein.support$highScoringCSMs[[2]]

  selected <- if (complexity != "auto") {
    complexity
  } else if (dominance.override) {
    "small"
  } else if (protein.count <= complexityBreaks[[1]]) {
    "small"
  } else if (protein.count <= complexityBreaks[[2]]) {
    "medium"
  } else {
    "large"
  }

  list(
    requested = complexity,
    selected = selected,
    proteinCount = protein.count,
    intraProteinCount = length(intra.proteins),
    rawProteinCount = length(raw.proteins),
    highScoringCSMCount = nrow(plausible.csms),
    highScoringIntraCSMCount = nrow(plausible.intra.csms),
    dominantProteinRatio = dominance.ratio,
    dominanceOverride = dominance.override,
    evidenceCriteria = list(
      scoreDiffGreaterThan = 10,
      xlinkClassPattern = "^(intraProtein|interProtein)",
      decoyClass = "Target",
      dominanceRatioGreaterThan = 100
    ),
    breaks = stats::setNames(
      as.integer(complexityBreaks),
      c("smallMax", "mediumMax")
    ),
    rowCount = nrow(datTab)
  )
}

complexityFeatureProfile <- function(complexity, datTab) {
  complexity <- match.arg(complexity, c("small", "medium", "large"))
  core <- c("Score.Diff", "percMatched", "massError", "z", "CSMsupport")
  features <- switch(
    complexity,
    small = core,
    medium = c(core, "xlinkClass"),
    large = c(core, "URPsupport", "xlinkClass")
  )
  cleavage.features <- intersect(
    c("Perc.Bond.Cleavage.1", "Perc.Bond.Cleavage.2"),
    names(datTab)
  )
  c(features, cleavage.features)
}

#' Plot SVM hyperparameter-tuning results
#'
#' Creates the faceted diagnostic plot formerly printed automatically by
#' `trainCrosslinkScore()`. Linear and radial/gamma model families occupy
#' separate facets, and color denotes SVM cost. The emphasized curve is the
#' best-attainable envelope: for each FDR allowance, it shows the greatest hit
#' count observed at or below that FDR. This removes dominated zigzags without
#' statistically smoothing or inventing values. Weak candidates are retained so
#' failed or unstable model families remain visible during inspection.
#'
#' @param training Result returned by `trainCrosslinkScore()`, or the model list
#'   returned by `tuneSVM()`.
#' @param targetER Desired FDR shown by the vertical reference line. By default,
#'   uses the value stored in a `trainCrosslinkScore()` result.
#' @param maxFDR Largest FDR value displayed.
#' @param linkClass Plot `"inter"` or `"intra"` protein crosslinks.
#' @param showRaw Show the raw empirical FDR-versus-hit path faintly behind the
#'   best-attainable envelope.
#' @return A `ggplot2` plot.
#' @export
plotSVMTuning <- function(training,
                          targetER = NULL,
                          maxFDR = 0.05,
                          linkClass = c("inter", "intra"),
                          showRaw = TRUE) {
  linkClass <- match.arg(linkClass)

  if (inherits(training, "touchstone_training")) {
    models <- training$models
    if (is.null(targetER)) {
      targetER <- training$settings$targetER
    }
  } else if (is.list(training)) {
    models <- training
  } else {
    stop(
      "training must be a trainCrosslinkScore() result or tuneSVM() model list.",
      call. = FALSE
    )
  }

  if (is.null(targetER)) {
    targetER <- 0.01
  }
  if (length(maxFDR) != 1 || !is.finite(maxFDR) || maxFDR <= 0) {
    stop("maxFDR must be one positive, finite number.", call. = FALSE)
  }

  fdr.column <- paste0("fdr.", linkClass)
  hit.column <- linkClass

  plot.data <- purrr::imap_dfr(models, function(model, index) {
    required <- c("errorTable", "kernel", "cost", "gamma")
    if (!all(required %in% names(model)) ||
        !all(c(fdr.column, hit.column) %in% names(model$errorTable))) {
      stop(
        "Every candidate must contain model settings and an FDR error table.",
        call. = FALSE
      )
    }

    model.label <- if (identical(model$kernel, "linear")) {
      "linear"
    } else {
      paste0("radial (gamma = ", format(model$gamma), ")")
    }
    model.cost <- model$cost

    model$errorTable %>%
      dplyr::transmute(
        candidate = index,
        model = model.label,
        cost = factor(model.cost),
        fdr = .data[[fdr.column]],
        hits = .data[[hit.column]]
      )
  }) %>%
    filter(is.finite(.data$fdr), is.finite(.data$hits),
           .data$fdr >= 0, .data$fdr <= maxFDR)

  if (nrow(plot.data) == 0) {
    stop("No finite FDR-versus-hit values fall within maxFDR.", call. = FALSE)
  }

  plot.data$model <- factor(plot.data$model, levels = unique(plot.data$model))

  frontier.data <- plot.data %>%
    group_by(.data$candidate, .data$model, .data$cost, .data$fdr) %>%
    summarize(hits = max(.data$hits), .groups = "drop") %>%
    arrange(.data$candidate, .data$fdr) %>%
    group_by(.data$candidate) %>%
    mutate(hits = cummax(.data$hits)) %>%
    ungroup()

  result <- ggplot2::ggplot(
    frontier.data,
    ggplot2::aes(x = .data$fdr, y = .data$hits,
                 color = .data$cost, group = .data$candidate)
  )

  if (showRaw) {
    result <- result +
      ggplot2::geom_line(
        data = plot.data,
        linewidth = 0.45,
        alpha = 0.25
      )
  }

  result +
    ggplot2::geom_step(linewidth = 1.1, direction = "hv") +
    ggplot2::geom_vline(xintercept = targetER, color = "red") +
    ggplot2::scale_color_viridis_d(option = "C", name = "Cost") +
    ggplot2::facet_grid(rows = ggplot2::vars(.data$model), scales = "free_y") +
    ggplot2::labs(
      x = paste0(toupper(linkClass), "-protein FDR"),
      y = paste0(toupper(linkClass), "-protein crosslinks")
    ) +
    ggplot2::theme_bw()
}

#' Plot classifier score against a reference score
#'
#' Provides a compact visual diagnostic for checking whether a trained score
#' behaves sensibly relative to `Score.Diff`. Points are colored by target/decoy
#' status and faceted into inter- and intra-protein matches. Training-result
#' plots identify the candidate and kernel in the title and report its
#' hyperparameters, eligibility, recommendation status, and correlation check
#' in the subtitle. The returned `ggplot` can be extended with additional
#' ggplot2 layers.
#'
#' @param x A result from [trainCrosslinkScore()], a result from
#'   [prepareCrosslinkResults()], or a scored data frame.
#' @param model For a training result, `"selected"` or `"linear"`, `"radial"`,
#'   a numeric candidate index, or a vector of candidate indices or model names
#'   to compare in columns.
#' @param classifier Score column to plot on the x-axis. Defaults to the trained
#'   or prepared classifier when available, otherwise `"SVM.score"`.
#' @param referenceScore Score column to plot on the y-axis.
#' @param alpha Point opacity.
#' @param pointSize Point size.
#' @return A `ggplot2` plot.
#' @export
plotScoreCorrelation <- function(x,
                                 model = "selected",
                                 classifier = NULL,
                                 referenceScore = "Score.Diff",
                                 alpha = 0.5,
                                 pointSize = 1) {
  plot.title <- NULL
  plot.subtitle <- NULL
  multiple.models <- inherits(x, "touchstone_training") && length(model) > 1
  if (multiple.models) {
    resolved.models <- lapply(as.list(model), function(requested.model) {
      resolveCrosslinkFit(x, requested.model)
    })
    candidate.labels <- vapply(resolved.models, function(resolved) {
      model.info <- resolved$model
      candidate <- x$candidates[
        x$candidates$index == model.info$index,
        ,
        drop = FALSE
      ]
      details <- c(
        model.info$kernel,
        paste0("cost ", format(model.info$cost))
      )
      if (identical(model.info$kernel, "radial") &&
          !is.null(model.info$gamma) && is.finite(model.info$gamma)) {
        details <- c(details, paste0("gamma ", format(model.info$gamma)))
      }
      if (nrow(candidate) == 1 && "eligible" %in% names(candidate)) {
        details <- c(details, if (isTRUE(candidate$eligible)) {
          "eligible"
        } else {
          "ineligible"
        })
      }
      if (nrow(candidate) == 1 &&
          all(c("worstClassCorrelation", "minimumCorrelationRequired") %in%
              names(candidate))) {
        details <- c(
          details,
          paste0(
            "corr ",
            format(round(candidate$worstClassCorrelation, 3), nsmall = 3),
            "/",
            format(round(candidate$minimumCorrelationRequired, 3), nsmall = 3)
          )
        )
      }
      paste0(
        "Candidate ", model.info$index, "\n",
        paste(details, collapse = ", ")
      )
    }, character(1))
    plot.data <- purrr::map2_dfr(
      resolved.models,
      candidate.labels,
      function(resolved, candidate.label) {
        candidate.data <- resolved$fit$CSMs
        if (is.null(candidate.data)) {
          candidate.data <- resolved$fit$scoredCSMs
        }
        dplyr::mutate(candidate.data, .candidate = candidate.label)
      }
    )
    plot.data$.candidate <- factor(
      plot.data$.candidate,
      levels = unique(candidate.labels)
    )
    default.classifier <- x$settings$scoreName
    plot.title <- "Touchstone candidate comparison"
    plot.subtitle <- "Facet labels show kernel, hyperparameters, eligibility, and correlation/required minimum"
  } else if (inherits(x, "touchstone_results")) {
    plot.data <- x$data
    default.classifier <- x$settings$classifier
    model.info <- x$model
    if (!is.null(model.info$index)) {
      plot.title <- paste0(
        "Touchstone candidate ", model.info$index, ": ",
        model.info$kernel, " SVM"
      )
      details <- c(paste0("cost ", format(model.info$cost)))
      if (identical(model.info$kernel, "radial") &&
          !is.null(model.info$gamma) && is.finite(model.info$gamma)) {
        details <- c(details, paste0("gamma ", format(model.info$gamma)))
      }
      if (!is.null(x$summarizationLevel)) {
        details <- c(details, paste0("level ", x$summarizationLevel))
      }
      plot.subtitle <- paste(details, collapse = "; ")
    }
  } else {
    resolved <- resolveCrosslinkFit(x, model)
    plot.data <- resolved$fit$CSMs
    if (is.null(plot.data)) {
      plot.data <- resolved$fit$scoredCSMs
    }
    default.classifier <- resolved$settings$scoreName
    if (inherits(x, "touchstone_training")) {
      model.info <- resolved$model
      candidate <- x$candidates[
        x$candidates$index == model.info$index,
        ,
        drop = FALSE
      ]
      plot.title <- paste0(
        "Touchstone candidate ", model.info$index, ": ",
        model.info$kernel, " SVM"
      )
      details <- c(paste0("cost ", format(model.info$cost)))
      if (identical(model.info$kernel, "radial") &&
          !is.null(model.info$gamma) && is.finite(model.info$gamma)) {
        details <- c(details, paste0("gamma ", format(model.info$gamma)))
      }
      if (nrow(candidate) == 1 && "eligible" %in% names(candidate)) {
        details <- c(details, if (isTRUE(candidate$eligible)) {
          "eligible"
        } else {
          "ineligible"
        })
      }
      if (nrow(candidate) == 1 && isTRUE(candidate$recommended)) {
        details <- c(details, "recommended linear")
      }
      if (nrow(candidate) == 1 && isTRUE(candidate$recommendedRadial)) {
        details <- c(details, "recommended radial")
      }
      if (nrow(candidate) == 1 &&
          all(c("worstClassCorrelation", "minimumCorrelationRequired") %in%
              names(candidate))) {
        details <- c(
          details,
          paste0(
            "worst correlation ",
            format(round(candidate$worstClassCorrelation, 3), nsmall = 3),
            " (minimum ",
            format(round(candidate$minimumCorrelationRequired, 3), nsmall = 3),
            ")"
          )
        )
      }
      plot.subtitle <- paste(details, collapse = "; ")
    }
  }

  if (is.null(classifier)) {
    classifier <- default.classifier
  }
  if (is.null(classifier)) {
    classifier <- "SVM.score"
  }
  classifier <- .classifierName(rlang::enquo(classifier))
  referenceScore <- .classifierName(rlang::enquo(referenceScore))
  if (is.null(plot.title)) {
    plot.title <- paste0(classifier, " versus ", referenceScore)
  }

  required <- c(classifier, referenceScore, "Decoy", "xlinkClass")
  missing.columns <- setdiff(required, names(plot.data))
  if (length(missing.columns) > 0) {
    stop(
      "Score-correlation plot data are missing required column(s): ",
      paste(missing.columns, collapse = ", "),
      call. = FALSE
    )
  }
  if (length(alpha) != 1 || !is.finite(alpha) || alpha < 0 || alpha > 1) {
    stop("alpha must be one finite number between 0 and 1.", call. = FALSE)
  }
  if (length(pointSize) != 1 || !is.finite(pointSize) || pointSize <= 0) {
    stop("pointSize must be one positive, finite number.", call. = FALSE)
  }

  result <- ggplot2::ggplot(
    plot.data,
    ggplot2::aes(
      x = .data[[classifier]],
      y = .data[[referenceScore]],
      color = .data$Decoy
    )
  ) +
    ggplot2::geom_point(alpha = alpha, size = pointSize, na.rm = TRUE)

  result <- if (multiple.models) {
    result + ggplot2::facet_grid(
      rows = ggplot2::vars(.data$xlinkClass),
      cols = ggplot2::vars(.data$.candidate)
    )
  } else {
    result + ggplot2::facet_grid(rows = ggplot2::vars(.data$xlinkClass))
  }

  result +
    ggplot2::labs(
      title = plot.title,
      subtitle = plot.subtitle,
      x = classifier,
      y = referenceScore,
      color = "Decoy"
    ) +
    ggplot2::theme_bw()
}

as_scalar_numeric <- function(x, default = NA_real_) {
  if (is.null(x) || length(x) == 0) {
    return(default)
  }

  x <- suppressWarnings(as.numeric(x[1]))

  if (is.na(x) || is.nan(x) || !is.finite(x)) {
    return(default)
  }

  x
}

safeScoreCorrelation <- function(x, y, method = "spearman") {
  complete <- is.finite(x) & is.finite(y)
  x <- x[complete]
  y <- y[complete]
  if (length(x) < 3 || length(unique(x)) < 2 || length(unique(y)) < 2) {
    return(NA_real_)
  }
  suppressWarnings(stats::cor(x, y, method = method))
}

summarizeScoreBehavior <- function(datTab,
                                   scoreName = "SVM.score",
                                   referenceScore = "Score.Diff") {
  required <- c(scoreName, referenceScore, "Decoy", "xlinkClass")
  missing.columns <- setdiff(required, names(datTab))
  if (length(missing.columns) > 0) {
    stop(
      "Candidate score diagnostics require column(s): ",
      paste(missing.columns, collapse = ", "),
      call. = FALSE
    )
  }
  score <- as.numeric(datTab[[scoreName]])
  reference <- as.numeric(datTab[[referenceScore]])
  decoy <- as.character(datTab$Decoy)
  link.class <- as.character(datTab$xlinkClass)
  target.inter <- decoy == "Target" &
    !is.na(link.class) & grepl("^interProtein", link.class)
  target.intra <- decoy == "Target" & link.class == "intraProtein"

  class.correlation <- function(rows) {
    complete <- rows & is.finite(score) & is.finite(reference)
    class.score <- score[complete]
    class.reference <- reference[complete]
    n <- length(class.score)
    tail.n <- floor(n / 2)
    tail.rows <- if (tail.n > 0) {
      order(class.reference, decreasing = TRUE)[seq_len(tail.n)]
    } else {
      integer()
    }
    list(
      full = safeScoreCorrelation(class.score, class.reference),
      tail = safeScoreCorrelation(
        class.score[tail.rows], class.reference[tail.rows]
      ),
      n = n
    )
  }

  inter <- class.correlation(target.inter)
  intra <- class.correlation(target.intra)
  available.correlations <- c(
    inter$full, intra$full, inter$tail, intra$tail
  )
  available.correlations <- available.correlations[
    is.finite(available.correlations)
  ]
  correlation.available <- length(available.correlations) > 0

  tibble::tibble(
    interCorrelation = inter$full,
    intraCorrelation = intra$full,
    interTailCorrelation = inter$tail,
    intraTailCorrelation = intra$tail,
    interCorrelationN = inter$n,
    intraCorrelationN = intra$n,
    worstClassCorrelation = if (correlation.available) {
      min(available.correlations)
    } else {
      NA_real_
    },
    correlationAvailable = correlation.available
  )
}

selectSVMCandidates <- function(candidates, recoveryFraction = 0.9) {
  required <- c(
    "index", "kernel", "cost", "gamma", "interHits", "intraHits",
    "interTargetFDRReached", "intraTargetFDRReached",
    "worstClassCorrelation", "eligible"
  )
  if (!all(required %in% names(candidates))) {
    stop("Candidate table is missing columns required for selection.",
         call. = FALSE)
  }
  if (length(recoveryFraction) != 1 || !is.finite(recoveryFraction) ||
      recoveryFraction <= 0 || recoveryFraction > 1) {
    stop("recoveryFraction must be greater than 0 and no greater than 1.",
         call. = FALSE)
  }

  candidates <- candidates %>%
    dplyr::group_by(.data$kernel) %>%
    dplyr::mutate(
      selectionBasis = if (any(
        .data$eligible & .data$interTargetFDRReached & .data$interHits > 0
      )) {
        "inter"
      } else {
        "intra"
      },
      recoveryHits = dplyr::case_when(
        .data$selectionBasis == "inter" & .data$interTargetFDRReached ~
          .data$interHits,
        .data$selectionBasis == "intra" & .data$intraTargetFDRReached ~
          .data$intraHits,
        TRUE ~ NA_real_
      ),
      bestRecoveryHits = if (any(.data$eligible)) {
        max(.data$recoveryHits[.data$eligible], na.rm = TRUE)
      } else {
        NA_real_
      },
      recoveryRelativeToBest = dplyr::if_else(
        .data$eligible & is.finite(.data$bestRecoveryHits) &
          .data$bestRecoveryHits > 0,
        .data$recoveryHits / .data$bestRecoveryHits,
        NA_real_
      ),
      nearBestRecovery = .data$eligible &
        !is.na(.data$recoveryRelativeToBest) &
        .data$recoveryRelativeToBest >= recoveryFraction
    ) %>%
    dplyr::ungroup()

  near.best.models <- candidates %>%
    dplyr::filter(.data$nearBestRecovery) %>%
    dplyr::arrange(
      dplyr::desc(.data$worstClassCorrelation),
      .data$gamma,
      .data$cost
    )

  family.best <- near.best.models %>%
    dplyr::group_by(.data$kernel) %>%
    dplyr::slice_head(n = 1) %>%
    dplyr::ungroup()

  recommended.index <- family.best$index[family.best$kernel == "linear"]
  if (length(recommended.index) == 0) recommended.index <- NA_integer_
  recommended.radial.index <- family.best$index[family.best$kernel == "radial"]
  if (length(recommended.radial.index) == 0) {
    recommended.radial.index <- NA_integer_
  }

  candidates <- candidates %>%
    dplyr::mutate(
      recommended = if (is.na(recommended.index)) {
        FALSE
      } else {
        .data$index == recommended.index
      },
      recommendedRadial = if (is.na(recommended.radial.index)) {
        FALSE
      } else {
        .data$index == recommended.radial.index
      }
    )

  list(
    candidates = candidates,
    recommended = recommended.index,
    recommendedRadial = recommended.radial.index
  )
}

assessScoreDiffPrefilter <- function(datTab,
                                     min.total = 500,
                                     min.target = 50,
                                     min.decoy = 50) {
  required <- c("Score.Diff", "Decoy2")
  missing.columns <- setdiff(required, names(datTab))
  if (length(missing.columns) > 0) {
    return(list(
      eligible = FALSE,
      reason = paste0(
        "missing required column(s): ",
        paste(missing.columns, collapse = ", ")
      ),
      total = nrow(datTab),
      target = NA_integer_,
      decoy = NA_integer_,
      minimums = c(total = min.total, target = min.target, decoy = min.decoy)
    ))
  }
  class.values <- as.character(datTab$Decoy2)
  n.target <- sum(class.values == "Target", na.rm = TRUE)
  n.decoy <- sum(class.values == "Decoy", na.rm = TRUE)
  eligible <- nrow(datTab) >= min.total && n.target >= min.target &&
    n.decoy >= min.decoy
  reason <- if (eligible) {
    "sufficient target and decoy CSMs"
  } else {
    paste0(
      "insufficient CSMs for prefilter comparison (observed total/target/decoy ",
      nrow(datTab), "/", n.target, "/", n.decoy,
      "; required ", min.total, "/", min.target, "/", min.decoy, ")"
    )
  }
  list(
    eligible = eligible,
    reason = reason,
    total = nrow(datTab),
    target = n.target,
    decoy = n.decoy,
    minimums = c(total = min.total, target = min.target, decoy = min.decoy)
  )
}



#' Performs hyperparamter optimziation for SVM model building by calling `tuneSVM.helper()`
#' across the specified grid of cost and gamma values.
#'
#' @param datTab Parsed CLMS search results
#' @param params Character vector specifying names of the features in `datTab` used to train model.
#' @param scoreName Name for the new scoring function.
#' @param scalingFactor An integer k. The multiple by which the decoy database
#'   is larger than the target database. Defaults to the value established for
#'   the current analysis by [setDecoyScalingFactor()].
#' @param targetER Desired FDR for classification of CSMs
#' @param sampleNo Size of the training dataset (integer).
#' @param cost_values Numeric vector of cost values used for hyperparameter tuning of the SVM model
#' @param gamma_values Numeric vector of gamma values used only for radial kernels.
#' @param kernels Character vector of kernels to evaluate. Defaults to
#'   `"linear"`. Include `"radial"` for experimental comparison.
#' @param seed Integer seed used to make cross-fitting reproducible.
#' @param splitBy Character vector naming columns whose rows must remain together
#'   during cross-fitting.
#' @param trainingRows Optional logical vector selecting rows eligible for SVM
#'   fitting. Every row in `datTab` is still scored.
#' @param workers Maximum concurrent fits on one host. Defaults to four in
#'   noninteractive Linux and macOS runs with a fixed seed, subject to the
#'   SGE or Slurm CPU allocation. Otherwise defaults to one. Use 1 for serial
#'   execution. Explicit parallel requests require a fixed seed and Rscript.
#' @param fastLinear Use direct linear decision scores for dense binary SVMs.
#'   Defaults to TRUE. Set to FALSE for standard prediction. Rounding can affect ties.
#'   Other kernels continue to use the standard prediction method.
#' @param verbose Print training diagnostics.
#' @param compact Retain candidate scores and audit information without
#'   duplicating the complete CSM and URP tables. Used by
#'   [trainCrosslinkScore()] to reduce memory use during tuning.
#' @seealso [trainCrosslinkScore()], [tuneSVM.helper()], [buildSVM()]
#' @returns A list containing all of the SVM models at different cost and gamma values.
#' @export
tuneSVM <- function(datTab,
                    params = params.best,
                    scoreName="SVM.score",
                    scalingFactor = the$decoyScalingFactor,
                    targetER = 0.01,
                    sampleNo = 20000,
                    cost_values = c(0.001, 0.01, 0.1, 1, 10),
                    gamma_values = c(0.001, 0.01, 0.05, 0.1),
                    kernels = "linear",
                    seed = 1,
                    splitBy = NULL,
                    trainingRows = NULL,
                    compact = FALSE,
                    verbose = FALSE,
                    workers = 4L,
                    fastLinear = TRUE) {
  if (missing(workers)) workers <- if (is.null(seed)) 1L else defaultWorkers(workers)
  workers <- trainingWorkers(workers, seed)
  param_grid <- makeSVMParameterGrid(
    cost_values = cost_values,
    gamma_values = gamma_values,
    kernels = kernels
  )

  tuned <- trainingMap(seq_len(nrow(param_grid)), workers, function(i) {
    tuneSVM.helper(datTab=datTab,
                   targetER=targetER,
                   params=params,
                   scoreName=scoreName,
                   scalingFactor = scalingFactor,
                   sampleNo = sampleNo,
                   cost = param_grid$cost[i], gamma = param_grid$gamma[i],
                   kernel = param_grid$kernel[i],
                   seed = seed,
                   splitBy = splitBy,
                   trainingRows = trainingRows,
                   compact = compact,
                   fastLinear = fastLinear,
                   verbose = verbose)
  })
  return(tuned)
}

makeSVMParameterGrid <- function(cost_values,
                                 gamma_values,
                                 kernels = "linear") {
  kernels <- match.arg(kernels, c("linear", "radial"), several.ok = TRUE)

  param_grid <- tibble::tibble()
  if ("linear" %in% kernels) {
    param_grid <- dplyr::bind_rows(
      param_grid,
      tibble::tibble(
        cost = cost_values,
        gamma = NA_real_,
        kernel = "linear"
      )
    )
  }
  if ("radial" %in% kernels) {
    param_grid <- dplyr::bind_rows(
      param_grid,
      tidyr::expand_grid(
        cost = cost_values,
        gamma = gamma_values,
        kernel = "radial"
      )
    )
  }

  param_grid
}

#' Helper function called by `tuneSVM()` that in turn calls `buildSVM()` and
#' calculates intermediate values in determining the objective functions used
#' for optimization. Namely, the errorTable generated by `generateErrorTable.sep()`
#' that reports number of interProtein and intraProtein crosslinks by FDR threshold.
#'
#' @param datTab Parsed CLMS search results
#' @param params Character vector specifying names of the features in `datTab` used to train model.
#' @param scoreName Name for the new scoring function.
#' @param scalingFactor An integer k. The multiple by which the decoy database
#'   is larger than the target database. Defaults to the value established for
#'   the current analysis by [setDecoyScalingFactor()].
#' @param targetER Desired FDR for classification of URPss
#' @param sampleNo Size of the training dataset (integer).
#' @param cost Cost value passed to `e1071::svm()`
#' @param gamma Gamma value passed to `e1071::svm()`
#' @param kernel Kernel value passed to `e1071::svm()`
#' @param seed Integer seed used to make cross-fitting reproducible.
#' @param splitBy Character vector naming columns whose rows must remain together
#'   during cross-fitting.
#' @param trainingRows Optional logical vector selecting rows eligible for SVM
#'   fitting. Every row in `datTab` is still scored.
#' @param fastLinear Use direct linear decision scores for dense binary SVMs.
#'   Defaults to TRUE. Set to FALSE for standard prediction. Rounding can affect ties.
#'   Other kernels continue to use the standard prediction method.
#' @param verbose Print training diagnostics.
#' @param compact Return a memory-efficient candidate containing its score
#'   vector and audit data instead of complete duplicated CSM and URP tables.
#' @seealso [trainCrosslinkScore()], [tuneSVM()], [buildSVM()]
#' @returns A list containing the trained data at CSM and URP levels, score thresholds
#' for the targetER, the error table and some other information used for tuning.
#' @export
tuneSVM.helper <- function(datTab,
                           targetER=0.01,
                           params=params.best,
                           scoreName="SVM.score",
                           scalingFactor = the$decoyScalingFactor,
                           sampleNo = 20000,
                           cost = 1,
                           gamma = NA_real_,
                           kernel = "linear",
                           seed = 1,
                           splitBy = NULL,
                           trainingRows = NULL,
                           compact = FALSE,
                           verbose = FALSE,
                           fastLinear = TRUE) {
  kernel <- match.arg(kernel, c("linear", "radial"))
  if (kernel == "radial" &&
      (length(gamma) != 1 || !is.finite(gamma) || gamma <= 0)) {
    stop("gamma must be positive and finite for a radial SVM.", call. = FALSE)
  }
  svm.args <- list(
    datTab = datTab,
    params = params,
    scoreName = scoreName,
    sampleNo = sampleNo,
    showTab = FALSE,
    seed = seed,
    splitBy = splitBy,
    trainingRows = trainingRows,
    verbose = verbose,
    fastLinear = fastLinear,
    cost = cost,
    kernel = kernel
  )
  if (kernel == "radial") {
    svm.args$gamma <- gamma
  }
  datTab.csm <- do.call(buildSVM, svm.args)
  datTab.urp <- do.call(
    bestResPair,
    list(datTab = datTab.csm, classifier = scoreName)
  )
  datTab.urp.thresh <- findSeparateThresholdsModelled(datTab.urp,
                                                      targetER = targetER,
                                                      scalingFactor = scalingFactor,
                                                      plot = F,
                                                      classifier = scoreName)
  numHits <- classifyDataset(
    datTab.urp,
    datTab.urp.thresh,
    classifier = scoreName
  ) %>%
    removeDecoys() %>%
    count(.data$xlinkClass)
  intraHits = numHits[numHits$xlinkClass=="intraProtein", "n"][[1]]
  interHits = numHits[numHits$xlinkClass=="interProtein", "n"][[1]]
  if (length(intraHits)==0) {intraHits <- 0}
  if (length(interHits)==0) {interHits <- 0}
  errorTable <- generateErrorTable.sep(
    datTab.urp,
    classifier = scoreName,
    scalingFactor = scalingFactor
  )
  inter.integral <- errorTable %>%
    filter(dplyr::between(.data$fdr.inter, 0.01, 0.05)) %>%
    summarize(inter.sum = sum(.data$inter), n= n(), inter.int = .data$inter.sum / n) %>%
    pull(.data$inter.int)
  top.inter.csms <- datTab.csm %>%
    filter(.data$Decoy == "Target",
           grepl("^interProtein", as.character(.data$xlinkClass))) %>%
    arrange(desc(.data$Score.Diff))
  top.inter.csms <- dplyr::slice_head(
    top.inter.csms,
    n = floor(nrow(top.inter.csms) / 2)
  )
  correlation_score <- if (nrow(top.inter.csms) >= 2) {
    100 * stats::cor(
      top.inter.csms$Score.Diff,
      top.inter.csms[[scoreName]],
      method = "spearman"
    )
  } else {
    NA_real_
  }

  achieved.fdr <- tryCatch(
    as_scalar_numeric(calculateFDR(
      datTab.urp,
      threshold = datTab.urp.thresh,
      classifier = scoreName,
      scalingFactor = scalingFactor
    )),
    error = function(e) NA_real_
  )
  score.diagnostics <- summarizeScoreBehavior(
    datTab.csm,
    scoreName = scoreName
  )

  normalized.training.rows <- normalizeTrainingRows(trainingRows, nrow(datTab))
  result <- list("CSMs" = datTab.csm,
       "URPs" = datTab.urp,
       "thresh" = datTab.urp.thresh,
       "intraHits" = intraHits,
       "interHits" = interHits,
       "errorTable" = errorTable,
       "interInt" = inter.integral,
       "corScore" = correlation_score,
       "cost" = cost,
       "gamma" = gamma,
       "kernel" = kernel,
       "achievedFDR" = achieved.fdr,
       "scoreDiagnostics" = score.diagnostics,
       "sd.thresh" = min(datTab$Score.Diff[normalized.training.rows]),
       "trainingRowCount" = sum(normalized.training.rows),
       "scoredRowCount" = nrow(datTab),
       "params" = params)
  if (isTRUE(compact)) {
    result$score <- datTab.csm[[scoreName]]
    result$CSMs <- NULL
    result$URPs <- NULL
  }
  result
}

materializeSVMFit <- function(fit, datTab, scoreName = "SVM.score") {
  if (!is.null(fit$CSMs)) return(fit)
  if (is.null(fit$score) || length(fit$score) != nrow(datTab)) {
    stop(
      "The compact candidate cannot be reconstructed from the source CSMs.",
      call. = FALSE
    )
  }
  fit$CSMs <- datTab
  fit$CSMs[[scoreName]] <- fit$score
  fit$URPs <- do.call(
    bestResPair,
    list(datTab = fit$CSMs, classifier = scoreName)
  )
  fit
}

ensembleRecommendedSVMFit <- function(fit,
                                      datTab,
                                      params,
                                      scoreName,
                                      scalingFactor,
                                      targetER,
                                      sampleNo,
                                      seed,
                                      ensembleRepeats,
                                      splitBy,
                                      trainingRows,
                                      verbose = FALSE,
                                      workers = 1L,
                                      fastLinear = TRUE) {
  ensembleRepeats <- as.integer(ensembleRepeats)
  fit <- materializeSVMFit(fit, datTab, scoreName = scoreName)
  seeds <- if (ensembleRepeats == 1) {
    seed
  } else {
    seed + seq.int(0L, ensembleRepeats - 1L)
  }
  fit$ensemble <- list(
    repeats = ensembleRepeats,
    seeds = seeds,
    aggregation = "mean"
  )
  if (ensembleRepeats == 1) return(fit)

  score.repeats <- vector("list", ensembleRepeats)
  score.repeats[[1]] <- fit$CSMs[[scoreName]]
  svm.args <- list(
    datTab = datTab,
    params = params,
    scoreName = scoreName,
    sampleNo = sampleNo,
    showTab = FALSE,
    splitBy = splitBy,
    trainingRows = trainingRows,
    verbose = verbose,
    fastLinear = fastLinear,
    cost = fit$cost,
    kernel = fit$kernel
  )
  if (identical(fit$kernel, "radial")) svm.args$gamma <- fit$gamma

  # Seed one was already scored during tuning.
  score.repeats[-1L] <- trainingMap(seeds[-1L], workers, function(s) {
    svm.args$seed <- s
    scored <- do.call(buildSVM, svm.args)
    scored[[scoreName]]
  })
  score.matrix <- do.call(cbind, score.repeats)
  averaged.score <- rowMeans(score.matrix, na.rm = TRUE)
  if (any(!is.finite(averaged.score))) {
    stop("Ensemble scoring produced a non-finite averaged score.",
         call. = FALSE)
  }

  scored.csms <- datTab
  scored.csms[[scoreName]] <- averaged.score
  scored.urps <- do.call(
    bestResPair,
    list(datTab = scored.csms, classifier = scoreName)
  )
  thresholds <- findSeparateThresholdsModelled(
    scored.urps,
    targetER = targetER,
    scalingFactor = scalingFactor,
    plot = FALSE,
    classifier = scoreName
  )
  classified <- classifyDataset(
    scored.urps,
    thresholds,
    classifier = scoreName
  ) %>%
    removeDecoys() %>%
    dplyr::count(.data$xlinkClass)
  class.hits <- function(pattern) {
    value <- classified %>%
      dplyr::filter(grepl(pattern, as.character(.data$xlinkClass))) %>%
      dplyr::summarise(n = sum(.data$n)) %>%
      dplyr::pull(.data$n)
    if (length(value) == 0 || is.na(value)) 0 else value
  }
  error.table <- generateErrorTable.sep(
    scored.urps,
    classifier = scoreName,
    scalingFactor = scalingFactor
  )
  inter.integral <- error.table %>%
    dplyr::filter(dplyr::between(.data$fdr.inter, 0.01, 0.05)) %>%
    dplyr::summarise(value = mean(.data$inter)) %>%
    dplyr::pull(.data$value)

  fit$CSMs <- scored.csms
  fit$URPs <- scored.urps
  fit$score <- averaged.score
  fit$thresh <- thresholds
  fit$interHits <- class.hits("^interProtein")
  fit$intraHits <- class.hits("^intraProtein")
  fit$errorTable <- error.table
  fit$interInt <- if (length(inter.integral) == 0) NaN else inter.integral
  fit$achievedFDR <- tryCatch(
    as_scalar_numeric(calculateFDR(
      scored.urps,
      threshold = thresholds,
      classifier = scoreName,
      scalingFactor = scalingFactor
    )),
    error = function(e) NA_real_
  )
  fit$scoreDiagnostics <- summarizeScoreBehavior(
    scored.csms,
    scoreName = scoreName
  )
  top.inter.csms <- scored.csms %>%
    dplyr::filter(
      .data$Decoy == "Target",
      grepl("^interProtein", as.character(.data$xlinkClass))
    ) %>%
    dplyr::arrange(dplyr::desc(.data$Score.Diff))
  top.inter.csms <- dplyr::slice_head(
    top.inter.csms,
    n = floor(nrow(top.inter.csms) / 2)
  )
  fit$corScore <- if (nrow(top.inter.csms) >= 2) {
    100 * stats::cor(
      top.inter.csms$Score.Diff,
      top.inter.csms[[scoreName]],
      method = "spearman"
    )
  } else {
    NA_real_
  }
  fit$ensemble$repeatDiagnostics <- purrr::map_dfr(
    seq_along(score.repeats),
    function(i) {
      repeat.csms <- datTab
      repeat.csms[[scoreName]] <- score.repeats[[i]]
      dplyr::bind_cols(
        tibble::tibble(seed = seeds[[i]]),
        summarizeScoreBehavior(repeat.csms, scoreName = scoreName)
      )
    }
  )
  fit
}

#' Basic function to build a new SVM classifier.  Doesn't do any feature selection or
#' hyperparamter tuning. Builds two separate SVM models on non-overlapping groups
#' of the data and averages their out-of-training-group predictions.
#'
#' @param datTab Parsed CLMS search results.
#' @param params Character vector specifying names of the features in `datTab` used to train model.
#' @param scoreName Name for the new scoring function.
#' @param sampleNo Target maximum size of each training subset (integer).
#'   A subset can exceed this target when necessary to keep a group intact or
#'   retain both outcome classes.
#' @param showTab print classificaiton table?
#' @param seed Integer seed used to make cross-fitting reproducible. Use `NULL`
#'   to use R's current random-number state.
#' @param splitBy Character vector naming columns whose rows must remain together
#'   during cross-fitting. The default uses `xlinkedResPair` when present, then
#'   a spectrum identifier, and finally individual rows.
#' @param trainingRows Optional logical vector selecting rows eligible for SVM
#'   fitting. Every row is scored. A row outside the training subset is scored
#'   by both models unless its cross-fitting group was used by one model.
#' @param fastLinear Use direct linear decision scores for dense binary SVMs.
#'   Defaults to TRUE. Set to FALSE for standard prediction. Rounding can affect ties.
#'   Other kernels continue to use the standard prediction method.
#' @param verbose Print training-data diagnostics.
#' @param ... paramters passed to `e1071:svm()` function
#' @seealso [trainCrosslinkScore()], [tuneSVM.helper()], [tuneSVM()]
#' @return A data frame, one column larger than the input containing the new score.
#' @export
buildSVM <- function(datTab,
                     params=params.best,
                     scoreName="SVM.score",
                     sampleNo = 20000,
                     showTab = F,
                     seed = 1,
                     splitBy = NULL,
                     trainingRows = NULL,
                     verbose = FALSE,
                     ..., fastLinear = TRUE) {
  datTab$massError <- abs(datTab$ppm - mean(datTab$ppm))
  trainingRows <- normalizeTrainingRows(trainingRows, nrow(datTab))
  # Only grouping columns and outcome labels are needed to assign folds.
  splitBy <- resolveCrossfitColumns(datTab, splitBy)
  group.columns <- intersect(names(datTab), c(splitBy, "Decoy2"))
  training.data <- datTab[trainingRows, group.columns, drop = FALSE]
  split <- makeCrossfitSplit(
    training.data,
    sampleNo = sampleNo,
    splitBy = splitBy,
    seed = seed
  )
  positions <- which(trainingRows)
  split$train.1 <- positions[split$train.1]
  split$train.2 <- positions[split$train.2]
  scoreCrossfit(datTab, params, scoreName, trainingRows, split, showTab, verbose, ...,
                fastLinear = fastLinear)
}

scoreCrossfit <- function(datTab, params, scoreName, trainingRows, split,
                          showTab = FALSE, verbose = FALSE, ..., fastLinear = TRUE) {
  columns <- if (is.character(params)) union(params, "Decoy2") else names(datTab)
  train.1 <- datTab[split$train.1, columns, drop = FALSE]
  train.2 <- datTab[split$train.2, columns, drop = FALSE]
  wghts.1 <- numeric(0)
  wghts.2 <- numeric(0)
  wghts.1["Target"] <- table(train.1$Decoy2)["Decoy"] / sum(table(train.1$Decoy2),na.rm=T)
  wghts.1["Decoy"] <- table(train.1$Decoy2)["Target"] / sum(table(train.1$Decoy2),na.rm=T)
  wghts.2["Target"] <- table(train.2$Decoy2)["Decoy"] / sum(table(train.2$Decoy2),na.rm=T)
  wghts.2["Decoy"] <- table(train.2$Decoy2)["Target"] / sum(table(train.2$Decoy2),na.rm=T)

  if (verbose) {
    diagnoseSVMdata(
      train.df = train.1,
      response.col = "Decoy2",
      feature.cols = params
    )

    diagnoseSVMdata(
      train.df = train.2,
      response.col = "Decoy2",
      feature.cols = params
    )
  }


  fit.1 <- e1071::svm(train.1$Decoy2 ~.,
                      subset(train.1, select=params),
                      class.weights=wghts.1,
                      ...
  )
  fit.2 <- e1071::svm(train.2$Decoy2 ~.,
                      subset(train.2, select=params),
                      class.weights=wghts.2,
                      ...
  )
  features <- subset(datTab, select = params)
  datTab$score.1 <- svmDecisionScores(fit.1, features, fastLinear)
  datTab$score.2 <- svmDecisionScores(fit.2, features, fastLinear)
  if (length(split$score.1) == nrow(datTab)) {
    score.1 <- split$score.1
    score.2 <- split$score.2
  } else {
    # buildSVM partitions a training subset. Exclude its URPs even on
    # below-cutoff rows in the original data.
    groups <- crossfitGroupId(datTab, split$splitBy)
    score.1 <- !groups %in% groups[split$train.1]
    score.2 <- !groups %in% groups[split$train.2]
  }
  datTab[!score.1, "score.1"] <- NA
  datTab[!score.2, "score.2"] <- NA
  orientation.1 <- trainingRows & !is.na(datTab$score.1)
  orientation.2 <- trainingRows & !is.na(datTab$score.2)
  correlation.1 <- suppressWarnings(stats::cor(
    datTab$Score.Diff[orientation.1], datTab$score.1[orientation.1],
    use = "complete.obs"
  ))
  correlation.2 <- suppressWarnings(stats::cor(
    datTab$Score.Diff[orientation.2], datTab$score.2[orientation.2],
    use = "complete.obs"
  ))
  if (is.finite(correlation.1) && correlation.1 < 0) {
    datTab$score.1 <- -1 * datTab$score.1
  }
  if (is.finite(correlation.2) && correlation.2 < 0) {
    datTab$score.2 <- -1 * datTab$score.2
  }
  # A single held-out prediction needs no averaging. For two predictions,
  # preserve mean()'s rounding correction, which can change threshold ties.
  left <- datTab$score.1
  right <- datTab$score.2
  both <- which(!is.na(left) & !is.na(right))
  scores <- left
  scores[is.na(left)] <- right[is.na(left)]
  scores[is.na(left) & is.na(right)] <- NaN
  scores[both] <- vapply(both, function(i) mean.default(c(left[i], right[i])), numeric(1))
  datTab[[scoreName]] <- scores
  if (showTab) {
    tab <- table(datTab$Decoy2, datTab[[scoreName]] > 0)
    print(tab)
    print(paste("specificity:", round(tab[1]/(tab[1]+tab[3]),2)))
  }
  return(datTab)
}

normalizeTrainingRows <- function(trainingRows, n) {
  if (is.null(trainingRows)) {
    return(rep(TRUE, n))
  }
  if (!is.logical(trainingRows) || length(trainingRows) != n ||
      anyNA(trainingRows)) {
    stop(
      "trainingRows must be NULL or a logical vector with one non-missing ",
      "value per row of datTab.",
      call. = FALSE
    )
  }
  if (sum(trainingRows) < 2) {
    stop("trainingRows must select at least two rows.", call. = FALSE)
  }
  trainingRows
}

crossfitGroupId <- function(datTab, splitBy) {
  missing.split.columns <- setdiff(splitBy, names(datTab))
  if (length(missing.split.columns) > 0) {
    stop(
      "Cross-fitting group column(s) not found: ",
      paste(missing.split.columns, collapse = ", "),
      call. = FALSE
    )
  }
  if (length(splitBy) == 0) {
    return(as.character(seq_len(nrow(datTab))))
  }
  encode <- function(x) {
    x <- as.character(x)
    encoded <- paste0(nchar(enc2utf8(x), type = "bytes"), ":", x)
    encoded[is.na(x)] <- "-1:"
    encoded
  }
  if (length(splitBy) == 1L && is.factor(datTab[[splitBy]])) {
    x <- datTab[[splitBy]]
    keys <- encode(levels(x))[as.integer(x)]
    keys[is.na(keys)] <- "-1:"
    return(keys)
  }
  group.parts <- lapply(datTab[splitBy], encode)
  do.call(paste, c(group.parts, sep = "|"))
}

resolveCrossfitColumns <- function(datTab, splitBy) {
  if (is.null(splitBy)) {
    splitBy <- dplyr::case_when(
      "xlinkedResPair" %in% names(datTab) ~ list("xlinkedResPair"),
      all(c("Fraction", "Spectrum") %in% names(datTab)) ~
        list(c("Fraction", "Spectrum")),
      all(c("Fraction", "MSMS.Info") %in% names(datTab)) ~
        list(c("Fraction", "MSMS.Info")),
      "Spectrum" %in% names(datTab) ~ list("Spectrum"),
      "MSMS.Info" %in% names(datTab) ~ list("MSMS.Info"),
      TRUE ~ list(character())
    )[[1]]
  }

  splitBy
}

# Compute group membership once per screening population. Preserve the order
# of the encoded keys used by split() so old seeds still select the same URPs.
crossfitGroups <- function(datTab, splitBy) {
  splitBy <- resolveCrossfitColumns(datTab, splitBy)
  group.id <- crossfitGroupId(datTab, splitBy)

  id <- factor(group.id)
  index <- as.integer(id)
  sizes <- tabulate(index)
  n.groups <- length(sizes)
  if (n.groups < 2) {
    stop(
      "Cross-fitting requires at least two distinct groups in splitBy.",
      call. = FALSE
    )
  }

  group.strata <- rep("all", n.groups)
  if ("Decoy2" %in% names(datTab)) {
    labels <- as.character(datTab$Decoy2)
    group.strata <- labels[match(seq_len(n.groups), index)]
    # Usually one label per URP. Only mixed or missing labels need sorting.
    mixed <- unique(index[is.na(labels) | is.na(group.strata[index]) |
                            labels != group.strata[index]])
    if (length(mixed)) {
      keep <- index %in% mixed
      by.group <- split(labels[keep], factor(index[keep], levels = mixed))
      group.strata[mixed] <- vapply(by.group, function(x) {
        paste(sort(unique(x)), collapse = "|")
      }, character(1))
    }
  }
  strata <- split(seq_len(n.groups), group.strata)
  if ("Decoy2" %in% names(datTab) && any(lengths(strata) < 2)) {
    sparse.strata <- names(strata)[lengths(strata) < 2]
    stop(
      "Cross-fitting requires at least two independent splitBy groups for ",
      "each outcome. Insufficient groups for: ",
      paste(sparse.strata, collapse = ", "),
      ".",
      call. = FALSE
    )
  }

  list(group.id = group.id, index = index, sizes = sizes, strata = strata,
       group.strata = group.strata, splitBy = splitBy)
}

assignCrossfitFolds <- function(groups) {
  # Balance the current stratum first, then the whole fold, breaking ties
  # in favor of fold 1. Record assignment order for seeded subsampling.
  sizes <- groups$sizes
  shuffled <- integer(length(sizes))
  first <- logical(length(sizes))
  k <- 0L
  balance <- 0
  for (stratum in groups$strata) {
    local.balance <- 0
    for (group in stratum[sample.int(length(stratum))]) {
      k <- k + 1L
      shuffled[k] <- group
      first[k] <- local.balance < 0 || (local.balance == 0 && balance <= 0)
      delta <- if (first[k]) sizes[group] else -sizes[group]
      balance <- balance + delta
      local.balance <- local.balance + delta
    }
  }
  list(shuffled[first], shuffled[!first])
}

makeCrossfitSplit <- function(datTab,
                              sampleNo = 20000,
                              splitBy = NULL,
                              seed = 1,
                              eligible = NULL,
                              cache = NULL, prepareOnly = FALSE) {
  n <- nrow(datTab)

  if (n < 2) {
    stop("At least two rows are required for cross-fitting.", call. = FALSE)
  }

  if (length(sampleNo) != 1 || is.na(sampleNo) || sampleNo < 1) {
    stop("sampleNo must be one positive number.", call. = FALSE)
  }

  sampleNo <- as.integer(sampleNo)

  had.seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had.seed) {
    old.seed <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  }
  on.exit({
    if (!is.null(seed)) {
      if (had.seed) {
        assign(".Random.seed", old.seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }
  }, add = TRUE)

  if (!is.null(seed)) {
    set.seed(seed)
  }

  # Private to a single selector call. Replay the RNG state immediately
  # after shuffling, since each cutoff samples its own eligible groups.
  if (is.null(cache) || is.null(seed)) cache <- new.env(parent = emptyenv())
  if (is.null(cache$groups)) cache$groups <- crossfitGroups(datTab, splitBy)
  groups <- cache$groups
  if (is.null(cache$folds) || !identical(cache$seed, seed)) {
    cache$folds <- assignCrossfitFolds(groups)
    cache$seed <- seed
    if (!is.null(seed)) cache$rng <- get(".Random.seed", envir = .GlobalEnv)
  } else {
    assign(".Random.seed", cache$rng, envir = .GlobalEnv)
  }
  if (prepareOnly) return(invisible(NULL))
  sizes <- groups$sizes
  if (!is.null(eligible)) sizes <- tabulate(groups$index[eligible], nbins = length(sizes))

  limit.fold <- function(ids) {
    ids <- ids[sizes[ids] > 0L]
    if (sum(sizes[ids]) <= sampleNo) return(ids)
    by.stratum <- split(ids, groups$group.strata[ids])
    # sample(integer_of_length_one) would draw from 1:x instead of x.
    by.stratum <- lapply(by.stratum, function(x) x[sample.int(length(x))])
    selected <- vapply(by.stratum, `[[`, integer(1), 1L)
    selected.size <- sum(sizes[selected])
    remaining <- unlist(lapply(by.stratum, function(x) x[-1L]), use.names = FALSE)
    if (length(remaining) > 1L) remaining <- remaining[sample.int(length(remaining))]
    keep <- logical(length(remaining))
    for (i in seq_along(remaining)) {
      if (selected.size >= sampleNo) break
      proposed.size <- selected.size + sizes[remaining[i]]
      if (abs(sampleNo - proposed.size) <= abs(sampleNo - selected.size)) {
        keep[i] <- TRUE
        selected.size <- proposed.size
      }
    }
    c(selected, remaining[keep])
  }

  score.1 <- !groups$index %in% limit.fold(cache$folds[[1]])
  score.2 <- !groups$index %in% limit.fold(cache$folds[[2]])
  if (is.null(eligible)) eligible <- TRUE
  list(train.1 = which(!score.1 & eligible), train.2 = which(!score.2 & eligible),
       score.1 = score.1, score.2 = score.2, group.id = groups$group.id,
       splitBy = groups$splitBy)
}

#' Automated function to select features, build SVM score, and perform hyper-parameter tuning
#'
#' replaced by buildCrosslinkScore but keeping this function around for backward capability.
#' `trainClassifier()` is the main function that most users will use to automatically
#' used for model training and then calls `buildClassifier()` at different pre-filter
#' values and selects the best performing model.
#'
#' @param datTab Parsed CLMS search results
#' @param params Character vector specifying names of the features in `datTab` used to train model.
#' @param scoreName Name for the new scoring function.
#' @param scalingFactor An integer k. The multiple by which decoy DB is larger than target DB
#' @param targetER Desired FDR for classification of CSMs
#' @param preFilterER.values Numeric vector of preFilter FDR values for hyperparamter tuning
#' @return A list object containing the preFiltered data with the SVM.score as well as other information about the training procedure.
#' @seealso [trainClassifier_parallel()], [buildClassifier]
#' @export
#'
trainClassifier <- function(datTab, params=NULL, scoreName="SVM.score",
                            scalingFactor = the$decoyScalingFactor, targetER = 0.01,
                            preFilterER.values = c(0.45, 0.35, 0.25)) {
  #  start.time <- Sys.time()

  datTab <- ungroup(datTab)
  # feature selection
  plausibleHits <- datTab %>%
    filter(.data$Decoy == "Target", .data$Score.Diff > 10, .data$numCSM > 1, .data$xlinkClass == "intraProtein") %>%
    group_by(.data$Acc.1) %>%
    count %>%
    arrange(desc(.data$n))
  if (is.null(params)) {
    params <- case_when(
      nrow(plausibleHits) <= 50 ~ list(params.best.nop),
      plausibleHits$n[1] > 100 * plausibleHits$n[2] ~ list(params.best.nop),
      TRUE ~ list(params.best)
    ) %>% unlist()
  }
  # test model at different pre-filter error rates:
  baseFDR <- calculateFDR(datTab, classifier = "Score.Diff", scalingFactor = scalingFactor)
  preFilterER.values <- c(baseFDR, preFilterER.values[baseFDR > preFilterER.values])
  resultsList <- preFilterER.values %>%
    map(function(x) buildClassifier(datTab=datTab, params=params,
                                    scoreName=scoreName, scalingFactor=scalingFactor,
                                    preFilterER = x))
  resultsProts <- resultsList %>%
    map(bestProtPair)
  thresholds <- map(resultsProts, function(datTab)
    findSeparateThresholdsModelled(datTab, targetER = targetER,
                                   scalingFactor = scalingFactor))
  classifiedList <- purrr::map2(resultsProts, thresholds, function(datTab, thresh)
    classifySeparateThresholds(datTab, separateThresh = thresh))
  numInterHits <- purrr::map_dbl(classifiedList, function(classedTable)
    classedTable %>%
      filter(.data$Decoy == "Target", .data$xlinkClass == "interProtein") %>%
      count %>% pull)
  bestPreFilter <- which.max(numInterHits)
  scoreThreshold.csm <- findSeparateThresholdsModelled(resultsList[[bestPreFilter]],
                                                       targetER = targetER,
                                                       scalingFactor = scalingFactor)
  # end.time <- Sys.time()
  # time.taken <- end.time - start.time
  # print(time.taken)

  return(list(
    "params" = params,
    "preFilterER.best" = preFilterER.values[[bestPreFilter]],
    "preFilter.SD.min" = min(resultsList[[bestPreFilter]]$Score.Diff, na.rm=T),
    "dataTable" = resultsList[[bestPreFilter]],
    "scoreThreshold" = scoreThreshold.csm,
    "preFilterERs.all" = preFilterER.values,
    "numInterHits.all" = numInterHits
  ))
}

#' Automated function to select features, build SVM score, and perform hyper-paramter tuning
#'
#' `trainClassifier_parallel()` is the parallelized version `trainClassifier()`.
#' Requires that `furrr` package to be installed and user must select an appropriate
#' `furrr::plan()`. In testing with large datasets, the parallelized computation
#' does not results in significant improvements in processing time. This function is
#' still under development.
#'
#' @param datTab Parsed CLMS search results
#' @param params Character vector specifying names of the features in `datTab` used to train model.
#' @param scoreName Name for the new scoring function.
#' @param scalingFactor An integer k. The multiple by which decoy DB is larger than target DB
#' @param targetER Desired FDR for classification of CSMs
#' @param preFilterER.values Numeric vector of preFilter FDR values for hyperparamter tuning
#' @return A list object containing the preFiltered data with the SVM.score as well as other information about the training procedure.
#' @seealso [trainClassifier_parallel()], [buildClassifier]
#' @export
#'
trainClassifier_parallel <- function(datTab, params=NA, scoreName="SVM.score",
                                     scalingFactor = the$decoyScalingFactor, targetER = 0.01,
                                     preFilterER.values = c(0.45, 0.35, 0.25)) {
  if (!requireNamespace("furrr", quietly = TRUE) ||
      !requireNamespace("future", quietly = TRUE)) {
    stop(
      "Packages 'furrr' and 'future' are required for parallel training.",
      call. = FALSE
    )
  }
  # start.time = Sys.time()

  oopts <- options(future.globals.maxSize = 8000 * 1024^2)
  on.exit(options(oopts))

  datTab <- ungroup(datTab)
  # feature selection
  plausibleHits <- datTab %>%
    filter(.data$Decoy == "Target", .data$Score.Diff > 10, .data$numCSM > 1, .data$xlinkClass == "intraProtein") %>%
    group_by(.data$Acc.1) %>%
    count %>%
    arrange(desc(.data$n))
  if (is.na(params)) {
    params <- case_when(
      nrow(plausibleHits) <= 1 ~ list(params.best.nop),
      plausibleHits$n[1] > 100 * plausibleHits$n[2] ~ list(params.best.nop),
      TRUE ~ list(params.best)
    ) %>% unlist()
  }
  # test model at different pre-filter error rates:
  baseFDR <- calculateFDR(datTab, classifier = "Score.Diff", scalingFactor = scalingFactor)
  preFilterER.values <- c(baseFDR, preFilterER.values[baseFDR > preFilterER.values])

  # time.1 <- Sys.time()

  resultsList <- preFilterER.values %>%
    furrr::future_map(function(x) buildClassifier(datTab=datTab, params=params,
                                                  scoreName=scoreName, scalingFactor=scalingFactor,
                                                  preFilterER = x),
                      .progress = T, .options = furrr::furrr_options(seed = T)
    )
  resultsProts <- resultsList %>%
    furrr::future_map(bestProtPair)
  thresholds <- furrr::future_map(resultsProts, function(datTab)
    findSeparateThresholdsModelled(datTab, targetER = targetER,
                                   scalingFactor = scalingFactor),
    .progress=T, .options = furrr::furrr_options(seed = T))

  # time.2 <- Sys.time()

  classifiedList <- purrr::map2(resultsProts, thresholds, function(datTab, thresh)
    classifySeparateThresholds(datTab, separateThresh = thresh))
  numInterHits <- purrr::map_dbl(classifiedList, function(classedTable)
    classedTable %>%
      filter(.data$Decoy == "Target", .data$xlinkClass == "interProtein") %>%
      count %>% pull)
  bestPreFilter <- which.max(numInterHits)
  scoreThreshold.csm <- findSeparateThresholdsModelled(resultsList[[bestPreFilter]],
                                                       targetER = targetER,
                                                       scalingFactor = scalingFactor)
  # end.time <- Sys.time()
  # time.taken <- c(time.1, time.2, end.time) - start.time
  # print(time.taken)

  return(list(
    "params" = params,
    "preFilterER.best" = preFilterER.values[[bestPreFilter]],
    "preFilter.SD.min" = min(resultsList[[bestPreFilter]]$Score.Diff, na.rm=T),
    "dataTable" = resultsList[[bestPreFilter]],
    "scoreThreshold" = scoreThreshold.csm,
    "preFilterERs.all" = preFilterER.values,
    "numInterHits.all" = numInterHits
  ))
}

#' Train an SVM scoring function for CLMS data
#'
#' replaced by buildSVM, but keeping it around for backward capability.
#' `buildClassifier()` is the basic function used to create an SVM scoring model
#' for CLMS results. Useful for testing different sets of parameters. Results
#' are pre-filtered to a specified FDR (based on Score.Diff) prior to training.
#'
#' @param datTab Parsed CLMS search results.
#' @param params Character vector specifying names of the features in `datTab` used to train model.
#' @param preFilterER Desired error rate (FDR) for pre-filtering.
#' @param scoreName Name for the new scoring function.
#' @param scalingFactor An integer k. he multiple by which decoy DB is larger than target DB
#' @param ... paramters passed down to `e1071::svm()`
#' @param sampleNo Size of the training dataset (integer).
#' @return A data frame, one column larger than the input containing the new score.
#' @seealso [trainClassifier()]
#' @export
#'

buildClassifier <- function(datTab, params=params.best, preFilterER = NA,
                            scoreName="SVM.score", scalingFactor = the$decoyScalingFactor,
                            sampleNo = 20000, ...) {
  baseFDR <- calculateFDR(datTab, classifier = "Score.Diff", scalingFactor = scalingFactor)
  if (!is.na(preFilterER) & baseFDR > preFilterER) {
    if (nrow(datTab) > sampleNo) {
      datTab.pre <- slice(datTab, sample(nrow(datTab), sampleNo))
    } else {
      datTab.pre <- datTab
    }
    preFilter.thresh <- findSeparateThresholds(datTab.pre,
                                               targetER = preFilterER,
                                               minThreshold = -5,
                                               classifier = "Score.Diff",
                                               errorFUN = calculateFDR.unseparated,
                                               scalingFactor = scalingFactor)
    datTab <- classifySeparateThresholds(datTab, preFilter.thresh, classifier="Score.Diff")
  }
  buildSVM(datTab, params, scoreName, sampleNo, ...)
}


diagnoseSVMdata <- function(train.df, response.col, feature.cols) {
  if (!response.col %in% colnames(train.df)) {
    stop("response.col not found: ", response.col, call. = FALSE)
  }

  missing.features <- setdiff(feature.cols, colnames(train.df))
  if (length(missing.features) > 0) {
    stop(
      "Feature column(s) not found: ",
      paste(missing.features, collapse = ", "),
      call. = FALSE
    )
  }

  message("\nOutcome counts:")
  print(table(train.df[[response.col]], useNA = "ifany"))

  y.n <- length(unique(stats::na.omit(train.df[[response.col]])))
  if (y.n < 2) {
    message("PROBLEM: response variable has fewer than 2 non-NA classes.")
  }

  feature.summary <- purrr::map_dfr(feature.cols, function(col) {
    x <- train.df[[col]]

    tibble::tibble(
      feature = col,
      class = paste(class(x), collapse = "/"),
      n_non_missing = sum(!is.na(x)),
      n_unique_non_missing = length(unique(stats::na.omit(x))),
      n_levels_after_factor = if (is.factor(x) || is.character(x)) {
        nlevels(factor(stats::na.omit(x)))
      } else {
        NA_integer_
      },
      example_values = paste(utils::head(unique(stats::na.omit(x)), 5), collapse = ", ")
    )
  })

  message("\nFeature summary:")
  print(feature.summary, n = Inf)

  bad.categorical <- feature.summary |>
    dplyr::filter(
      .data$class %in% c("factor", "character") |
        stringr::str_detect(.data$class, "factor|character")
    ) |>
    dplyr::filter(.data$n_levels_after_factor < 2)

  bad.constant <- feature.summary |>
    dplyr::filter(.data$n_unique_non_missing < 2)

  if (nrow(bad.categorical) > 0) {
    message("\nCategorical predictors with fewer than 2 levels:")
    print(bad.categorical, n = Inf)
  }

  if (nrow(bad.constant) > 0) {
    message("\nConstant / all-NA predictors:")
    print(bad.constant, n = Inf)
  }

  invisible(feature.summary)
}


check_training_df <- function(df, stage, response_col, feature_cols = NULL) {
  message("\n--- ", stage, " ---")
  message("nrow: ", nrow(df))
  message("ncol: ", ncol(df))

  if (response_col %in% colnames(df)) {
    message("response counts:")
    print(table(df[[response_col]], useNA = "ifany"))
  } else {
    message("response column missing: ", response_col)
  }

  if (!is.null(feature_cols)) {
    missing_features <- setdiff(feature_cols, colnames(df))
    if (length(missing_features) > 0) {
      message("missing features: ", paste(missing_features, collapse = ", "))
    }

    present_features <- intersect(feature_cols, colnames(df))

    feature_summary <- purrr::map_dfr(present_features, function(col) {
      x <- df[[col]]
      tibble::tibble(
        feature = col,
        class = paste(class(x), collapse = "/"),
        n_non_missing = sum(!is.na(x)),
        n_unique = length(unique(stats::na.omit(x))),
        values = paste(utils::head(unique(stats::na.omit(x)), 5), collapse = ", ")
      )
    })

    print(feature_summary, n = Inf)
  }

  invisible(df)
}
