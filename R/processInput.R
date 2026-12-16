#' @import rlang

## Quiets R CMD check notes for symbols intentionally captured by tidy evaluation.
if (getRversion() >= "2.15.1") {
  utils::globalVariables(c(
    ".", "SVM.score", "xlinkedModulPair", "xlinkedPepPair",
    "xlinkedProtPair", "xlinkedResPair"
  ))
}

#' Standardize Protein Prospector Search Compare column names
#'
#' Converts known Search Compare column-name variants to the canonical names
#' used internally by Touchstone. Paired peptide/protein fields must occur
#' exactly twice; ambiguous mappings are rejected rather than guessed.
#'
#' @param datTab A data frame read from a Protein Prospector Search Compare
#'   export.
#' @return `datTab` with standardized column names.
#' @keywords internal
standardizeProspectorColumns <- function(datTab) {
  if (!is.data.frame(datTab)) {
    stop("datTab must be a data frame.", call. = FALSE)
  }

  original_names <- names(datTab)
  normalized_names <- original_names %>%
    stringr::str_replace("_[12]$", "") %>%
    stringr::str_replace_all("[[:space:]]", ".") %>%
    stringr::str_replace_all("#", "Num") %>%
    stringr::str_replace_all("%", "Perc")

  # readr repairs duplicate names with suffixes such as "...5". Strip those
  # suffixes only while matching; the final canonical names remain unique.
  match_names <- stringr::str_remove(normalized_names, "\\.\\.\\.[0-9]+$")

  pair_specs <- list(
    list(
      label = "accession",
      pattern = "^(Acc|Acc\\.Num|Accession|Accession\\.Num)$",
      canonical = c("Acc.1", "Acc.2"),
      required = TRUE
    ),
    list(
      label = "decoy accession",
      pattern = "^Decoy\\.(Acc|Acc\\.Num|Accession|Accession\\.Num)$",
      canonical = c("Decoy.Acc.1", "Decoy.Acc.2"),
      required = FALSE
    ),
    list(
      label = "species",
      pattern = "^Species$",
      canonical = c("Species.1", "Species.2"),
      required = FALSE
    ),
    list(
      label = "protein name",
      pattern = "^Protein\\.Name$",
      canonical = c("Protein.1", "Protein.2"),
      required = FALSE
    ),
    list(
      label = "protein molecular weight",
      pattern = "^Protein\\.MW$",
      canonical = c("MW.1", "MW.2"),
      required = FALSE
    ),
    list(
      label = "protein length",
      pattern = "^Protein\\.Length$",
      canonical = c("Protein.len.1", "Protein.len.2"),
      required = FALSE
    ),
    list(
      label = "MSMS ions",
      pattern = "^MSMS\\.Ions$",
      canonical = c("MSMS.Ions.1", "MSMS.Ions.2"),
      required = FALSE
    ),
    list(
      label = "MSMS mass-to-charge values",
      pattern = "^MSMS\\.M/Zs$",
      canonical = c("MSMS.MZs.1", "MSMS.MZs.2"),
      required = FALSE
    ),
    list(
      label = "MSMS intensities",
      pattern = "^MSMS\\.Intensities$",
      canonical = c("MSMS.Intensities.1", "MSMS.Intensities.2"),
      required = FALSE
    ),
    list(
      label = "MSMS errors",
      pattern = "^MSMS\\.Errors$",
      canonical = c("MSMS.Errors.1", "MSMS.Errors.2"),
      required = FALSE
    ),
    list(
      label = "percent bond cleavage",
      pattern = "^Perc\\.Bond\\.Cleavage$",
      canonical = c("Perc.Bond.Cleavage.1", "Perc.Bond.Cleavage.2"),
      required = FALSE
    )
  )

  for (spec in pair_specs) {
    canonical_present <- spec$canonical %in% normalized_names
    positions <- which(stringr::str_detect(match_names, spec$pattern))

    if (all(canonical_present) && length(positions) == 0) {
      next
    }

    if (any(canonical_present)) {
      stop(
        "Ambiguous ", spec$label, " columns: canonical and unstandardized ",
        "names were both found.",
        call. = FALSE
      )
    }

    if (length(positions) == 0 && !spec$required) {
      next
    }

    if (length(positions) != 2) {
      matched <- if (length(positions) == 0) {
        "none"
      } else {
        paste(original_names[positions], collapse = ", ")
      }

      stop(
        "Expected exactly two ", spec$label, " columns, but found ",
        length(positions), ": ", matched, ".",
        call. = FALSE
      )
    }

    normalized_names[positions] <- spec$canonical
    match_names[positions] <- spec$canonical
  }

  duplicate_names <- unique(normalized_names[duplicated(normalized_names)])
  if (length(duplicate_names) > 0) {
    stop(
      "Column standardization produced duplicate name(s): ",
      paste(duplicate_names, collapse = ", "),
      ".",
      call. = FALSE
    )
  }

  names(datTab) <- normalized_names
  datTab
}

#' Read Search Compare Output from Protein Prospector
#'
#' Function for importing Crosslinked Search Compare output into Touchstone.
#' Search Compare output should be saved in tab delimited text format ideally
#' created with tstone specific param files, such as `tstoneMS2.json`.
#'
#' @param inputFile A tab delimited search compare file generated using tstoneMS2.json param file
#' @param minPepLen Minimum length of each peptide in amino acids.
#' @param minPepScore Minimum Prospector score of each peptide.
#' @param minScoreDiff Minimum Score Difference for the CSM.
#' @param minIons Mimimum number of product ions matched for each peptide.
#' @return A data frame
#' @export
#'
readProspectorXLOutput <- function(inputFile, minPepLen = 3, minPepScore = 0, minScoreDiff = 0, minIons = 0){
  datTab <- readr::read_tsv(inputFile, guess_max = 10000)
  datTab <- standardizeProspectorColumns(datTab)
  if (!"Spectrum" %in% names(datTab)) {
    datTab$Spectrum <- 1
  }
  if (!"distance" %in% names(datTab)) {
    datTab$distance <- NA_real_
  }
  if (!"Protein.1" %in% names(datTab)) {
    datTab$Protein.1 <- datTab$Acc.1
  }
  if (!"Protein.2" %in% names(datTab)) {
    datTab$Protein.2 <- datTab$Acc.2
  }
  datTab <- datTab %>% mutate(
    Acc.1 = as.character(.data$Acc.1),
    Acc.2 = as.character(.data$Acc.2)
  )
  datTab <- datTab %>%
    mutate(Protein.1 = if_else(is.na(.data$Protein.1), .data$Acc.1, .data$Protein.1),
           Protein.2 = if_else(is.na(.data$Protein.2), .data$Acc.2, .data$Protein.2))
  datTab <- assignProteinIDs(datTab)
  datTab <- calculateDecoys(datTab)
  datTab <- assignXLinkClass(datTab)
  datTab <- calculatePercentMatched(datTab)
  datTab <- calculatePeptideLengths(datTab)
  datTab <- lengthFilter(datTab, minLen = minPepLen, maxLen = 40)
  if ("Sc.1" %in% names(datTab) & "Sc.2" %in% names(datTab)) {
    datTab <- scoreFilter(datTab, minScore = minPepScore) }
  datTab <- datTab %>%
    filter(.data$Score.Diff >= minScoreDiff)
  if (nrow(datTab) == 0) {
    return(NULL) }
  datTab <- calculatePairs(datTab)
  if ("numProdIons.1" %in% names(datTab) & "numProdIons.2" %in% names(datTab)) {
    datTab <- productIonFilter(datTab, minProducts.1 = minIons, minProducts.2 = minIons) }
  datTab <- datTab %>%
    filter(!(.data$Acc.1 == "decoy" & .data$Acc.2 == "decoy" &
             .data$XLink.AA.1 %in% 0 & .data$XLink.AA.2 %in% 0))
  return(datTab)
}

isDecoyAccession <- function(acc) {
  grepl("(^r[[:digit:]]_|^dec|^DECOY)", acc)
}

#' Assign protein identifiers to both crosslink arms
#'
#' Targets use their accession. For a decoy, prefix its parent accession
#' from `Decoy Acc #` with `decoy@`. If the parent is unavailable, use the
#' protein name, or the original decoy marker when there is no name.
#' Original columns and existing classifications are preserved.
#'
#' [readProspectorXLOutput()] calls this before [calculateDecoys()] and
#' [assignXLinkClass()]. After editing accessions, rerun this function
#' before recalculating classifications and pairs with [calculatePairs()].
#'
#' @param datTab A data frame with standardized `Acc.1` and `Acc.2` columns.
#'   Optional `Decoy.Acc.1` and `Decoy.Acc.2` give the parent accessions.
#'   `Protein.1` and `Protein.2` supply legacy names.
#' @return The input with character columns `ProteinID.1` and `ProteinID.2`
#'   added or refreshed.
#' @examples
#' x <- data.frame(Acc.1 = "P1", Acc.2 = "decoy", Decoy.Acc.2 = "P1")
#' assignProteinIDs(x)
#' @export
assignProteinIDs <- function(datTab) {
  if (!is.data.frame(datTab)) stop("datTab must be a data frame.", call. = FALSE)
  resolve <- function(arm) {
    acc <- datTab[[paste0("Acc.", arm)]]
    name <- datTab[[paste0("Protein.", arm)]]
    if (is.null(acc) && is.null(name)) {
      stop("Expected Acc.", arm, " or Protein.", arm, ".", call. = FALSE)
    }
    if (is.null(acc)) return(as.character(name))
    acc <- as.character(acc)
    decoy <- isDecoyAccession(acc)
    id <- acc
    if (!is.null(name)) {
      name <- as.character(name)
      useName <- (decoy | is.na(acc) | !nzchar(trimws(acc))) &
        !is.na(name) & nzchar(trimws(name))
      id[useName] <- name[useName]
    }
    parent <- datTab[[paste0("Decoy.Acc.", arm)]]
    if (!is.null(parent)) {
      parent <- trimws(as.character(parent))
      known <- decoy & !is.na(parent) & nzchar(parent)
      id[known] <- parent[known]
    }
    id[decoy] <- stringr::str_c("decoy@", id[decoy])
    id
  }
  datTab$ProteinID.1 <- resolve(1)
  datTab$ProteinID.2 <- resolve(2)
  datTab
}

#' Classify crosslinks by the number of decoy arms
#'
#' The raw accessions determine the decoy labels independently of the
#' identifiers assigned by [assignProteinIDs()].
#'
#' @param datTab Parsed CLMS search results with `Acc.1` and `Acc.2`.
#' @return The input with factors `Decoy` and `Decoy2`.
#' @export
calculateDecoys <- function(datTab) {
  first <- isDecoyAccession(datTab$Acc.1)
  second <- isDecoyAccession(datTab$Acc.2)
  datTab$Decoy <- factor(c("Target", "Decoy", "DoubleDecoy")[1L + first + second],
                         levels = c("DoubleDecoy", "Decoy", "Target"))
  datTab$Decoy2 <- factor(ifelse(first | second, "Decoy", "Target"),
                          levels = c("Decoy", "Target"))
  datTab
}

# Older reports carry only a generic decoy marker. Preserve their residue
# keys and use name comparisons only when a parent accession is unavailable.
legacyDecoy <- function(id, parent) {
  decoy <- !is.na(id) & startsWith(id, "decoy@")
  if (is.null(parent)) return(decoy)
  parent <- as.character(parent[decoy])
  decoy[decoy] <- is.na(parent) | !nzchar(trimws(parent))
  decoy
}

residueID <- function(position, id, acc, parent) {
  legacy <- legacyDecoy(id, parent)
  id[legacy] <- as.character(acc[legacy])
  paste(position, id, sep = ".")
}

#' Determine residue, peptide, and protein pairs
#'
#' In addition to raw CSM and URP counts, this function calculates two
#' corroborating-evidence features for classifier training. `CSMsupport` uses
#' evidence from other CSMs assigned to the same unique residue pair, while
#' `URPsupport` uses evidence from other unique residue pairs assigned to the
#' same protein pair. The observation being scored is excluded at the relevant
#' level. Each supporting observation receives a logistic weight centered at a
#' Score.Diff of 15 with scale 2.5; observations below Score.Diff 5 contribute
#' exactly zero. The summed support is transformed with `log1p()`.
#'
#' Calls [assignProteinIDs()] if either protein identifier is missing.
#' Targets use `Acc #`. Decoy protein and residue keys use `decoy@` followed
#' by `Decoy Acc #`. If that field is absent or blank, the legacy protein
#' name and raw residue accession are used for that decoy arm.
#'
#' The legacy self-inclusive `wtCSM` and `wtURP` columns are retained for
#' compatibility and controlled comparisons, but are not used by the new
#' automatic feature profiles.
#'
#' @param datTab Parsed CLMS search results.
#' @param scalingFactor An integer describing how many times larger the decoy
#'   database is than the target database.
#' @return A data frame
#' @export
#'
calculatePairs <- function(datTab, scalingFactor = the$decoyScalingFactor) {
  calculatePairData(datTab, support = TRUE, ions = TRUE)
}

# Use the same canonical pair definitions during training and reporting.
calculatePairData <- function(datTab, support, ions, workers = 1L) {
  if (!all(c("ProteinID.1", "ProteinID.2") %in% names(datTab))) {
    datTab <- assignProteinIDs(datTab)
  }
  datTab$xlinkedProtPair <- ifelse(
    datTab$ProteinID.1 <= datTab$ProteinID.2,
    paste(datTab$ProteinID.1, datTab$ProteinID.2, sep = "::"),
    paste(datTab$ProteinID.2, datTab$ProteinID.1, sep = "::")
  )
  datTab$Acc.1 <- as.character(datTab$Acc.1)
  datTab$Acc.2 <- as.character(datTab$Acc.2)
  accs <- unique(c(datTab$Acc.1, datTab$Acc.2)) %>%
    stringr::str_sort()
  datTab <- datTab %>%
    mutate(Acc.1 = factor(.data$Acc.1, levels = accs),
           Acc.2 = factor(.data$Acc.2, levels = accs))
  datTab$Res.1 <- residueID(datTab$XLink.AA.1, datTab$ProteinID.1,
                            datTab$Acc.1, datTab[["Decoy.Acc.1"]])
  datTab$Res.2 <- residueID(datTab$XLink.AA.2, datTab$ProteinID.2,
                            datTab$Acc.2, datTab[["Decoy.Acc.2"]])
  datTab$xlinkedResPair <- ifelse(datTab$Res.1 <= datTab$Res.2,
                                  paste(datTab$Res.1, datTab$Res.2, sep="::"),
                                  paste(datTab$Res.2, datTab$Res.1, sep="::"))
  datTab$xlinkedPepPair <- ifelse(datTab$DB.Peptide.1 <= datTab$DB.Peptide.2,
                                  paste(datTab$DB.Peptide.1, datTab$DB.Peptide.2, sep="::"),
                                  paste(datTab$DB.Peptide.2, datTab$DB.Peptide.1, sep="::"))
  datTab$xlinkedResPair <- as.factor(datTab$xlinkedResPair)
  datTab$xlinkedProtPair <- as.factor(datTab$xlinkedProtPair)
  datTab$xlinkedPepPair <- as.factor(datTab$xlinkedPepPair)
  # Reporting discards the training weights. Missing Score.Diff values
  # affect the historical max-per-pair selection, so retain that path there.
  if (support || is.null(datTab$Score.Diff) || anyNA(datTab$Score.Diff) ||
      dplyr::is_grouped_df(datTab) || inherits(datTab, "rowwise_df")) {
    datTab <- addPairSupport(datTab)
  } else {
    datTab <- addXlinkCount(tibble::as_tibble(datTab))
  }
  if ("Module.1" %in% names(datTab) & "Module.2" %in% names(datTab)) {
    datTab <- datTab %>%
      mutate(Module.1 = as.character(.data$Module.1),
             Module.2 = as.character(.data$Module.2))
    mods <- unique(c(datTab$Module.1, datTab$Module.2)) %>% stringr::str_sort()
    datTab <- datTab %>%
      mutate(xlinkedModulPair = ifelse(.data$Module.1 <= .data$Module.2,
                                       stringr::str_c(.data$Module.1, .data$Module.2, sep="::"),
                                       stringr::str_c(.data$Module.2, .data$Module.1, sep="::"))
      ) %>%
      mutate(xlinkedModulPair = forcats::as_factor(.data$xlinkedModulPair),
             Module.1 = factor(.data$Module.1, levels = mods),
             Module.2 = factor(.data$Module.2, levels = mods)) #%>%
    #         add_count(xlinkedModulPair, name="numMPSM")
  }
  if (ions && all(c("MSMS.Ions.1", "MSMS.Ions.2") %in% names(datTab))) {
    datTab <- productIonFeatures(datTab, workers)
  }
  return(datTab)
}

addPairSupport <- function(datTab) {
  datTab$.evidenceWeight <- crosslinkEvidenceWeight(datTab$Score.Diff)
  datTab <- datTab %>%
    add_count(.data$xlinkedResPair, name="numCSM") %>%
    group_by(.data$xlinkedResPair) %>%
    mutate(
      wtCSM = log1p(sum(.data$Score.Diff >= 15)),
      CSMsupport = log1p(pmax(
        0,
        sum(.data$.evidenceWeight) - .data$.evidenceWeight
      ))
    ) %>%
    ungroup()
  uniqueProtCount <- datTab %>%
    select("xlinkedProtPair", "xlinkedResPair", "Score.Diff") %>%
    group_by(.data$xlinkedProtPair, .data$xlinkedResPair) %>%
    filter(.data$Score.Diff == max(.data$Score.Diff)) %>%
    slice(1) %>%
    mutate(.urpEvidenceWeight = crosslinkEvidenceWeight(.data$Score.Diff)) %>%
    group_by(.data$xlinkedProtPair) %>%
    add_count(name = "numURP") %>%
    mutate(
      wtURP = log1p(sum(.data$Score.Diff >= 15)),
      URPsupport = log1p(pmax(
        0,
        sum(.data$.urpEvidenceWeight) - .data$.urpEvidenceWeight
      ))
    ) %>%
    ungroup() %>%
    select(-"Score.Diff", -".urpEvidenceWeight")
  datTab <- left_join(
    select(
      datTab,
      -any_of(c("numURP", "wtURP", "URPsupport"))
    ),
    uniqueProtCount,
    by = c("xlinkedProtPair", "xlinkedResPair")
  ) %>%
    select(-".evidenceWeight")
  datTab
}

crosslinkEvidenceWeight <- function(scoreDiff,
                                    floor = 5,
                                    center = 15,
                                    scale = 2.5) {
  scoreDiff <- as.numeric(scoreDiff)
  weight <- rep(0, length(scoreDiff))
  contributes <- !is.na(scoreDiff) & scoreDiff >= floor
  weight[contributes] <- stats::plogis(
    (scoreDiff[contributes] - center) / scale
  )
  weight
}

#' Count number of CSMs per URP and the number of URPs per PP
#'
#' @param datTab Parsed CLMS search results
#' @return A data frame
#' @export
#'
addXlinkCount <- function(datTab) {
  # calculatePairs has already encoded both keys as factors. Count each
  # distinct (protein pair, residue pair) once, including decoy mappings.
  res <- datTab$xlinkedResPair
  prot <- datTab$xlinkedProtPair
  if (is.factor(res) && is.factor(prot) && !anyNA(res) && !anyNA(prot) &&
      !dplyr::is_grouped_df(datTab) && !inherits(datTab, "rowwise_df") &&
      !"numURP" %in% names(datTab)) {
    distinct <- dplyr::distinct(datTab, .data$xlinkedProtPair, .data$xlinkedResPair)
    datTab$numCSM <- tabulate(res, nlevels(res))[res]
    datTab$numURP <- tabulate(distinct$xlinkedProtPair, nlevels(prot))[prot]
    return(invisible(datTab))
  }
  datTab <- datTab %>%
    add_count(.data$xlinkedResPair, name="numCSM")
  uniqueProtCount <- datTab %>%
    select(.data$xlinkedProtPair, .data$xlinkedResPair) %>%
    group_by(.data$xlinkedProtPair, .data$xlinkedResPair) %>%
    summarize(.groups="drop") %>%
    group_by(.data$xlinkedProtPair) %>%
    count(name = "numURP") %>%
    ungroup()
  datTab <- left_join(select(datTab, -any_of("numURP")), uniqueProtCount, by="xlinkedProtPair")
}

#' Classify a crosslink by the parent accessions of its two arms
#'
#' A target and its own decoy are `intraProtein`, although their protein and
#' residue identifiers remain distinct. When a parent accession is missing,
#' compare the two protein names as in legacy exports.
#'
#' @param datTab Parsed CLMS search results.
#' @return The input with `xlinkClass` set to `intraProtein` or `interProtein`.
#' @export
assignXLinkClass <- function(datTab) {
  if (!all(c("ProteinID.1", "ProteinID.2") %in% names(datTab))) {
    datTab <- assignProteinIDs(datTab)
  }
  first <- datTab$ProteinID.1
  second <- datTab$ProteinID.2
  same <- sub("^decoy@", "", first) == sub("^decoy@", "", second)
  if (all(c("Protein.1", "Protein.2") %in% names(datTab))) {
    missingAcc <- function(acc) {
      if (is.null(acc)) return(TRUE)
      is.na(acc) | !nzchar(trimws(as.character(acc)))
    }
    legacy <- legacyDecoy(first, datTab[["Decoy.Acc.1"]]) |
      legacyDecoy(second, datTab[["Decoy.Acc.2"]]) |
      missingAcc(datTab[["Acc.1"]]) | missingAcc(datTab[["Acc.2"]])
    if (any(legacy)) {
      same[legacy] <- as.character(datTab$Protein.1[legacy]) ==
        as.character(datTab$Protein.2[legacy])
    }
  }
  datTab$xlinkClass <- ifelse(same, "intraProtein", "interProtein")
  datTab
}

#' Determines the percent of the total ion current in a product ion spectra that
#' is matched by the crosslinked peptide annotation.
#'
#' If MS-Product is reporting `%TIC matched` that value is used. Otherwise
#' the value is calculated based on the number of ions matches.
#'
#' @param datTab Parsed CLMS search results.
#' @return A data frame
#' @export
#'
calculatePercentMatched <- function(datTab) {
  if ("Match.Int" %in% names(datTab)) {
    datTab$percMatched <- datTab$Match.Int
  } else if ("Num.Pks" %in% names(datTab) & "Num.Unmat" %in% names(datTab)) {
    num.Matched <- datTab$Num.Pks - datTab$Num.Unmat
    datTab$percMatched <- num.Matched / datTab$Num.Pks
  }
  return(datTab)
}

#' Calculate length of each peptide in amino acid residues.
#'
#' @param datTab Parsed CLMS search results.
#' @return A data frame
#' @export
#'
calculatePeptideLengths <- function(datTab) {
  datTab$Len.Pep.1 <- nchar(datTab$DB.Peptide.1)
  datTab$Len.Pep.2 <- nchar(datTab$DB.Peptide.2)
  return(datTab)
}

#' Are diagnostic/reporter ions (MH*/#) from cleavable crosslinking reagents detected?
#'
#' @param msms.ions Columns containing list of detected ions, must be present in Search Compare output.
#' @param msms.int  Columns with corresponding intensity values for detected ions.
#' @return A list of diagnostic ions and their intensities.
#' @seealso [calculateDiagnosticPairs()]
getDiagnosticMatches <- function(msms.ions, msms.int) {
  ions <- unlist(stringr::str_split(msms.ions, ";"))
  ints <- as.numeric(unlist(stringr::str_split(msms.int, ";")))
  total.int <- sum(ints, na.rm = T)
  #   max.int <- max(ints, na.rm=T)
  mh_a <- stringr::str_which(ions, "MH\\#")
  ion_a <- ions[mh_a]
  int_a <- sum(ints[mh_a]/total.int)
  mh_s <- stringr::str_which(ions, "MH\\*")
  ion_s <- ions[mh_s]
  int_s <- sum(ints[mh_s]/total.int)
  if (length(mh_a) == 0) ion_a <- NA
  if (length(mh_a) == 0) int_a <- 0
  if (length(mh_s) == 0) ion_s <- NA
  if (length(mh_a) == 0) int_a <- 0
  diagnostics <- list(ion_a, int_a, ion_s, int_s)
}

#' Determines which crosslinks contain matches to diagnostic/reporter ions (MH*/#)
#' from cleavable crosslinking reagents.
#'
#' @param datTab Parsed CLMS search results.
#' @param int.thresh Minimum intensity for diagnostic ion.
#' @return A data frame
#' @seealso [getDiagnosticMatches()]
#' @export
#'
calculateDiagnosticPairs <- function(datTab, int.thresh = 0.05) {
  datTab <- datTab %>%
    mutate(diagnostics.1 = purrr::map2(.data$MSMS.Ions.1, .data$MSMS.Intensities.1, getDiagnosticMatches),
           diagnostics.2 = purrr::map2(.data$MSMS.Ions.2, .data$MSMS.Intensities.2, getDiagnosticMatches),
           aaPair = purrr::map2_lgl(.data$diagnostics.1, .data$diagnostics.2, function(x, y) {
             if_else(x[[2]] > int.thresh & y[[2]] > int.thresh, T, F)}),
           ttPair = purrr::map2_lgl(.data$diagnostics.1, .data$diagnostics.2, function(x, y) {
             if_else(x[[4]] > int.thresh & y[[4]] > int.thresh, T, F)}),
           atPair = purrr::map2_lgl(.data$diagnostics.1, .data$diagnostics.2, function(x, y) {
             if_else(x[[2]] > int.thresh & y[[4]] > int.thresh, T, F)}),
           taPair = purrr::map2_lgl(.data$diagnostics.1, .data$diagnostics.2, function(x, y) {
             if_else(x[[4]] > int.thresh & y[[2]] > int.thresh, T, F)})
    )
  datTab <- datTab %>%
    mutate(diagnosticPair = purrr::pmap_lgl(list(datTab$aaPair,datTab$ttPair,datTab$taPair,datTab$atPair),
                                            function(a,b,c,d) sum(a,b,c,d, na.rm=T) >= 1)
    )
}

#' Determines if diagnostic/reporter ions from cleavable crosslinkers are present
#' across linked MS2 scans.
#'
#' For instance, when sequential MS2-CID and MS2-ETD are triggered on the same precursor ion.
#' `calculateCrossDiagnosticPairs()` looks for the `MH*/#-ion` in the CID scan, but
#' annotated it as having been found in both scans. Requires a `masterScanFile` typically
#' generated from PAVA processed mgf files.
#'
#' This function is mostly intended for internal testing and development.
#'
#' @param datTab.etd Parsed CLMS table that is not expected to contain diagnostic ions (does not need to be ETD)
#' @param datTab.cid Parsed CLMS table that is expected to contain diagnostic ions (typical MS2-CID)
#' @param masterScanFile Master scan file that charts the dependencies between different scans.
#' @return A data frame
#' @seealso [calculateDiagnosticPairs()]
#' @export
#'
calculateCrossDiagnosticPairs <- function(datTab.etd, datTab.cid, masterScanFile) {
  datTab.etd <- datTab.etd %>%
    mutate(Fraction = stringr::str_replace_all(.data$Fraction, "_FTMSms2[[a-z]]+$", ""))
  datTab.cid <- datTab.cid %>%
    mutate(Fraction = stringr::str_replace_all(.data$Fraction, "_FTMSms2[[a-z]]+$", ""))
  masterScanFile <- masterScanFile %>%
    mutate(fraction = stringr::str_replace_all(.data$fraction, "_FTMSms2[[a-z]]+$", ""))
  datTab.etd <- left_join(datTab.etd, select(masterScanFile, .data$fraction, .data$ms2cidScanNo, .data$ms2etdScanNo),
                          by=c("Fraction"="fraction", "MSMS.Info"="ms2etdScanNo"))
  datTab.etd <- left_join(datTab.etd, select(datTab.cid, .data$Fraction, .data$MSMS.Info, .data$diagnosticPair),
                          by=c("Fraction"="Fraction", "ms2cidScanNo"="MSMS.Info"),
                          suffix=c("",".cross"))
  datTab.etd <- datTab.etd %>%
    mutate(diagnosticPair.cross = if_else(is.na(.data$diagnosticPair.cross), F, .data$diagnosticPair.cross))
  return(datTab.etd)
}

#' Determines which crosslinks contain matches to diagnostic/reporter ions (P,PL,PLK)
#' from non-cleavable crosslinking reagents such as DSS/BS3.
#'
#' Analog of `getDiagnosticMatches()` for non-cleavable crosslinkers. Looks for P, PL, PLK type ions.
#'
#' @param msms.ions Columns containing list of detected ions, must be present in Search Compare output.
#' @param msms.int  Columns with corresponding intensity vaues fro detected ions.
#' @return A list of p-type ions and their intensities
#' @seealso [getDiagnosticMatches()], [calculateDiagnosticPairsNonCleavable]
getDiagnosticMatchesNonCleavable <- function(msms.ions, msms.int) {
  ions <- unlist(stringr::str_split(msms.ions, ";"))
  ints <- as.numeric(unlist(stringr::str_split(msms.int, ";")))
  total.int <- sum(ints, na.rm = T)
  mh_p <- stringr::str_which(ions, "P[^\\+\\-]")
  ion_p <- ions[mh_p]
  int_p <- sum(ints[mh_p]/total.int)
  if (length(mh_p) == 0) ion_p <- NA
  if (length(mh_p) == 0) int_p <- 0
  diagnostics <- list(ion_p, int_p)
}

#' Determines which crosslinks contain matches immonium related ions (P, PL, PLK)
#' resulting from dissociation of non-cleavable crosslinking reagents such as BS3.
#'
#' Analog of `calculateDiagnosticPairs()` for non-cleavable crosslinkers
#'
#' @param datTab parsed CLMS search results
#' @return A data frame
#' @seealso [getDiagnosticMatchesNonCleavable()], [calculateDiagnosticPairs()]
#' @export
#'
calculateDiagnosticPairsNonCleavable <- function(datTab) {
  datTab <- datTab %>%
    mutate(diagnostics.1 = purrr::map2(.data$MSMS.Ions.1, .data$MSMS.Intensities.1, getDiagnosticMatchesNonCleavable),
           diagnostics.2 = purrr::map2(.data$MSMS.Ions.2, .data$MSMS.Intensities.2, getDiagnosticMatchesNonCleavable),
           ppPair = purrr::map2_lgl(.data$diagnostics.1, .data$diagnostics.2, function(x, y) {
             if_else(x[[2]] > 0.01 & y[[2]] > 0.01, T, F)}),
           diagnosticPair = .data$ppPair
    )
}

#' Parses the list matched product ions and translate to peptide bond position.
#'
#' @param msms.ions List of product ion matches found in Search Compare output
#' @param pep.len Length of peptide
#' @param max_missing Maximum number of missing cleavage positions allowed in a
#'   gapped ion ladder.
#' @return A numeric vector of bond cleavage indicies
#' @seealso [calculateProductIons()]
#'
getProductIonMatches <- function(msms.ions, pep.len, max_missing = 1) {
  # Helper for empty / missing inputs
  empty_result <- function() {
    list(
      ion_indicies = numeric(0),
      n_bonds_possible = max(pep.len - 1, 0),
      n_bonds_observed = 0,
      longest_ladder = 0,
      longest_gapped_ladder_observed = 0,
      Perc.Gapped.Ladder = 0
    )
  }

  if (is.na(msms.ions) || msms.ions == "" || is.na(pep.len) || pep.len < 2) {
    return(empty_result())
  }

  ions <- unlist(stringr::str_split(msms.ions, ";"))
  # N-terminal ions: b/c
  # Allows b7, b*7, b#7, b*#7, etc.
  # Excludes neutral-loss variants where the number is immediately followed by "-"
  n_indicies <- stringr::str_match(
    ions,
    "^[bc][\\*\\#]*([0-9]+)(?!\\-)"
  )[, 2] |>
    as.numeric()
  # C-terminal ions: y/z
  c_indicies <- stringr::str_match(
    ions,
    "^[yz][\\*\\#]*([0-9]+)(?!\\-)"
  )[, 2] |>
    as.numeric()

  c_indicies <- pep.len - c_indicies
  ion_indicies <- union(n_indicies, c_indicies) %>%
    sort()

  # Keep only valid backbone cleavage positions
  ion_indicies <- ion_indicies[
    !is.na(ion_indicies) &
      ion_indicies >= 1 &
      ion_indicies <= (pep.len - 1)
  ]

  n_bonds_possible <- pep.len - 1

  if (length(ion_indicies) == 0) {
    return(empty_result())
  }

  # A gap never shrinks when extending the right edge. Advance the left
  # edge until the window fits. Only the best observed count is returned.
  longest_ladder <- max(diff(c(0L, which(diff(ion_indicies) != 1), length(ion_indicies))))
  best_observed <- 1
  left <- 1L
  for (right in seq_along(ion_indicies)) {
    while (left < right &&
           ion_indicies[right] - ion_indicies[left] - (right - left) > max_missing) {
      left <- left + 1L
    }
    best_observed <- max(best_observed, right - left + 1)
  }

  list(
    ion_indicies = ion_indicies,
    n_bonds_possible = n_bonds_possible,
    n_bonds_observed = length(ion_indicies),
    longest_ladder = longest_ladder,
    longest_gapped_ladder_observed = best_observed,
    Perc.Gapped.Ladder = best_observed / n_bonds_possible
  )
}


#' Calculates the number of distinct backbone bond-cleavages observed as in the product ion spectrum.
#'
#' N-terminal ions (b-, c-) and C-terminal ions (y-, z-) are translated into a bond index.
#' It is the number of unique bond indicies that is calculated here.
#'
#' @param datTab Parsed CLMS search results.
#' @return A data frame
#' @export
#'
calculateProductIons <- function(datTab) {
  productIonFeatures(datTab, 1L)
}

productIonFeatures <- function(datTab, workers) {
  # All three features come from the same match. Peptide length is part
  # of the key because it determines C-terminal cleavage positions.
  features <- function(ions, len) {
    keys <- tibble::tibble(ions = ions, len = len)
    groups <- dplyr::group_indices(dplyr::group_by(keys, .data$ions, .data$len))
    unique.rows <- match(seq_len(max(c(0L, groups))), groups)
    measure <- function(i) {
      matches <- getProductIonMatches(ions[[i]], len[[i]])
      c(matches$n_bonds_observed, matches$longest_gapped_ladder_observed,
        matches$Perc.Gapped.Ladder)
    }
    # Partition unique keys, not spectra, and return only three numbers per key.
    n <- length(unique.rows)
    if (workers == 1L || n < 2L) {
      values <- vapply(unique.rows, measure, numeric(3))
    } else {
      chunks <- min(workers, n)
      parts <- workerMap(seq_len(chunks), workers, function(j) {
        first <- floor((j - 1) * n / chunks) + 1
        last <- floor(as.double(j) * n / chunks)
        vapply(unique.rows[first:last], measure, numeric(3))
      }, "Product ion")
      values <- do.call(cbind, parts)
    }
    values[, groups, drop = FALSE]
  }
  first <- features(datTab$MSMS.Ions.1, datTab$Len.Pep.1)
  second <- features(datTab$MSMS.Ions.2, datTab$Len.Pep.2)
  datTab$numProdIons.1 <- as.integer(first[1, ])
  datTab$numProdIons.2 <- as.integer(second[1, ])
  datTab$ladderLen.1 <- as.integer(first[2, ])
  datTab$ladderLen.2 <- as.integer(second[2, ])
  datTab$Perc.Ladder.1 <- first[3, ]
  datTab$Perc.Ladder.2 <- second[3, ]
  datTab
}

#' Exclude crosslinks or CSMs below a threshold number of bond cleavages matched per peptide.
#'
#' @param datTab Parsed CLMS search results.
#' @param minProducts.1 Number of bonds cleaved in peptide 1.
#' @param minProducts.2 Number of bonds cleaved in peptide 2.
#' @return A data frame
#' @seealso [calculateProductIons()], [getProductIonMatches()]
#' @export
#'
productIonFilter <- function(datTab, minProducts.1 = 3, minProducts.2 = 3) {
  datTab <- datTab %>%
    filter(.data$numProdIons.1 >= minProducts.1, .data$numProdIons.2 >= minProducts.2)
}

#' Prefilter crosslinks or CSMs by length of each peptide.
#'
#' @param datTab Parsed CLMS search results.
#' @param minLen Mimum peptide length, as number of amino acid residues.
#' @param maxLen Maximum peptide length, as number of amino acid residues.
#' @return A data frame
#' @export
#'
lengthFilter <- function(datTab, minLen, maxLen) {
  datTab <- datTab[datTab$Len.Pep.2 >= minLen & datTab$Len.Pep.1 >= minLen,]
  datTab <- datTab[datTab$Len.Pep.2 <= maxLen & datTab$Len.Pep.1 <= maxLen,]
  return(datTab)
}

#' Prefilter crosslinks or CSMs by Prospector Score of each peptide.
#'
#' @param datTab Parsed CLMS search results.
#' @param minScore Minimum Protein Prospector Score for each individual peptide
#' @return A data frame
#' @export
#'
scoreFilter <- function(datTab, minScore=0) {
  datTab <- datTab[datTab$Sc.1 >= minScore & datTab$Sc.2 >= minScore,]
  return(datTab)
}

#' Parent function for summarization. CLMS data is grouped by summarization variable
#' and the best scoring CSM from the group is chosen as the representative
#'
#' @param datTab Parsed CLMS search results.
#' @param summarizationVar variable to summarize on
#' @param classifier Column name in `datTab` used as the classifier to use to rank hits.
#' @param retainGroups Should pre-existing grouping of datTab be retained?
#' @keywords internal
#' @returns A data frame
#' @export
#'
bestPair <- function(datTab,
                     summarizationVar = xlinkedResPair,
                     classifier = SVM.score,
                     retainGroups = TRUE) {
  summarizationVar <- ensym(summarizationVar)
  classifier <- ensym(classifier)
  grouped <- group_by(datTab, !!summarizationVar, .add = retainGroups)
  scores <- datTab[[rlang::as_name(classifier)]]
  if (!dplyr::is_grouped_df(datTab) && !inherits(datTab, "rowwise_df") &&
      is.numeric(scores) && !anyNA(scores)) {
    # Preserve dplyr group order and the first input row for tied maxima.
    # Rank only indices, then subset the wide table once.
    groups <- dplyr::group_indices(grouped)
    ranked <- order(groups, -scores, method = "radix")
    winners <- ranked[!duplicated(groups[ranked])]
    return(dplyr::slice(dplyr::ungroup(grouped), winners))
  }
  grouped %>%
    filter(n() > 0) %>%
    filter(!!classifier == max(!!classifier)) %>%
    slice(1) %>%
    ungroup(!!summarizationVar)
}

#' Summarize on Unique Residue Pairs (URPs)
#'
#' The default behaviour is to summarize residue-pairs within existing groups.
#' This would typically be different experimental conditions. To overwrite and
#' calculate the residue-pairs on the entire data table seq the `retainGroup` option
#' to `False`.
#' @param datTab Parsed CLMS search results.
#' @param classifier Column name in `datTab` used as the classifier to use to rank hits.
#' @param retainGroups Will retain pre-existing group in the data frame when apply the summarization.
#' @return A data frame
#' @seealso [bestPepPair()], [bestProtPair()], [bestModPair()]
#' @export
#'
bestResPair <- function(datTab,
                        classifier = SVM.score,
                        retainGroups = TRUE) {
  bestPair(
    datTab,
    summarizationVar = xlinkedResPair,
    classifier = {{ classifier }},
    retainGroups = retainGroups
  )
}

#' Summarize on Peptide Pairs
#'
#' The default behaviour is to summarize peptide-pairs within existing groups.
#' This would typically be different experimental conditions. To overwrite and
#' calculate the peptide-pairs on the entire data table seq the `retainGroup` option
#' to `False`.
#' @param datTab Parsed CLMS search results.
#' @param classifier Column name in `datTab` used as the classifier to use to rank hits.
#' @param retainGroups Will retain pre-existing group in the data frame when apply the summarization.
#' @return A data frame
#' @seealso [bestResPair()], [bestProtPair()], [bestProtPair()]
#' @export
#'
bestPepPair <- function(datTab,
                        classifier = SVM.score,
                        retainGroups = TRUE) {
  bestPair(
    datTab,
    summarizationVar = xlinkedPepPair,
    classifier = {{ classifier }},
    retainGroups = retainGroups
  )
}

#' Summarize on Protein Pairs (PPs)
#'
#' The default behaviour is to summarize protein-pairs within existing groups.
#' This would typically be different experimental conditions. To overwrite and
#' calculate the protein-pairs on the entire data table seq the `retainGroup` option
#' to `False`.
#' @param datTab Parsed CLMS search results.
#' @param classifier Column name in `datTab` used as the classifier to use to rank hits.
#' @param retainGroups Will retain pre-existing group in the data frame when apply the summarization.
#' @return A data frame
#' @seealso [bestResPair()], [bestPepPair()], [bestModPair()]
#' @export
#'
bestProtPair <- function(datTab,
                        classifier = SVM.score,
                        retainGroups = TRUE) {
  bestPair(
    datTab,
    summarizationVar = xlinkedProtPair,
    classifier = {{ classifier }},
    retainGroups = retainGroups
  )
}

#' Summarize on Module Pairs (MPs)
#'
#' The default behaviour is to summarize moudle-pairs within existing groups.
#' This would typically be different experimental conditions. To overwrite and
#' calculate the module-pairs on the entire data table seq the `retainGroup` option
#' to `False`.
#' @param datTab Parsed CLMS search results.
#' @param classifier Column name in `datTab` used as the classifier to use to rank hits.
#' @param retainGroups Will retain pre-existing group in the data frame when apply the summarization.
#' @return A data frame
#' @seealso [bestResPair()], [bestPepPair()], [bestProtPair()]
#' @export
#'
bestModPair <- function(datTab,
                        classifier = SVM.score,
                        retainGroups = TRUE) {
  bestPair(
    datTab,
    summarizationVar = xlinkedModulPair,
    classifier = {{ classifier }},
    retainGroups = retainGroups
  )
}
