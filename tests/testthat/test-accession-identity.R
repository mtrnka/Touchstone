test_that("Search Compare accessions distinguish repeated names and decoy parents", {
  x <- data.frame(
    a = c("I1KZS5", "P1", "decoy", "decoy", "decoy", "decoy", "decoy"),
    da = c(NA, NA, "P1", "P2", "P3", "P1", " "),
    b = c("I1MZU5", "decoy", "P1", "P1", "decoy", "decoy", "P1"),
    db = c(NA, "P1", NA, NA, "P2", "P1", NA),
    p1 = "Uncharacterized protein",
    p2 = c("Uncharacterized protein", "Different name", rep("Uncharacterized protein", 5)),
    XLink.AA.1 = c(10, 20, rep(10, 5)), XLink.AA.2 = c(20, 10, rep(20, 5)),
    DB.Peptide.1 = "AAA", DB.Peptide.2 = "BBB", Score.Diff = 15
  )
  names(x)[1:6] <- c("Acc #", "Decoy Acc #", "Acc #", "Decoy Acc #",
                     "Protein Name", "Protein Name")
  f <- tempfile()
  write.table(x, f, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
  d <- suppressMessages(readProspectorXLOutput(f))
  expect_identical(as.character(d$Decoy), c("Target", "Decoy", "Decoy", "Decoy",
                                            "DoubleDecoy", "DoubleDecoy", "Decoy"))
  expect_identical(d$xlinkClass, paste0(c("inter","intra","intra","inter",
                                          "inter","intra","intra"), "Protein"))
  expect_identical(d$Protein.1, x[[5]])
  expect_equal(d$numCSM, c(1, 2, 2, 1, 1, 1, 1))
  expect_equal(d$numURP, rep(1, 7))
  expect_equal(d$xlinkedProtPair[2], d$xlinkedProtPair[3])
  expect_match(as.character(d$xlinkedProtPair[4]), "decoy@P2")
  expect_match(as.character(d$xlinkedResPair[4]), "10.decoy@P2", fixed = TRUE)
  expect_match(as.character(d$xlinkedProtPair[7]), "decoy@Uncharacterized protein")
  expect_identical(d$Res.1[7], "10.decoy")
  expect_equal(calculatePairs(d)$xlinkedResPair, d$xlinkedResPair)
})

test_that("legacy decoys use protein names and keep the old residue keys", {
  d <- data.frame(Acc.1 = c("decoy", "P1"), Acc.2 = "P2",
                  Protein.1 = "common", Protein.2 = "common",
                  XLink.AA.1 = 5, XLink.AA.2 = 8, DB.Peptide.1 = "A",
                  DB.Peptide.2 = "B", Score.Diff = 10)
  expect_identical(assignXLinkClass(d)$xlinkClass, c("intraProtein", "interProtein"))
  p <- calculatePairs(d)
  expect_match(as.character(p$xlinkedProtPair[1]), "decoy@common")
  expect_identical(p$Res.1, c("5.decoy", "5.P1"))
  d$Decoy.Acc.1 <- c(NA_character_, "P2")
  expect_identical(assignXLinkClass(d)$xlinkClass, c("intraProtein", "interProtein"))
  expect_identical(calculatePairs(d)$xlinkedResPair, p$xlinkedResPair)
})

test_that("parent identity determines class but sequence identity determines support", {
  d <- data.frame(
    Acc.1 = c("P1", "P1", "decoy", "decoy", "decoy", "decoy"),
    Acc.2 = c("P1", "decoy", "P1", "decoy", "decoy", "P1"),
    Decoy.Acc.1 = c(NA, NA, "P1", "P1", "P1", "P2"),
    Decoy.Acc.2 = c(NA, " P1 ", NA, "P1", "P2", NA),
    Protein.1 = "common", Protein.2 = "common",
    XLink.AA.1 = c(10, 10, 20, 10, 10, 20),
    XLink.AA.2 = c(20, 20, 10, 20, 20, 10),
    Start.1 = 1, Start.2 = 1, End.1 = 25, End.2 = 25,
    DB.Peptide.1 = "AAA", DB.Peptide.2 = "BBB", Score.Diff = 20
  )
  ids <- assignProteinIDs(d)
  expect_identical(ids$ProteinID.1, c("P1","P1",rep("decoy@P1",3),"decoy@P2"))
  expect_identical(ids$ProteinID.2, c("P1","decoy@P1","P1","decoy@P1","decoy@P2","P1"))
  expect_identical(ids[names(d)], d)
  expect_identical(assignProteinIDs(ids), ids)
  expect_identical(setdiff(names(ids), names(d)), c("ProteinID.1", "ProteinID.2"))
  labeled <- calculateDecoys(ids)
  expect_identical(labeled[names(ids)], ids)
  expect_identical(calculateDecoys(d)$Decoy, labeled$Decoy)
  expect_identical(setdiff(names(calculateDecoys(d)), names(d)), c("Decoy", "Decoy2"))
  cls <- assignXLinkClass(labeled)
  expect_identical(cls$xlinkClass, rep(c("intraProtein","interProtein"), c(4,2)))
  expect_identical(assignXLinkClass(d)$xlinkClass, cls$xlinkClass)
  p <- calculatePairs(cls)
  expect_identical(p$Res.1, paste(d$XLink.AA.1, ids$ProteinID.1, sep = "."))
  expect_identical(p$Res.2, paste(d$XLink.AA.2, ids$ProteinID.2, sep = "."))
  expect_equal(p$numCSM, c(1, 2, 2, 1, 1, 1))
  expect_equal(length(unique(p$xlinkedProtPair)), 5)
  expect_equal(length(unique(p$xlinkedResPair)), 5)
  expect_identical(calculatePairs(d)$xlinkedResPair, p$xlinkedResPair)
  ids$Decoy.Acc.1[6] <- "P1"
  expect_identical(assignProteinIDs(ids)$ProteinID.1[6], "decoy@P1")
})

test_that("renaming an accession refreshes previously resolved IDs", {
  d <- assignProteinIDs(data.frame(
    Acc.1 = "P1", Acc.2 = "P2", XLink.AA.1 = 5, XLink.AA.2 = 10,
    DB.Peptide.1 = "AAA", DB.Peptide.2 = "BBB", Score.Diff = 12
  ))
  renamed <- renameProtein(d, "P1", "P3")
  expect_identical(renamed$ProteinID.1, "P3")
  expect_identical(renamed$Res.1, "5.P3")
  expect_identical(as.character(renamed$xlinkedProtPair), "P2::P3")
})


test_that("assignProteinIDs is independent of classification and handles partial exports", {
  x <- data.frame(
    Acc.1 = factor(c("P1", "decoy", "r1_P1", "DECOY_P1")),
    Acc.2 = "P2", Protein.1 = c("P", "A", "B", NA),
    Decoy.Acc.1 = factor(c("ignore", "  P1 ", " ", NA)),
    Decoy = "unchanged", xlinkClass = "unchanged"
  )
  ids <- assignProteinIDs(x)
  expect_identical(ids[names(x)], x)
  expect_identical(ids$ProteinID.1, c("P1", "decoy@P1", "decoy@B", "decoy@DECOY_P1"))
  expect_identical(ids$ProteinID.2, rep("P2", 4))
  expect_identical(assignProteinIDs(x[0, ]), ids[0, ])
  expect_error(assignProteinIDs(data.frame(Acc.1 = "A")), "Acc.2")
  expect_error(assignProteinIDs(NULL), "data frame")
})
