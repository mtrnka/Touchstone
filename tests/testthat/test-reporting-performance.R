test_that("report counts agree with full pair support after filtering", {
  x <- data.frame(
    Acc.1 = c("A", "B", "A", "dec1", "dec2"), Acc.2 = c("B", "A", "B", "B", "B"),
    Protein.1 = c("A", "B", "A", "C", "C"), Protein.2 = c("B", "A", "B", "B", "B"),
    XLink.AA.1 = c(10, 20, 11, 10, 10), XLink.AA.2 = c(20, 10, 20, 20, 20),
    DB.Peptide.1 = "AAA", DB.Peptide.2 = "BBB", Score.Diff = c(15, 15, 21, 8, 12)
  )
  missing <- x
  missing$Score.Diff[1] <- NA
  for (input in list(x, x[-2, ], missing)) {
    full <- calculatePairs(input)
    light <- calculatePairData(input, support = FALSE, ions = FALSE)
    keep <- setdiff(names(full), c("CSMsupport", "URPsupport", "wtCSM", "wtURP"))
    expect_identical(light[keep], full[keep])
  }
})

test_that("ion summaries preserve row order, length-specific matches and empty rows", {
  x <- data.frame(
    MSMS.Ions.1 = c("b1;y3", "b1;y3", NA, "b1;y3"), Len.Pep.1 = c(4, 6, 8, 4),
    MSMS.Ions.2 = c("b1;b3;b5;b6;b7", "", NA, "b1"), Len.Pep.2 = 8
  )
  out <- calculateProductIons(x)
  expect_identical(out$numProdIons.1, c(1L, 2L, 0L, 1L))
  expect_identical(out$ladderLen.2, c(4L, 0L, 0L, 1L))
  expect_identical(out$Perc.Ladder.1, c(1/3, 2/5, 0, 1/3))
  expect_identical(calculateProductIons(x[0, ]), out[0, ])
  for (gaps in 0:2) {
    match <- getProductIonMatches(x$MSMS.Ions.2[1], 8, gaps)
    expect_identical(match$longest_ladder, 3L)
    expect_equal(match$longest_gapped_ladder_observed, 3 + gaps)
  }
})
