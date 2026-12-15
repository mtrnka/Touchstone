test_that("missing xml2 preserves the parameter reader's NA contract", {
  reader <- readParamsFile
  environment(reader) <- list2env(list(
    requireNamespace = function(package, quietly) {
      expect_identical(package, "xml2")
      expect_true(quietly)
      FALSE
    }
  ), parent = environment(reader))
  expect_message(result <- reader("<parameters/>"), "optional package 'xml2'")
  expect_identical(result, NA)
})

test_that("XML parameter files still parse when xml2 is available", {
  skip_if_not_installed("xml2")
  expect_s3_class(readParamsFile("<parameters/>"), "xml_document")
})
