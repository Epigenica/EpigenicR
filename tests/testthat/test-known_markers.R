test_that(".read_known_markers_file parses plain text, skipping comments/blanks", {
  f <- withr::local_tempfile(lines = c(
    "# a comment", "", "H3K4me3", "  5mC  ", "# another", "DNAme"
  ))
  expect_identical(
    EpigenicR:::.read_known_markers_file(f),
    c("H3K4me3", "5mC", "DNAme")
  )
})

test_that(".read_known_markers_file returns character(0) for a missing path", {
  expect_identical(
    EpigenicR:::.read_known_markers_file(file.path(tempdir(), "does-not-exist.txt")),
    character(0)
  )
})

test_that("known_markers() respects the option override tier", {
  f <- withr::local_tempfile(lines = c("MyMark1", "MyMark2"))
  withr::local_options(EpigenicR.known_markers_file = f)

  km <- known_markers()
  expect_identical(as.character(km), c("MyMark1", "MyMark2"))
  expect_match(attr(km, "source"), "^option")
  expect_identical(attr(km, "path"), f)
})

test_that("add_known_marker()/remove_known_marker() edit the option-overridden file", {
  f <- withr::local_tempfile(lines = c("H3K4me3"))
  withr::local_options(EpigenicR.known_markers_file = f)

  expect_message(add_known_marker("H4K20me3"), "Added")
  expect_true("H4K20me3" %in% known_markers())

  expect_message(add_known_marker("H4K20me3"), "Already present")

  expect_message(remove_known_marker("H4K20me3"), "Removed")
  expect_false("H4K20me3" %in% known_markers())

  expect_warning(remove_known_marker("NotThere"), "Not found")
})

test_that("known_markers() falls back to the package default if the resolved file is empty", {
  f <- withr::local_tempfile(lines = character(0))
  withr::local_options(EpigenicR.known_markers_file = f)

  km <- known_markers()
  expect_true("H3K4me3" %in% km)
  expect_match(attr(km, "source"), "package default")
})

test_that("reset_known_markers() restores the package default via a mocked user file", {
  tmp_user_file <- withr::local_tempfile()
  testthat::local_mocked_bindings(
    .known_markers_user_file = function() tmp_user_file,
    .package = "EpigenicR"
  )

  restored <- reset_known_markers()
  expect_true("H3K4me3" %in% restored)
  expect_identical(
    sort(restored),
    sort(EpigenicR:::.read_known_markers_file(EpigenicR:::.known_markers_default_file()))
  )
})

test_that(".extract_marker_metadata() warns when falling back to a positional marker guess", {
  # Doesn't match the primary <project>_<batch>_<marker>_<rerun>_<sample>_<rep>.<genome>.<scaled|unscaled>.bw
  # pattern (no rep/pooled token, no genome/scaling suffix) and "WeirdMark"
  # isn't a known marker -- forces the positional-guess fallback.
  # Option override keeps this from touching the real per-user config dir.
  f <- withr::local_tempfile(lines = c("H3K4me3"))
  withr::local_options(EpigenicR.known_markers_file = f)

  bw_files <- "SampleA_WeirdMark_extra.bw"
  expect_warning(
    EpigenicR:::.extract_marker_metadata(bw_files),
    "Could not match a known marker"
  )
})
