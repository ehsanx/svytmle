test_that("the paired-stratum configuration reproduces the paper pin", {
  ref <- readRDS(testthat::test_path("fixtures", "ref_paired_859d5b2.rds"))
  skip_if(!identical(ref$R, as.character(getRversion())) || !identical(ref$platform, R.version$platform),
          "R version or platform differs from the archived pin")
  for (pkg in names(ref$versions)) skip_if_not_installed(pkg)
  current <- vapply(names(ref$versions), function(p) as.character(utils::packageVersion(p)), character(1))
  skip_if(!identical(current, ref$versions), "dependency versions differ from the archived pin")
  expect_identical(suppressWarnings(paired_pin_values()), ref$values)
})
