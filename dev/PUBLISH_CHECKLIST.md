# Checking a package release

Build with `R CMD build --user=builder .`. On Windows the tar member headers can still record the login name. Create an empty output folder and run `python dev/normalize-tar-owner.py svytmle_0.1.4.tar.gz release/svytmle_0.1.4.tar.gz` (using `release` as that folder). Run `R CMD check --as-cran` on the archive in the output folder. Install the archive in its own R library before building the site with `pkgdown::build_site(install = FALSE)`. The build renders all seven vignettes. The NHANES downloads and model fits run separately from the website build.

## Numerical checks

- From a scratch directory, run `Rscript /path/to/package/dev/check-paired-paper.R /path/to/package/vignettes/nhanes-paired-sleep.Rmd`. It downloads the public survey tables on first use and checks the primary and forest fits. Use the pinned 0.1.3.9000 and the candidate in separate R sessions. Version 0.1.4 also checks the four forest weights.
- From the package checkout, run `testthat::test_local()`. For the extended suite set `NOT_CRAN=true`, `SVYTMLE_EXTENDED=1` and `SVYTMLE_NHANES_DIR` to the earlier analysis root containing the completed NHANES frames and archived summary. The installed equivalence notes give the public sources.
- Open `docs/index.html` and the paired-stratum sleep article. Check internal links, the public data links, the displayed estimates, and the package version. Inspect the built source archive and generated pages for unintended files or identifying build metadata.
