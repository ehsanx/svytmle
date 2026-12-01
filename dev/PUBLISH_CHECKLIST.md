# svytmle — publish checklist (dev note, not shipped)

The 0.1.4 candidate is on `codex/manuscript-package` with the generated site in `docs/` for review. The manuscript reproduction archive stays at `859d5b2`. The release, repository visibility and site deployment are separate maintainer decisions after review.

## Reproduce the 0.1.4 review checks

* Build the source archive with `R CMD build .`, then run `R CMD check svytmle_0.1.4.tar.gz`. The full check includes the PDF manual and rebuilds the seven vignettes.
* To include legacy fixtures and the older E3 application, set `NOT_CRAN=true`, `SVYTMLE_EXTENDED=1` and `SVYTMLE_NHANES_DIR` to the earlier survey-tmle2 checkout before running `testthat::test_local()`. The installed equivalence notes explain how to compare all 20 published rows with the July ARC output.
* To replay the current manuscript checks, install this candidate into a separate R library with the manuscript dependencies and `ranger`. From the root of the manuscript checkout at `c51c76f`, run the following command, substituting three local paths. It checks the primary and forest estimates against the manuscript, plus the fold assignments and forest coefficients.

  ```sh
  Rscript /path/to/svytmle/dev/check-paired-paper.R /path/to/Nhanes/raw /path/to/candidate-library estimate
  ```

* Build the review site with `pkgdown::build_site()` in the package checkout. Open `docs/index.html` for the site and `docs/articles/nhanes-paired-sleep.html` for the current paper's example.

## Historical checklist for 0.1.0

Status as of 2026-06-26: **CRAN-clean** (`R CMD check` 0 errors / 0 warnings / 0 notes),
bitwise-validated against the paper engine, all methodology present (incl. the S35/S36
benchmarks `variance_methods()` / `benchmark_compute()`), docs reframed to a general-purpose
package. Repo is **PRIVATE** on GitHub (`ehsanx/svytmle`, 0 forks), `master` at `7756193`.

## Before making the repo public
- [ ] **(optional) Fresh single-commit history.** The early commits show the package's
      "1-purpose / paper-reproduction origin", and `E:/GitHub` drive paths appear in 3
      historical commits (current files are clean). To start fresh:
      ```sh
      cd E:/GitHub/svytmle
      git branch backup/pre-fresh        # local safety net
      git checkout --orphan _fresh && git add -A && git commit -m "Initial commit"
      git branch -D master && git branch -m master && git push -f origin master
      ```
      Safe to do while private (no public cache). Recoverable from `backup/pre-fresh`.
- [ ] **(optional) Genericize private `survey-tmle2` references.** `inst/equivalence/*.R`
      (`SVYTMLE_REF` default `../survey-tmle2`) and the `PROVENANCE:` `#` comments in `R/*.R`
      name the author's private working repo. The PUBLIC reference is `Survey-TMLE-codes`
      (already cited in the README + `inst/equivalence/README.md`). Decide whether to leave
      the dev-only references (mild) or repoint them to `Survey-TMLE-codes`. Not user-facing.
- [ ] **Maintainer email** is `ehsan.karim@gmail.com` (set deliberately) — confirm it's the
      address you want public.

## Making it public + the docs site
- [ ] Flip the repo to **public** in GitHub Settings (or `gh repo edit ehsanx/svytmle --visibility public`).
- [ ] **Enable GitHub Pages**: Settings → Pages → *Deploy from a branch* → `master` / `/docs`
      (or `gh api -X POST repos/ehsanx/svytmle/pages -f 'source[branch]=master' -f 'source[path]=/docs'`).
      The pkgdown site then goes live at https://ehsanx.github.io/svytmle/ (URL already in
      DESCRIPTION/_pkgdown.yml). The `docs/` site is committed in-repo (no CI) — rebuild manually
      after any change: `pkgdown::build_site()` then commit (or add a pkgdown GitHub Action).
- [ ] (optional) tag a release: `git tag v0.1.0 && git push origin v0.1.0`.

## If going to CRAN
- [ ] Run win-builder (devel + release) and R-hub / GitHub-Actions macOS checks.
- [ ] `cran-comments.md` exists; update the test-environments section with the results above.
- [ ] Vignettes are precomputed (CRAN-safe); examples use small `SL.glm` libraries; the heavy
      bootstrap example is `\dontrun`.

## Gotchas
- ⚠ `devtools::load_all()` segfaults in this environment with the tmle/SuperLearner native libs.
  Smoke-test via the **installed** package from a **script file**:
  `Rscript -e 'install.packages(".", repos=NULL, type="source", quiet=TRUE)'` then
  `Rscript dev/smoke_bench.R`. (Do NOT use `Rscript -e` for the heavy fits.)
- `dev/` is `.Rbuildignore`d (not in the package build) but tracked in git.
