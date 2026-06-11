# svytmle 0.1.0

* Initial package build around the certified five-arm survey-TMLE engine of
  Karim (2025, submitted): `svytmle()` takes a `survey::svydesign` plus an
  outcome/treatment/covariate specification and returns the population ATE
  with a design-based (Taylor linearization) SE and t-reference CI
  (df = #PSU - #strata).
* Defaults are the paper's certified cross-fitted estimator exactly:
  PSU-level cross-fitting with balanced (cyclic-size, randomized) fold
  allocation within strata,
  unweighted out-of-fold nuisance fits, [0.05, 0.95] truncation of the
  out-of-fold propensity, survey weights only at the targeting and variance
  steps, and the arm-specific two-parameter fluctuation (epsilon0, epsilon1)
  on (H0W, H1W) via the `tmle` engine with an unweighted EIF reconstruction.
* `arms = "all"` reproduces the paper's five-arm benchmark in the as-run
  order; equivalence with the reference implementation is verified by the
  tests in `tests/testthat/` and the scripts in `inst/equivalence/`.
* Ships the paper's simulation DGP (`make_population()`, `draw_sample()`).
