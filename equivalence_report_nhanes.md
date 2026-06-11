# svytmle equivalence report — gate (a): NHANES E1-E4 vs the locked preview
date: 2026-06-10 21:44:20 | R 4.5.1 | library SL.glm+SL.earth+SL.glmnet | seed 20260607

Gate criterion: the certified Fully-Aware-CF row (plus the FA/PA/NA single-fit rows) at the CSV's quoted 4-dp precision. The CV row is REPORT-ONLY: the locked CSV predates the certified engine's CV-arm fix (unweighted domain nuisances, survey-tmle2 commit 86c9f81, 2026-06-08), so the current engine — which this package matches bitwise — intentionally gives slightly different CV values. See the script header and equiv_nhanes_oldcv.R.

## E3 (E-cigarette use -> hypertension) — 1594 s, n_domain = 10736, 60 PSUs / 30 strata
- (report-only) Fully-Aware-CV / b: package 0.040993 vs locked 0.0404 — expected, pre-fix legacy CV row
- (report-only) Fully-Aware-CV / se: package 0.019900 vs locked 0.0204 — expected, pre-fix legacy CV row
- (report-only) Fully-Aware-CV / lcl: package 0.000353 vs locked -0.0013 — expected, pre-fix legacy CV row
- (report-only) Fully-Aware-CV / ucl: package 0.081634 vs locked 0.0821 — expected, pre-fix legacy CV row
- full-precision max |delta| vs locked RDS, Fully-Aware: 0.000e+00 (bitwise identical)
- full-precision max |delta| vs locked RDS, Partially-Aware: 0.000e+00 (bitwise identical)
- full-precision max |delta| vs locked RDS, Non-Aware: 0.000e+00 (bitwise identical)
- full-precision max |delta| vs locked RDS, Fully-Aware-CV: 1.689e-03
- full-precision max |delta| vs locked RDS, Fully-Aware-CF: 0.000e+00 (bitwise identical)
- gate cells (FA/PA/NA/CF x b,se,lcl,ucl,df): ALL PASS

## E4 (GDM history -> hypertension (hardened)) — 1307 s, n_domain = 10956, 184 PSUs / 90 strata
- (report-only) Fully-Aware-CV / b: package 0.003791 vs locked 0.0071 — expected, pre-fix legacy CV row
- (report-only) Fully-Aware-CV / se: package 0.022573 vs locked 0.0219 — expected, pre-fix legacy CV row
- (report-only) Fully-Aware-CV / lcl: package -0.041029 vs locked -0.0363 — expected, pre-fix legacy CV row
- (report-only) Fully-Aware-CV / ucl: package 0.048611 vs locked 0.0506 — expected, pre-fix legacy CV row
- full-precision max |delta| vs locked RDS, Fully-Aware: 0.000e+00 (bitwise identical)
- full-precision max |delta| vs locked RDS, Partially-Aware: 0.000e+00 (bitwise identical)
- full-precision max |delta| vs locked RDS, Non-Aware: 0.000e+00 (bitwise identical)
- full-precision max |delta| vs locked RDS, Fully-Aware-CV: 4.722e-03
- full-precision max |delta| vs locked RDS, Fully-Aware-CF: 0.000e+00 (bitwise identical)
- gate cells (FA/PA/NA/CF x b,se,lcl,ucl,df): ALL PASS

## E2 (Food insecurity -> depression) — 1420 s, n_domain = 29359, 184 PSUs / 90 strata
- (report-only) Fully-Aware-CV / b: package 0.088663 vs locked 0.0868 — expected, pre-fix legacy CV row
- (report-only) Fully-Aware-CV / se: package 0.007942 vs locked 0.0080 — expected, pre-fix legacy CV row
- (report-only) Fully-Aware-CV / lcl: package 0.072895 vs locked 0.0709 — expected, pre-fix legacy CV row
- (report-only) Fully-Aware-CV / ucl: package 0.104432 vs locked 0.1027 — expected, pre-fix legacy CV row
- full-precision max |delta| vs locked RDS, Fully-Aware: 0.000e+00 (bitwise identical)
- full-precision max |delta| vs locked RDS, Partially-Aware: 0.000e+00 (bitwise identical)
- full-precision max |delta| vs locked RDS, Non-Aware: 0.000e+00 (bitwise identical)
- full-precision max |delta| vs locked RDS, Fully-Aware-CV: 1.966e-03
- full-precision max |delta| vs locked RDS, Fully-Aware-CF: 0.000e+00 (bitwise identical)
- gate cells (FA/PA/NA/CF x b,se,lcl,ucl,df): ALL PASS

## E1 (Short sleep -> obesity) — 2308 s, n_domain = 30983, 184 PSUs / 90 strata
- (report-only) Fully-Aware-CV / b: package 0.035408 vs locked 0.0353 — expected, pre-fix legacy CV row
- (report-only) Fully-Aware-CV / se: package 0.007714 vs locked 0.0078 — expected, pre-fix legacy CV row
- (report-only) Fully-Aware-CV / lcl: package 0.020091 vs locked 0.0199 — expected, pre-fix legacy CV row
- (report-only) Fully-Aware-CV / ucl: package 0.050725 vs locked 0.0508 — expected, pre-fix legacy CV row
- full-precision max |delta| vs locked RDS, Fully-Aware: 0.000e+00 (bitwise identical)
- full-precision max |delta| vs locked RDS, Partially-Aware: 0.000e+00 (bitwise identical)
- full-precision max |delta| vs locked RDS, Non-Aware: 0.000e+00 (bitwise identical)
- full-precision max |delta| vs locked RDS, Fully-Aware-CV: 1.494e-04
- full-precision max |delta| vs locked RDS, Fully-Aware-CF: 0.000e+00 (bitwise identical)
- gate cells (FA/PA/NA/CF x b,se,lcl,ucl,df): ALL PASS

## GATE (a): PASS — the locked preview's certified-CF (and FA/PA/NA) rows reproduce at quoted precision for every example; CV deltas are the documented pre-fix legacy
