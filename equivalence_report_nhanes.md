# svytmle equivalence report — gate (a): NHANES E1-E4 vs the locked preview
date: 2026-06-14 02:07:48 | R 4.5.1 | library SL.glm+SL.earth+SL.glmnet | seed 20260607

Gate criterion: the certified Fully-Aware-CF row (plus the FA/PA/NA single-fit rows) at the CSV's quoted 4-dp precision. The CV row is REPORT-ONLY: the locked CSV predates the certified engine's CV-arm fix (unweighted domain nuisances, survey-tmle2 commit 86c9f81, 2026-06-08), so the current engine — which this package matches bitwise — intentionally gives slightly different CV values. See the script header and equiv_nhanes_oldcv.R.

## E4 (GDM history -> hypertension (hardened)) — 696 s, n_domain = 10956, 184 PSUs / 90 strata
- full-precision max |delta| vs locked RDS, Fully-Aware: 0.000e+00 (bitwise identical)
- full-precision max |delta| vs locked RDS, Partially-Aware: 0.000e+00 (bitwise identical)
- full-precision max |delta| vs locked RDS, Non-Aware: 0.000e+00 (bitwise identical)
- full-precision max |delta| vs locked RDS, Fully-Aware-CV: 0.000e+00 (bitwise identical)
- full-precision max |delta| vs locked RDS, Fully-Aware-CF: 0.000e+00 (bitwise identical)
- gate cells (FA/PA/NA/CF x b,se,lcl,ucl,df): ALL PASS

## GATE (a): PASS — the locked preview's certified-CF (and FA/PA/NA) rows reproduce at quoted precision for every example; CV deltas are the documented pre-fix legacy
