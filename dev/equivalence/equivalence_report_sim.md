# svytmle equivalence report — gate (b): simulated draw

Historical June 2026 comparison. The July single-imputation table uses a different fit seed. The current checks are described in [the equivalence notes](../../inst/equivalence/README.md).

date: 2026-06-10 22:25:12 | R 4.5.1
library: SL.glm+SL.earth+SL.glmnet | seed: 20260607 | scenario: standard/simple, sample_seed 42

- DGP port: draw_sample identical (data + attributes): PASS
- DGP port: population truth identical: PASS
- arm order identical: PASS
- column 'b' bitwise identical: PASS
- column 'se' bitwise identical: PASS
- column 'df' bitwise identical: PASS
- lcl bitwise identical: PASS
- ucl bitwise identical: PASS
- diagnostics drow identical: PASS

reference results:

```
           method            b            se   df          lcl          ucl
1     Fully-Aware 0.1867390651 0.04204240376   50 0.1022944120 0.2711837183
2 Partially-Aware 0.1867390651 0.04072670844 1517 0.1068524453 0.2666256849
3       Non-Aware 0.1996039597 0.02457483917 1517 0.1513996999 0.2478082194
4  Fully-Aware-CV 0.1870387439 0.04120975520   50 0.1042665146 0.2698109732
5  Fully-Aware-CF 0.1937511224 0.04446090965   50 0.1044487572 0.2830534876
```

package results:
```
           method            b            se   df          lcl          ucl
1     Fully-Aware 0.1867390651 0.04204240376   50 0.1022944120 0.2711837183
2 Partially-Aware 0.1867390651 0.04072670844 1517 0.1068524453 0.2666256849
3       Non-Aware 0.1996039597 0.02457483917 1517 0.1513996999 0.2478082194
4  Fully-Aware-CV 0.1870387439 0.04120975520   50 0.1042665146 0.2698109732
5  Fully-Aware-CF 0.1937511224 0.04446090965   50 0.1044487572 0.2830534876
```

## GATE (b): PASS — package is numerically identical to the reference
