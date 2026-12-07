# 6.3 (c) Numerical schemes

-   **Stability study:** exit flux of a pure absorber, $T = 4$, $\mu = 0.5$ (exact $e^{- 8} = 3.354626 \times 10^{- 4}$), 1 to 256 cells, three schemes (6.2).
-   **Coverage study:** $R$ replicas of the beam-transmission problem, each with its own random-number stream obtained by skip-ahead ($10^{9}$ numbers per replica, Chapter 3); reference values exact ($e^{- T}$) or from $S_{256}$ with 4000–8000 cells (0.356501 for $T = 2$, $c = 0.9$; 0.076650 for $T = 5$, $c = 0.9$).
-   **GCI:** the three finest $S_{16}$ meshes of Chapter 2.

Codes: `conv_demo.py` / `conv_demo.f90` (Appendix C), modes `coverage` and `stability`; identical output in both languages.
