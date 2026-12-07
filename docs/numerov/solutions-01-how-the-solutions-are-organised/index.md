# How the solutions are organised

Each solution follows the same pattern: **(1) the question**, **(2) a prediction** made from the theory of Part I of the course *before* computing, **(3) the method** (what was changed in the course codes), **(4) the results**, and **(5) the answer and its explanation**. Each exercise ends with its own reference list; the complete bibliography is at the end. All numbers were produced by one self-contained program per exercise (`ex01.py` … `ex09.py`, `ex10_precision.F90` + `ex10_plot.py`), listed — and runnable — at the end of each exercise. Units $\hbar = m = 1$ throughout.

| Ex. | Topic | Short answer |
|--|----------|----------------------------------|
| 1 | Order from two grids | $p \approx 4.00$; the 17.6 (p = 4.14) is a round-off artefact |
| 2 | Third-order Taylor start | Start error $O(h^5)$ ⇒ global order 4 restored (measured 4.00) |
| 3 | Points per wavelength | $N_{\min}=254$ ⇒ 51 points per wavelength for $10^{-6}$; error $=(kh)^4/240$ |
| 4 | Discrete plane waves $e^{ik_hx}$ | Error falls by only 0–8 %: the dominant error is in the barrier, and $T$ ignores phases |
| 5 | Thick barrier | $T = 4.6537\times10^{-15}$, WKB too small by the prefactor 2.56; $R+T$ cannot resolve $T$ |
| 6 | Smooth barrier | No correction needed: order 3.99–4.02, accuracy $10^{-12}$ |
| 7 | One-sided shooting | $E_0$ still converges for $5\lesssim L\lesssim 20$, but the tail of $\psi$ is destroyed and $L\gtrsim 27$ overflows |
| 8 | Anharmonic oscillator | $\Delta E_n/\lambda \to \tfrac34(2n^2+2n+1)$ as $\lambda\to0$; at $\lambda=0.1$, $E_0=0.5591463271$ |
| 9 | Finite square well | 3 bound states, exact conditions satisfied; corrected scheme order 3.90, naive order 2 |
| 10 | Single precision | Optimum $h\approx 0.125$, best error $7.6\times10^{-6}$ (double: $h\approx0.008$, $1.1\times10^{-11}$) |
