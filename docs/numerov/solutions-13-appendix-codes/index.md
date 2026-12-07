# Appendix — Codes

Each exercise has its own self-contained program in `vol1_numerov/exercises/`; the listings are given (and can be run) at the end of each exercise.

| Exercise | Program | Run |
|---|---|---|
| 1 | `ex01.py` | `python3 ex01.py` |
| 2 | `ex02.py` | `python3 ex02.py` |
| 3 | `ex03.py` | `python3 ex03.py` |
| 4 | `ex04.py` | `python3 ex04.py` |
| 5 | `ex05.py` | `python3 ex05.py` |
| 6 | `ex06.py` | `python3 ex06.py` |
| 7 | `ex07.py` | `python3 ex07.py` |
| 8 | `ex08.py` | `python3 ex08.py` |
| 9 | `ex09.py` | `python3 ex09.py` |
| 10 | `ex10_precision.F90`, `ex10_plot.py` | `gfortran -O2 -cpp -DWP=4 -o ex10_sp ex10_precision.F90 && ./ex10_sp`; `-DWP=8` for double; then `python3 ex10_plot.py` |

Exercise 8 imports the unchanged course code of Problem 3 (`../python/p3_harmonic_oscillator.py`); all other programs need only NumPy, SciPy and Matplotlib.
