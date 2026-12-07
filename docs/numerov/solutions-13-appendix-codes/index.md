# Appendix — Codes

All programs are in the accompanying zip archive. Run with

```bash
python3 ex01_05.py          # exercises 1-5   (needs numpy, matplotlib)
python3 ex06_09.py          # exercises 6-9   (needs scipy; imports ../python/p3_harmonic_oscillator.py)
python3 ex06_09.py 7 9      # only selected exercises
gfortran -O2 -cpp -DWP=4 -o ex10_sp ex10_precision.F90 && ./ex10_sp
gfortran -O2 -cpp -DWP=8 -o ex10_dp ex10_precision.F90 && ./ex10_dp
python3 ex10_plot.py        # plots the two .dat files
```

```{toctree}
:maxdepth: 1
:titlesonly:

01-exercises-1-5-python
02-exercises-6-9-python
03-exercise-10-fortran-90-single-and
04-exercise-10-plotting-script
```
