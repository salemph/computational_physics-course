# 4.4 (d) Codes — Python 3 and Fortran 90

`resonance.py` / `resonance.f90` (Appendix C), arguments $\sigma_{d}$ \[b\], $T$ \[K\], number of histories. Both build the same table, run the three methods and print $p$; e.g. for $\sigma_{d} = 100$ b, $T = 300$ K, $10^{5}$ histories both print $p_{MC} = 0.91467 \pm 0.00088$, $p_{det} = 0.91537$, $p_{NR} = 0.91373$, $p_{WR} = 0.91540$.

## Run the complete programs

The complete programs of this chapter, as listed in Appendix C. Press **Run** to execute them in your browser (Python) or on Compiler Explorer (Fortran); press **Edit** to change parameters first.

```{runcode} python
:file: mc/code/res/resonance.py
```

```{runcode} fortran
:file: mc/code/res/resonance.f90
```
