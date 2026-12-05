# Appendix C — Program Listings

All programs are distributed in the accompanying archive `lecture_codes.zip` with the same directory layout. Python 3 (NumPy, SciPy and Matplotlib for the study scripts only); Fortran 90 compiled with `gfortran -O2` (Monte Carlo codes additionally `-ffp-contract=off`).

## C.1 Monte Carlo (Chapter 1)

@@INCLUDE /home/claude/lec/code/mc/rng.py python@@

@@INCLUDE /home/claude/lec/code/mc/rng_mod.f90 fortran@@

@@INCLUDE /home/claude/lec/code/mc/mc_keff.py python@@

@@INCLUDE /home/claude/lec/code/mc/mc_keff.f90 fortran@@

@@INCLUDE /home/claude/lec/code/mc/mc_fixed.py python@@

@@INCLUDE /home/claude/lec/code/mc/mc_fixed.f90 fortran@@

@@INCLUDE /home/claude/lec/code/mc/vmc_h.py python@@

@@INCLUDE /home/claude/lec/code/mc/vmc_h.f90 fortran@@

## C.2 Deterministic (Chapter 2 and Appendix B)

@@INCLUDE /home/claude/lec/code/det/sn_slab.py python@@

@@INCLUDE /home/claude/lec/code/det/sn_slab.f90 fortran@@

@@INCLUDE /home/claude/lec/code/det/diff1d.py python@@

@@INCLUDE /home/claude/lec/code/det/diff1d.f90 fortran@@

@@INCLUDE /home/claude/lec/code/det/cp_slab.py python@@

@@INCLUDE /home/claude/lec/code/det/fd_hydrogen.py python@@

@@INCLUDE /home/claude/lec/code/det/fd_hydrogen.f90 fortran@@

@@INCLUDE /home/claude/lec/code/det/numerov_h.py python@@

@@INCLUDE /home/claude/lec/code/det/numerov_h.f90 fortran@@

## C.3 Production-code inputs (Chapter 3)

@@INCLUDE /home/claude/lec/code/prod/scale/godiva_csas1_xsdrn.inp text@@

@@INCLUDE /home/claude/lec/code/prod/scale/cf252_mavric.inp text@@

@@INCLUDE /home/claude/lec/code/prod/geant4/CMakeLists.txt text@@

@@INCLUDE /home/claude/lec/code/prod/geant4/nsrc.cc cpp@@

@@INCLUDE /home/claude/lec/code/prod/geant4/include/DetectorConstruction.hh cpp@@

@@INCLUDE /home/claude/lec/code/prod/geant4/src/DetectorConstruction.cc cpp@@

@@INCLUDE /home/claude/lec/code/prod/geant4/include/Actions.hh cpp@@

@@INCLUDE /home/claude/lec/code/prod/geant4/src/Actions.cc cpp@@

@@INCLUDE /home/claude/lec/code/prod/geant4/runA.mac text@@

\newpage
