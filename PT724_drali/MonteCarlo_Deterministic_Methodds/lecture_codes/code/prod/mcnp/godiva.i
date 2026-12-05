Godiva: bare HEU metal sphere (ICSBEP HEU-MET-FAST-001); leakage detectors
c =====================================================================
c  Problem B of Chapter 3.  MCNP6.2 input.  UNTESTED here (licensed code).
c  Benchmark model: R = 8.7407 cm, atom densities from the ICSBEP evaluation
c  [VERIFY radius and densities against the current ICSBEP handbook;
c   IRDFF-II quotes R = 8.7404 cm].  Benchmark k_eff = 1.0000 +/- 0.0010.
c  Detectors as in Problem A, but in vacuum.  Spherical symmetry => all five
c  angles at one radius must agree within statistics (built-in verification).
c  KCODE tallies are normalised per fission-source neutron.
c =====================================================================
1     1   4.798424e-2  -1                          imp:n=1   $ HEU sphere
11    3   1.0014e-4   -11                          imp:n=1
12    3   1.0014e-4   -12                          imp:n=1
13    3   1.0014e-4   -13                          imp:n=1
14    3   1.0014e-4   -14                          imp:n=1
15    3   1.0014e-4   -15                          imp:n=1
16    3   1.0014e-4   -16                          imp:n=1
17    3   1.0014e-4   -17                          imp:n=1
18    3   1.0014e-4   -18                          imp:n=1
19    3   1.0014e-4   -19                          imp:n=1
20    3   1.0014e-4   -20                          imp:n=1
21    3   1.0014e-4   -21                          imp:n=1
22    3   1.0014e-4   -22                          imp:n=1
23    3   1.0014e-4   -23                          imp:n=1
24    3   1.0014e-4   -24                          imp:n=1
25    3   1.0014e-4   -25                          imp:n=1
30    0              -99 1 11 12 13 14 15 16 17 18 19 20 &
                      21 22 23 24 25                imp:n=1   $ vacuum
31    0               99                            imp:n=0

1   SO   8.7407
11  SPH   25.0      0.0     0  2.0
12  SPH   17.6777  17.6777  0  2.0
13  SPH    0.0     25.0     0  2.0
14  SPH  -17.6777  17.6777  0  2.0
15  SPH  -25.0      0.0     0  2.0
16  SPH   50.0      0.0     0  2.0
17  SPH   35.3553  35.3553  0  2.0
18  SPH    0.0     50.0     0  2.0
19  SPH  -35.3553  35.3553  0  2.0
20  SPH  -50.0      0.0     0  2.0
21  SPH  100.0      0.0     0  2.0
22  SPH   70.7107  70.7107  0  2.0
23  SPH    0.0    100.0     0  2.0
24  SPH  -70.7107  70.7107  0  2.0
25  SPH -100.0      0.0     0  2.0
99  SO  200

MODE N
KCODE 10000 1.0 50 300                 $ histories/cycle, k guess, inactive, total cycles
KSRC  0 0 0  3 0 0  -3 0 0  0 3 0  0 -3 0  0 0 3  0 0 -3
M1    92234.80c 4.9184e-4  92235.80c 4.4994e-2  92238.80c 2.4984e-3
M3    2003.80c  1
F1:N  1                                 $ leakage current through the sphere surface
E1    1e-3 0.01 0.1 0.5 1 2 3 5 10 20
F4:N  11 12 13 14 15 16 17 18 19 20 21 22 23 24 25
FM4   (-1 3 103)
F14:N 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25
F25:N  25 0 0 0   17.6777 17.6777 0 0   0 25 0 0   -17.6777 17.6777 0 0  &
       -25 0 0 0  50 0 0 0   35.3553 35.3553 0 0   0 50 0 0              &
       -35.3553 35.3553 0 0   -50 0 0 0   100 0 0 0  70.7107 70.7107 0 0 &
       0 100 0 0  -70.7107 70.7107 0 0  -100 0 0 0
PRINT
