Cf-252 point source in a polyethylene block with a Pb shield; He-3 detectors
c =====================================================================
c  Problem A of Chapter 3 (lecture notes).  MCNP6.2 input.  UNTESTED here:
c  to be run by a licensed user.  All tallies are per source neutron.
c  Geometry: PE cube 30x30x30 cm centred at origin; Pb slab 5 cm on +x face
c  15 He-3 detector spheres (r = 2 cm, 4 atm) at theta = 0,45,90,135,180 deg
c  (theta measured from +x in the x-y plane) and R = 25, 50, 100 cm.
c =====================================================================
c ---------------- CELL CARDS -----------------------------------------
c  cell mat  density      geometry                       importance
1     1   -0.95        -1                         imp:n=1   $ polyethylene
2     2   -11.35       -2                         imp:n=1   $ lead shield
11    3    1.0014e-4  -11                         imp:n=1   $ det R=25  th=0
12    3    1.0014e-4  -12                         imp:n=1   $ det R=25  th=45
13    3    1.0014e-4  -13                         imp:n=1   $ det R=25  th=90
14    3    1.0014e-4  -14                         imp:n=1   $ det R=25  th=135
15    3    1.0014e-4  -15                         imp:n=1   $ det R=25  th=180
16    3    1.0014e-4  -16                         imp:n=1   $ det R=50  th=0
17    3    1.0014e-4  -17                         imp:n=1   $ det R=50  th=45
18    3    1.0014e-4  -18                         imp:n=1   $ det R=50  th=90
19    3    1.0014e-4  -19                         imp:n=1   $ det R=50  th=135
20    3    1.0014e-4  -20                         imp:n=1   $ det R=50  th=180
21    3    1.0014e-4  -21                         imp:n=1   $ det R=100 th=0
22    3    1.0014e-4  -22                         imp:n=1   $ det R=100 th=45
23    3    1.0014e-4  -23                         imp:n=1   $ det R=100 th=90
24    3    1.0014e-4  -24                         imp:n=1   $ det R=100 th=135
25    3    1.0014e-4  -25                         imp:n=1   $ det R=100 th=180
30    4   -1.205e-3   -99 1 2 11 12 13 14 15 16 17 18 19 20 &
                       21 22 23 24 25              imp:n=1   $ room air
31    0                99                          imp:n=0   $ graveyard

c ---------------- SURFACE CARDS --------------------------------------
1   RPP -15 15  -15 15  -15 15                    $ PE block
2   RPP  15 20  -15 15  -15 15                    $ Pb slab on +x face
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
99  SO  200                                        $ outer boundary

c ---------------- DATA CARDS -----------------------------------------
MODE N
c --- source: Cf-252 spontaneous-fission Watt spectrum, a = 1.025 MeV, b = 2.926 /MeV
SDEF  POS=0 0 0  ERG=D1  PAR=1
SP1   -3  1.025  2.926
c --- materials (ENDF/B-VII.1, 293.6 K libraries '.80c')
M1    1001.80c  2   6000.80c  1                  $ polyethylene (CH2)n
MT1   poly.20t                                   $ S(alpha,beta) H in CH2
M2    82204.80c 0.014  82206.80c 0.241  82207.80c 0.221  82208.80c 0.524
M3    2003.80c  1                                $ He-3 fill gas
M4    7014.80c -0.7553  8016.80c -0.2318  18040.80c -0.0129   $ dry air
c --- tallies
F4:N  11 12 13 14 15 16 17 18 19 20 21 22 23 24 25   $ cell flux in detectors
FM4   (-1 3 103)                                  $ x atom density x sigma(n,p): reactions/cm3
F14:N 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25   $ plain cell flux
E14   1e-9 1e-8 1e-7 1e-6 1e-5 1e-4 1e-3 1e-2 0.1 0.5 1 2 5 10 20
F25:N  25 0 0 0   17.6777 17.6777 0 0   0 25 0 0   -17.6777 17.6777 0 0  &
       -25 0 0 0  50 0 0 0   35.3553 35.3553 0 0   0 50 0 0              &
       -35.3553 35.3553 0 0   -50 0 0 0   100 0 0 0  70.7107 70.7107 0 0 &
       0 100 0 0  -70.7107 70.7107 0 0  -100 0 0 0                       $ point detectors
FC25  next-event point-detector flux at the 15 detector centres (no detector material)
c --- run control
NPS   1e8
PRDMP 2j 1
PRINT
