# Block by block

**CSAS6 (KENO-VI).** The composition block gives the four nuclides of the alloy and `dry-air` as mixture 5. `gen=1525 npg=80000 nsk=25` runs 1525 generations of 80,000 neutrons and throws away the first 25, which leaves $1.2 \times 10^{8}$ active histories. `nst=6` with `tfx=tfy=tfz=0` and `lnu=80000` starts every neutron of the first generation at the centre. `read grid 1` defines the mesh (12 cells over $-7 \le x,y,z \le 7$ cm, which covers the whole sphere) and `cds=yes` tells KENO to collect the fission source on it.

**MT2MSM.** This step reads `fissionSource.3dmap` and writes the mesh source `fissionSource.msm`. Its input is positional: the map file, three options, then the output file. Check the meaning of the options in the MT2MSM chapter of the manual for your SCALE version.

**MAVRIC.** The materials and geometry are the same. The source is the mesh source, sampled only inside mixture 1 (`mixture=1 allowResampling`). If a point falls in a mesh cell outside the sphere, it is drawn again. With `strength=1.0` every result is per fission-source neutron. `noFissions` treats fission as absorption, for the reason given above. `regionTally 1` with `unit=1 region=2` scores the flux in the second `media` entry, which is the air sphere. The run uses 10 batches of $10^{7}$ histories. A last `=shell` step copies the mesh source back to the working directory.
