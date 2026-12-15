# The Jezebel Problem

Jezebel is a bare sphere of plutonium, 6.385 cm in radius, and one of the best known fast critical benchmarks (PU-MET-FAST-001). In this study a small sphere of air of the same size is placed 100 cm away, and we want the neutron flux in it.

The SCALE input `detector.inp` solves this in three steps:

1.  **CSAS6 / KENO-VI** runs the criticality calculation. Besides $k_{eff}$ it records where the fission neutrons are born, on a 12 × 12 × 12 mesh.
2.  **MT2MSM** turns that mesh into a source file that MAVRIC can read.
3.  **MAVRIC** runs a fixed-source calculation from that source, with fission switched off, and scores the flux in the air sphere.

Splitting the work this way makes sense. The fission source is a property of the critical sphere and is found once by the eigenvalue calculation; the flux at the detector is then an ordinary fixed-source problem. Fission must be switched off in the second step because the KENO source already includes every generation of fission. Letting MAVRIC create fission neutrons again would count them twice.

The second chapter goes through the SCALE input and the two errors that were fixed in it. The third chapter is a Geant4 version of the same three steps. Geant4 has no criticality solver, so the KENO step is written out by hand as a loop over neutron generations.

```{admonition} Status of the code
:class: note
The SCALE input was checked card by card; SCALE results are not yet included. The Geant4 code compiles with no errors or warnings against the Geant4 11.3 headers and is ready to run with the G4NDL neutron data installed. The check program in the third chapter runs in your browser.
```

```{toctree}
:maxdepth: 1
:titlesonly:

01-the-geometry
```
