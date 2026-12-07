# 7.8 Exercises (solutions in Appendix A)

Each exercise has its own self-contained program in `lecture_codes/code/exercises/` (`ex<chapter>_<number>.py`); the programs are listed, and can be run, next to the worked solutions in Appendix A.

**7.1** Fill the table $\{ R,\theta\} \times \{\text{MCNP F4, MCNP F25, OpenMC, Geant4, MAVRIC}\}$ for Problem A, with relative errors, and identify every pair of entries that disagrees by more than $3\sigma$. Propose a reason for each.

**7.2** Convert the per-source-neutron He-3 reaction rate to counts per second for a 10 µg Cf-252 source, and estimate the counting time for 1% statistics at $R = 100$ cm, $\theta = 0{^\circ}$.

**7.3** Explain why the five angular detectors at one radius must agree in Problem B but not in Problem A, and what result in Problem B would indicate a geometry error.

**7.4** Starting Geant4 Godiva with a uniform Watt source gives a first-generation multiplication $k_{1}$. Explain, using Eq. (1.5), why $k_{1} \neq k_{eff}$ and how one would iterate Geant4 generation by generation to obtain $k_{eff}$.

**7.5** Rewrite the OpenMC source for an AmBe $(\alpha,n)$ source using a tabulated spectrum (`openmc.stats.Tabular`) and identify every other change needed.
