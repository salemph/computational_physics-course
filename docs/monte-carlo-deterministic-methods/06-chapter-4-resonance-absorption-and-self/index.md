# Chapter 4 — Resonance Absorption and Self-Shielding by Both Methods

> **In simple words.** At certain energies U-238 swallows neutrons enormously strongly — these are *resonances*. A neutron slowing down in a reactor must pass these energies without being captured; the probability that it survives is the **resonance escape probability** $p$. Because the resonance absorbs so strongly, the neutron population is *depleted* exactly where the absorber would act: the absorber shields itself (**self-shielding**). Heating the fuel broadens the resonance (Doppler effect), reduces the self-shielding and lowers $p$ — a natural safety feature of reactors.

Between about 1 eV and 10 keV the capture cross section of U-238 consists of sharp resonances whose peaks exceed the potential-scattering cross section by three orders of magnitude. How many neutrons survive slowing down through them — the **resonance escape probability** $p$ of the four-factor formula — is one of the most important numbers in thermal-reactor physics, and a perfect problem for comparing the two families: Monte Carlo follows neutrons through the resonance with continuous energy, while deterministic methods either solve the slowing-down equation on a fine energy grid or use the classical narrow- and wide-resonance approximations that underlie multigroup cross sections \[3, Ch. 8\].

```{toctree}
:maxdepth: 1
:titlesonly:

01-theory-and-illustration
02-analytical-schemes
03-numerical-schemes
04-codes-python-3-and-fortran-90
05-verification
06-normalisation-eigen-structure-error-and
07-known-faults-and-pitfalls-with
08-exercises-solutions-in-appendix-a
```

## References for Chapter 4

\[3\] Duderstadt & Hamilton (1976), Ch. 8 §I (Eqs. 8-4 to 8-13, 8-32, 8-33, 8-44), §II (Eqs. 8-68, 8-70, 8-72, 8-99 to 8-115, Fig. 8-3), Ch. 10. \[9\] NIST DLMF §7.19 (Voigt functions). \[19\] SCALE manual (resonance self-shielding modules).
