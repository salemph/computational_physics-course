# 7.1 The two problems

Both problems use the same fifteen detectors: He-3 spheres of radius 2 cm filled to 4 atm at 293 K (atom density $1.0014 \times 10^{- 4}$ b$^{- 1}$cm$^{- 1}$), centred in the $z = 0$ plane at distances $R = 25$, 50, 100 cm from the origin and at angles $\theta = 0{^\circ},45{^\circ},90{^\circ},135{^\circ},180{^\circ}$ measured from the $+ x$ axis. The detector response is the He-3(n,p) reaction rate (MT 103), $\int\Sigma_{n,p}(E)\phi(E)\, dV$, per source neutron.

**Problem A — Cf-252 in a lead-shielded polyethylene block.** A point Cf-252 spontaneous-fission source at the origin, with the Watt spectrum $f(E) \propto e^{- E/a}\sinh\sqrt{bE}$, $a = 1.025$ MeV, $b = 2.926$ MeV$^{- 1}$ \[VERIFY: MCNP default Watt parameters for Cf-252 spontaneous fission; the Watt-fit evaluation of Cf-252 is Fröhner \[16\]\], sits inside a polyethylene cube (CH$_{2}$, 0.95 g cm$^{- 3}$, H bound in polyethylene: thermal scattering law $S(\alpha,\beta)$) of side 30 cm; a 5 cm lead slab (11.35 g cm$^{- 3}$) covers the $+ x$ face. The room is dry air out to 200 cm. Physics content: moderation in hydrogen, thermalisation, fast-neutron attenuation and scattering in lead, angular anisotropy of the leakage, $1/R^{2}$ geometric fall-off modified by air scattering.

**Problem B — Godiva.** A bare sphere of highly enriched uranium metal (ICSBEP HEU-MET-FAST-001 \[17\]): radius 8.7407 cm, atom densities U-234 $4.9184 \times 10^{- 4}$, U-235 $4.4994 \times 10^{- 2}$, U-238 $2.4984 \times 10^{- 3}$ b$^{- 1}$cm$^{- 1}$ \[VERIFY radius and densities against the current ICSBEP handbook; another evaluation quotes 8.7404 cm\], benchmark $k_{eff} = 1.0000 \pm 0.0010$ \[VERIFY\]. The detectors are in vacuum. Physics content: fast fission chain, $k$-eigenvalue, fission spectrum leakage. The one-group sphere Ua-1-0-SP of Chapters 1–2 is a “one-group Godiva”.

```{figure} /monte-carlo-deterministic-methods/_img/media-rId213.png
:alt: Geometry of the two problems in the z=0 plane (detectors drawn enlarged).
:width: 80%
:align: center

Geometry of the two problems in the z=0 plane (detectors drawn enlarged).
```

**Status of the inputs.** None of the four production codes could be run in the authoring environment (MCNP and SCALE are licence-controlled; Geant4 and OpenMC, with their nuclear data, were not installed). The inputs below are complete and annotated but **untested**; they are to be run by a licensed user, and Section 7.6 lists the results they must reproduce. Lines whose keyword syntax could not be checked against the current manual are marked \[VERIFY\].
