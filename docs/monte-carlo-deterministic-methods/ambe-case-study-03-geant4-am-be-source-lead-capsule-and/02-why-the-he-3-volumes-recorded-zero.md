# Why the He-3 volumes recorded zero energy

The 100 000-event run reported 306 neutron entries into the three He-3 volumes and exactly 0 MeV deposited in them, while the NaI volumes collected 6.28 MeV in 55 events. The review listed possible causes — wrong material, missing data, scoring error. The numbers say it is none of these: **the detectors are bare**.

The neutrons that reach the detectors are fast: the source emits above 0.125 MeV, and lead ($A = 207$) loses at most $4A/(A + 1)^{2} \approx 2\%$ of the energy per elastic collision. The probability that a neutron crossing a chord $\ell$ of gas interacts is
$$P = 1 - e^{- n\sigma\ell} \approx n\sigma\ell .$$
With $n = 1.0 \times 10^{20}$ cm⁻³, a mean chord $\ell \approx 1.07$ cm (from the ray tracing below) and a *generous* upper bound $\sigma \le 5$ b for the total He-3 cross section above 0.1 MeV, $P \le 5.4 \times 10^{- 4}$. The 306 entries therefore give at most 0.17 expected interactions, and the probability of seeing none is about 85 % or more. Zero is the expected answer.

For thermal neutrons the picture reverses: $\sigma_{n,p}(0.0253\ \text{eV}) = 5333$ b gives $\Sigma = 0.53$ cm⁻¹ and a mean free path of 1.9 cm, so a thermal neutron crossing the 1.4 cm diameter is captured with probability 0.53. That is the **controlled He-3 test** asked for by the review, now built in as `--mode he3test`: a 0.0253 eV pencil beam from the origin to the centre of N_D1 must give about 5 200–5 300 captures in 10 000 events (5 270 ± 50 in the gas; the 15 cm of air remove less than 1 % of the beam), each depositing at most $Q = 0.764$ MeV (proton 0.573 MeV + triton 0.191 MeV; less when one of them reaches the wall). If it does not, the He-3 material or the neutron data are wrong; if it does, the zero in the full run is physics.

The program below checks all of this without Geant4: the gas density, a straight-ray Monte Carlo of the detector entries (which reproduces the reported 95–114 entries per detector), the interaction bound, the thermal capture probability, the reaction kinematics and the mean of the placeholder spectrum. Press **▶ Run**; the arguments are the number of histories and the seed.

**Listing —** `ambe/ambe_he3_check.py`

```{runcode} python
:file: mc/code/ambe/ambe_he3_check.py
```

**Consequence for the model.** A He-3 *counter* for an Am–Be field is always used inside a moderator (typically 2–5 cm of polyethylene), which slows the neutrons to thermal energies where the 5333 b cross section acts. To model a neutron detector, add a polyethylene sleeve (with the `G4_POLYETHYLENE` material and the thermal-scattering physics `G4ThermalNeutrons` for `TS_H_of_Polyethylene`, as in the Chapter 7 Geant4 example) and move the NaI volumes so the sleeves do not overlap them.
