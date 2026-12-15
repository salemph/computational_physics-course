# Working it out

When He-3 captures a neutron, ³He(n,p)³H, the proton and triton share 0.764 MeV and most of it stays in the gas. So the real question is whether any captures should have happened.

There were several possible explanations: a wrong He-3 material, missing neutron data, a misplaced volume, a scoring bug, or simply too few interactions. Reading the code rules out the first four. He-3 is defined as a pure ³He element (only its density was slightly off, see the next chapter), the tubes are where the report says, and the energy deposit is summed over every step inside them.

That leaves the physics. The neutrons that reach the tubes are fast. The source emits nothing below 0.125 MeV, a neutron loses at most $4A/(A + 1)^{2} \approx 2\%$ of its energy in an elastic collision with lead ($A = 207$), and there is no moderator anywhere in the model. For a neutron crossing a path $\ell$ through the gas, the chance of an interaction is

$$P = 1 - e^{- n\sigma\ell} \approx n\sigma\ell .$$

Take $n = 1.00 \times 10^{20}$ cm⁻³, an average path of 1.07 cm (from the ray tracing below) and a deliberately high cross section of 5 b. Then $P \le 5.4 \times 10^{- 4}$ per neutron. Over 306 entries that is at most 0.17 interactions, so zero is what you should see at least 85 % of the time.

Thermal neutrons behave very differently. At 0.0253 eV the capture cross section is 5333 b, which gives $\Sigma = 0.53$ cm⁻¹ and a mean free path of 1.9 cm. A thermal neutron crossing the 1.4 cm tube along a diameter is captured about half the time. This is the basis of the new capture test (`--mode he3test`). It sends 10,000 thermal neutrons from the centre at N_D1 and should give 5,200 to 5,300 captures; the 15 cm of air takes out less than 1 % of the beam. Each capture deposits up to 0.764 MeV: 0.573 MeV for the proton and 0.191 MeV for the triton, less when one of them reaches the wall. If the test fails, something is wrong with the He-3 material or the neutron data. If it passes, the zero in the full run is simply physics.

The program below does all of these checks without Geant4. It works out the gas density, traces straight lines from the source to count how many neutrons should enter each detector (about 99 per 100,000, against 95 to 114 in the run), and works out the interaction limit, the thermal capture probability, the reaction energies and the mean of the placeholder spectrum. Press **▶ Run**. The arguments are the number of histories and the random seed.

**Listing —** `ambe/ambe_he3_check.py`

```{runcode} python
:file: mc/code/ambe/ambe_he3_check.py
```
