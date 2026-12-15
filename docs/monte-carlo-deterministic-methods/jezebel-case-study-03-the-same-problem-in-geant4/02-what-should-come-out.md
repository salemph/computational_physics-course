# What should come out

-   **$k_{eff}$.** The benchmark value is $1.0000 \pm 0.0020$. Geant4 uses the continuous-energy G4NDL data and SCALE here uses 200 energy groups, so a difference of a few tenths of a per cent between the two is normal. The error printed by the program ignores the correlation between generations. `analyze_jezebel.py` also works it out from blocks of ten generations, which is more honest.
-   **Fission source.** Its centre should be at the origin, and the mean energy of the fission neutrons should be about 2.1 MeV.
-   **Flux.** Because the air sphere is small and far away, the flux in it is very close to (neutrons leaking from Jezebel per source neutron) × $1/(4\pi d^{2})$, with $1/(4\pi d^{2}) = 7.96 \times 10^{- 6}$ cm⁻². Dividing the Geant4 or MAVRIC flux by this number gives the leakage, which is a good physical check.

The program below checks these numbers by hand: the density with gallium and with copper, the Watt sampler used in the Geant4 code (sample mean against the exact mean), and the flux per leaking neutron in the air sphere from a straight-line Monte Carlo.

**Listing —** `jezebel/jezebel_check.py`

```{runcode} python
:file: mc/code/jezebel/jezebel_check.py
```
