# What the model can and cannot tell you

-   An entry is not a count in a detector. The distinct-track tally removes re-entries, but it is still not a pulse.
-   Deposited energy is not dose. In the NaI crystals it is also not a pulse-height spectrum, because light production, light collection and electronics are not modelled.
-   The source is a placeholder. Use the ISO 8529-1 spectrum or, better, one measured or calculated for the actual source. The spectrum measured outside a capsule is not the spectrum at birth inside it.
-   There are no source gammas. The 4.44 MeV gamma and the 59.5 keV line need source-specific yields before the NaI results can be compared with a measurement.
-   There is no room. Walls, floor and supports send back slowed-down neutrons, and in a real laboratory these often dominate the count of a moderated He-3 counter.
