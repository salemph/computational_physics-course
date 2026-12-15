# Checks, in order

1.  **Capture test.** About 52 % of the thermal neutrons should be captured in N_D1, each depositing up to 0.764 MeV, with steps in the spectrum near 0.191 and 0.573 MeV.
2.  **Geometry.** Every placement has the overlap check switched on. Read the warnings in the log and look at a picture of the geometry once.
3.  **Source.** The line "Loaded … mean … MeV" in the log must match the spectrum file (3.89 MeV for the placeholder). Replace the placeholder with a documented spectrum before using any number quantitatively.
4.  **Entries.** Expect 95 to 115 per detector for 100,000 neutrons, as the ray tracing predicts.
5.  **Statistics.** Repeat the run with two seeds and with four times the histories. The errors should fall as $1/\sqrt{N}$.
