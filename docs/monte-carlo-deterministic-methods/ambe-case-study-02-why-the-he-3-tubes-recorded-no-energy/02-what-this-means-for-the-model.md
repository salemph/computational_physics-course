# What this means for the model

A He-3 counter used with an Am–Be source always sits inside a moderator, usually 2 to 5 cm of polyethylene, which slows the neutrons down to the energies where the 5333 b cross section works. To model a real counter, put a polyethylene sleeve around each tube (`G4_POLYETHYLENE`, with the `G4ThermalNeutrons` thermal-scattering physics for `TS_H_of_Polyethylene`, as in the Geant4 example of Chapter 7), and move the NaI crystals so the sleeves do not overlap them.
