// PhaseSpaceWriter.hh -- Stage A of the staged workflow (the "MT2MSM" step).
//
// Records every particle that leaves the lead capsule through its OUTER surface
// (lateral surface rho = R_out or end caps |z| = H_out) and, by default, kills
// it there, so that each outgoing particle is written exactly once and the file
// is a true outward surface source.  The cavity of the capsule is part of the
// mother (world) volume, so "leaving the capsule PV" alone is not enough: a
// particle can also leave the lead inwards into the cavity.  The writer
// therefore tests the crossing point against the outer surface.
//
// Columns: see data/phase_space_schema.csv.  A side-car file <name>.meta.json
// stores the number of Stage A source histories, needed to normalise every
// Stage B tally per source neutron.
//
// Sequential run manager only (one writer, one file).
#ifndef PHASE_SPACE_WRITER_HH
#define PHASE_SPACE_WRITER_HH

#include "G4String.hh"
#include "G4Types.hh"

#include <fstream>

class G4Step;

class PhaseSpaceWriter {
public:
    PhaseSpaceWriter(const G4String& fileName, const G4String& capsulePVName,
                     G4double outerRadius, G4double outerHalfZ,
                     G4bool killAtSurface = true);
    ~PhaseSpaceWriter();

    void Open();
    void Close(G4int sourceHistories);
    // Call once per step from the stepping action; returns true if a record was written.
    G4bool RecordBoundaryCrossing(const G4Step* step);

    G4long Records() const { return fRecords; }

private:
    G4String fFileName;
    G4String fCapsulePV;
    G4double fROut;
    G4double fHOut;
    G4bool fKill;
    std::ofstream fOut;
    G4bool fOpened = false;
    G4long fRecords = 0;
    G4long fEventsWithRecords = 0;
    G4int fLastEvent = -1;
};

#endif
