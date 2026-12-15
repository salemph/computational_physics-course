// PhaseSpacePrimaryGenerator.hh -- Stage B of the staged workflow (the "MAVRIC" step).
//
// Replays the Stage A phase-space file.  All records that share the same Stage A
// event_id are put in the SAME Geant4 event (one primary vertex per record), so
// particles that left the capsule together stay correlated.  Every record keeps
// its position, direction, time and statistical weight.
//
// Run Stage B with /run/beamOn equal to "events_with_records" of the side-car
// <file>.meta.json; normalise the tallies by "source_histories" (Stage A), not by
// the number of Stage B events.  Sequential run manager only.
#ifndef PHASE_SPACE_PRIMARY_GENERATOR_HH
#define PHASE_SPACE_PRIMARY_GENERATOR_HH

#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4String.hh"

#include <fstream>
#include <string>

class G4Event;

class PhaseSpacePrimaryGenerator : public G4VUserPrimaryGeneratorAction {
public:
    explicit PhaseSpacePrimaryGenerator(const G4String& phaseSpaceFile);
    ~PhaseSpacePrimaryGenerator() override = default;

    void GeneratePrimaries(G4Event* event) override;

private:
    bool NextLine(std::string& line);

    std::ifstream fInput;
    G4String fFileName;
    std::string fPending;      // first row of the next source event (look-ahead)
    bool fHasPending = false;
    long fLineNo = 1;
};

#endif
