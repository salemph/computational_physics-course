// PhaseSpacePrimaryGenerator.cc -- see include/PhaseSpacePrimaryGenerator.hh.
//
// Corrections with respect to the first version of this class:
//  * one row per Geant4 event broke the correlation between particles of the same
//    source event; rows are now grouped by event_id;
//  * malformed rows and unknown PDG codes stop the run with a line number instead
//    of silently producing an empty event;
//  * the record weight is carried by G4PrimaryParticle::SetWeight (the vertex
//    weight is 1), so the transported track weight equals the recorded weight.
#include "PhaseSpacePrimaryGenerator.hh"

#include "G4Event.hh"
#include "G4Exception.hh"
#include "G4ParticleDefinition.hh"
#include "G4ParticleTable.hh"
#include "G4PrimaryParticle.hh"
#include "G4PrimaryVertex.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"

#include <sstream>
#include <stdexcept>
#include <vector>

namespace {
std::vector<std::string> SplitCSV(const std::string& line) {
    std::vector<std::string> out;
    std::stringstream ss(line);
    std::string item;
    while (std::getline(ss, item, ',')) out.push_back(item);
    return out;
}
}  // namespace

PhaseSpacePrimaryGenerator::PhaseSpacePrimaryGenerator(const G4String& fileName)
    : fFileName(fileName) {
    fInput.open(fFileName);
    if (!fInput) {
        G4Exception("PhaseSpacePrimaryGenerator", "PSG001", FatalException,
                    ("Cannot open phase-space input file " + fFileName).c_str());
        return;
    }
    std::string header;
    std::getline(fInput, header);
    if (header.rfind("event_id,", 0) != 0) {
        G4Exception("PhaseSpacePrimaryGenerator", "PSG006", FatalException,
                    "Phase-space file does not start with the expected header (event_id,...).");
    }
}

bool PhaseSpacePrimaryGenerator::NextLine(std::string& line) {
    if (fHasPending) {
        line = fPending;
        fHasPending = false;
        return true;
    }
    while (std::getline(fInput, line)) {
        ++fLineNo;
        if (!line.empty() && line[0] != '#') return true;
    }
    return false;
}

void PhaseSpacePrimaryGenerator::GeneratePrimaries(G4Event* event) {
    std::string line;
    if (!NextLine(line)) {
        G4Exception("PhaseSpacePrimaryGenerator::GeneratePrimaries", "PSG002", RunMustBeAborted,
                    "Phase-space file exhausted: use /run/beamOn <events_with_records>.");
        return;
    }

    long sourceEvent = -1;
    int nPrimaries = 0;
    do {
        const auto c = SplitCSV(line);
        if (c.size() < 16) {
            G4Exception("PhaseSpacePrimaryGenerator::GeneratePrimaries", "PSG003", FatalException,
                        ("Malformed phase-space row at line " + std::to_string(fLineNo)).c_str());
            return;
        }
        const long evId = std::stol(c[0]);
        if (sourceEvent < 0) sourceEvent = evId;
        if (evId != sourceEvent) {          // first row of the next source event: keep it
            fPending = line;
            fHasPending = true;
            break;
        }

        const int pdg = std::stoi(c[3]);
        G4ParticleDefinition* particle = G4ParticleTable::GetParticleTable()->FindParticle(pdg);
        if (!particle) particle = G4ParticleTable::GetParticleTable()->FindParticle(c[4]);
        if (!particle) {
            G4Exception("PhaseSpacePrimaryGenerator::GeneratePrimaries", "PSG004", FatalException,
                        ("Unknown particle (PDG " + c[3] + ", " + c[4] + ") at line "
                         + std::to_string(fLineNo)).c_str());
            return;
        }

        G4ThreeVector dir(std::stod(c[9]), std::stod(c[10]), std::stod(c[11]));
        if (dir.mag2() == 0.) {
            G4Exception("PhaseSpacePrimaryGenerator::GeneratePrimaries", "PSG005", FatalException,
                        ("Zero direction vector at line " + std::to_string(fLineNo)).c_str());
            return;
        }
        const G4ThreeVector pos(std::stod(c[6]) * mm, std::stod(c[7]) * mm, std::stod(c[8]) * mm);

        auto* vertex = new G4PrimaryVertex(pos, std::stod(c[12]) * ns);
        auto* primary = new G4PrimaryParticle(particle);
        primary->SetKineticEnergy(std::stod(c[5]) * MeV);
        primary->SetMomentumDirection(dir.unit());
        primary->SetWeight(std::stod(c[13]));
        vertex->SetPrimary(primary);
        event->AddPrimaryVertex(vertex);
        ++nPrimaries;
    } while (NextLine(line));

    if (nPrimaries == 0) {
        G4Exception("PhaseSpacePrimaryGenerator::GeneratePrimaries", "PSG007", RunMustBeAborted,
                    "No primaries generated.");
    }
}
