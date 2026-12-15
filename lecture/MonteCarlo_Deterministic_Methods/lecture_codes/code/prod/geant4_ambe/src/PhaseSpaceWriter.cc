// PhaseSpaceWriter.cc -- see include/PhaseSpaceWriter.hh.
//
// Corrections with respect to the first version of this class:
//  * event_id was always 0 (the expression "GetCurrentStepNumber()*0 + GetTrackID()*0");
//    it is now the ID of the current G4Event;
//  * the record was triggered on ENTRY into the named volume; it is now triggered
//    when a track leaves the capsule through its outer surface;
//  * missing #include "G4VProcess.hh" (GetCreatorProcess()->GetProcessName() did
//    not compile: incomplete type);
//  * the number of source histories is written to <file>.meta.json at Close().
#include "PhaseSpaceWriter.hh"

#include "G4Event.hh"
#include "G4EventManager.hh"
#include "G4Exception.hh"
#include "G4ParticleDefinition.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4VPhysicalVolume.hh"
#include "G4VProcess.hh"

#include <cmath>

PhaseSpaceWriter::PhaseSpaceWriter(const G4String& fileName, const G4String& capsulePVName,
                                   G4double outerRadius, G4double outerHalfZ,
                                   G4bool killAtSurface)
    : fFileName(fileName), fCapsulePV(capsulePVName),
      fROut(outerRadius), fHOut(outerHalfZ), fKill(killAtSurface) {}

PhaseSpaceWriter::~PhaseSpaceWriter() {
    if (fOut.is_open()) fOut.close();
}

void PhaseSpaceWriter::Open() {
    if (fOpened) return;
    fOut.open(fFileName, std::ios::out | std::ios::trunc);
    if (!fOut) {
        G4Exception("PhaseSpaceWriter::Open", "PSW001", FatalException,
                    ("Cannot open phase-space output file " + fFileName).c_str());
        return;
    }
    fOut << "event_id,track_id,parent_id,pdg,particle,kinetic_energy_MeV,"
            "x_mm,y_mm,z_mm,ux,uy,uz,time_ns,weight,exit_volume,creator_process\n";
    fOut.precision(10);
    fOpened = true;
    fRecords = 0;
    fEventsWithRecords = 0;
    fLastEvent = -1;
}

void PhaseSpaceWriter::Close(G4int sourceHistories) {
    if (!fOpened) return;
    fOut.close();
    fOpened = false;
    std::ofstream meta(fFileName + ".meta.json");
    meta << "{\n"
         << "  \"phase_space_file\": \"" << fFileName << "\",\n"
         << "  \"source_histories\": " << sourceHistories << ",\n"
         << "  \"records\": " << fRecords << ",\n"
         << "  \"events_with_records\": " << fEventsWithRecords << ",\n"
         << "  \"surface\": \"outer surface of " << fCapsulePV << " (R=" << fROut / mm
         << " mm, H/2=" << fHOut / mm << " mm)\",\n"
         << "  \"killed_at_surface\": " << (fKill ? "true" : "false") << ",\n"
         << "  \"normalisation\": \"Stage B tallies per source neutron = sum / source_histories\"\n"
         << "}\n";
}

G4bool PhaseSpaceWriter::RecordBoundaryCrossing(const G4Step* step) {
    if (!step) return false;
    const auto* pre = step->GetPreStepPoint();
    const auto* post = step->GetPostStepPoint();
    if (post->GetStepStatus() != fGeomBoundary) return false;

    const auto* prePV = pre->GetPhysicalVolume();
    if (!prePV || prePV->GetName() != fCapsulePV) return false;   // must leave the lead

    // Leaving the lead inwards (into the cavity) is not an exit: test the outer surface.
    const G4ThreeVector pos = post->GetPosition();
    const G4double tol = 1.0e-3 * mm;   // far above the navigator's surface tolerance
    const G4bool onSide = std::abs(pos.perp() - fROut) < tol;
    const G4bool onCap = std::abs(std::abs(pos.z()) - fHOut) < tol;
    if (!onSide && !onCap) return false;

    G4Track* track = step->GetTrack();
    const auto* def = track->GetParticleDefinition();
    const G4ThreeVector dir = post->GetMomentumDirection();

    G4String creator = "primary";
    if (const auto* proc = track->GetCreatorProcess()) creator = proc->GetProcessName();

    const G4Event* event = G4EventManager::GetEventManager()->GetConstCurrentEvent();
    const G4int eventID = event ? event->GetEventID() : -1;

    if (!fOpened) {
        G4Exception("PhaseSpaceWriter::RecordBoundaryCrossing", "PSW002", FatalException,
                    "Writer has not been opened at the start of the run.");
        return false;
    }
    if (eventID != fLastEvent) {
        ++fEventsWithRecords;
        fLastEvent = eventID;
    }

    fOut << eventID << ',' << track->GetTrackID() << ',' << track->GetParentID() << ','
         << def->GetPDGEncoding() << ',' << def->GetParticleName() << ','
         << post->GetKineticEnergy() / MeV << ','
         << pos.x() / mm << ',' << pos.y() / mm << ',' << pos.z() / mm << ','
         << dir.x() << ',' << dir.y() << ',' << dir.z() << ','
         << post->GetGlobalTime() / ns << ',' << track->GetWeight() << ','
         << fCapsulePV << "_outer," << creator << '\n';
    ++fRecords;

    if (fKill) track->SetTrackStatus(fStopAndKill);
    return true;
}
