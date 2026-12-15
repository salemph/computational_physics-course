// main.cc -- Am-Be neutron source in a lead capsule, three He-3 and three
// NaI(Tl)-equivalent detectors (Geant4 11.x, QGSP_BIC_HP, sequential run manager).
//
// One executable, four modes (command-line option --mode):
//   full     source + capsule + detectors in one run (the original application);
//   stageA   source + capsule only; particles leaving the OUTER capsule surface are
//            written to a phase-space file and killed       (KENO-VI/MT2MSM analogue);
//   stageB   detectors only; the phase-space file is replayed as primaries
//            (MAVRIC analogue);
//   he3test  detectors only; a 0.0253 eV neutron pencil beam aimed at the centre of
//            N_D1: the controlled He-3 capture test asked for by the review.
//
// Usage:  neutron_capsule [macro] [--mode full|stageA|stageB|he3test]
//                         [--phase-space FILE] [--spectrum FILE] [--output DIR]
//
// Corrections with respect to the supplied main.cc (see the course page for details):
//  1. Spectrum reader: the file starts with four '#' comment lines and then a header;
//     the old reader discarded only the first line and called std::stod("energy_MeV")
//     on the header -> std::invalid_argument, the program stopped before the first
//     event.  Comment, blank and non-numeric lines are now skipped.
//  2. Spectrum sampling: each tabulated energy was emitted as a delta (only 43 distinct
//     energies).  The table is now treated as a histogram of bin centres and the energy
//     is sampled uniformly inside the bin (edges half-way between centres).
//  3. He-3 density: 0.000537 g/cm3 is 4 atm at 273.15 K, not at the 293.15 K given to
//     G4Material.  The density is now computed from the ideal-gas law at 293.15 K
//     (0.000502 g/cm3); pressure, temperature and density are consistent.
//  4. Scoring separated as required by the review: boundary entries, UNIQUE tracks,
//     He-3(n,p)T captures (with incident energy and position, written to
//     he3_captures.csv), and energy deposition split into heavy charged particles
//     (p, t, ions), e-/e+ and other.  Crossing energy is now the post-step (entry)
//     energy and the crossing record carries the track ID.
//  5. Stage A/B phase-space workflow and the He-3 test are built into the same
//     geometry, so volume names and dimensions cannot drift apart.
//  6. run_metadata.json records mode, events, Geant4 version, physics list and inputs.
//
// Physics note (why the He-3 volumes of the 100 000-event run showed 0 MeV):
// the He-3 cylinders are bare -- no moderator -- and the neutrons that reach them are
// fast (MeV).  At 4 atm, n(He-3) = 1.0e20 cm^-3; even with a generous 5 b total
// cross section and a 1.4 cm chord, an entering fast neutron interacts with
// probability < 1e-3.  306 entries then give fewer than 0.3 expected interactions:
// zero deposited energy is the expected result, not a scoring failure.  The he3test
// mode shows that thermal neutrons ARE captured (about 50 % per pass along a diameter).
#include "G4Box.hh"
#include "G4Element.hh"
#include "G4Event.hh"
#include "G4Isotope.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4Neutron.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleDefinition.hh"
#include "G4ParticleGun.hh"
#include "G4PhysListFactory.hh"
#include "G4PhysicalConstants.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4SubtractionSolid.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4Tubs.hh"
#include "G4UImanager.hh"
#include "G4UserEventAction.hh"
#include "G4UserRunAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4VPhysicalVolume.hh"
#include "G4VProcess.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4Version.hh"
#include "G4ios.hh"
#include "Randomize.hh"

#include "PhaseSpacePrimaryGenerator.hh"
#include "PhaseSpaceWriter.hh"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <memory>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;

// ------------------------------------------------------------------ configuration
struct Config {
    std::string mode = "full";
    std::string macro = "macros/run.mac";
    std::string spectrum = "data/ambe_spectrum.csv";
    std::string phaseSpace = "results/stageA/phase_space.csv";
    std::string output;            // default: results/<mode>
};
static Config gCfg;

static bool HasCapsule() { return gCfg.mode == "full" || gCfg.mode == "stageA"; }
static bool HasDetectors() { return gCfg.mode != "stageA"; }

// Capsule dimensions (lead shell with closed end caps).
static const G4double kCavityR = 2.5 * cm, kCavityH = 5.0 * cm;
static const G4double kOuterR = 3.0 * cm, kOuterH = 5.5 * cm;
static const char* kCapsulePV = "LeadCapsulePV";

// Detector stations: radius 15 cm at 0/120/240 deg; He-3 and NaI centres displaced
// tangentially by -1 cm and +1 cm (surface gap 0.6 cm).
static const G4double kStationR = 15.0 * cm, kTangOffset = 1.0 * cm;
static const G4double kDetR = 0.7 * cm, kDetHalfZ = 1.0 * cm;

struct DetectorInfo {
    std::string name;
    double angleDeg;
    std::string channel;
};

static const std::array<DetectorInfo, 6> kDetectors{{
    {"N_D1", 0.0, "neutron"}, {"G_D1", 0.0, "gamma"},
    {"N_D2", 120.0, "neutron"}, {"G_D2", 120.0, "gamma"},
    {"N_D3", 240.0, "neutron"}, {"G_D3", 240.0, "gamma"}}};

static int DetectorIndex(const G4String& name) {
    for (std::size_t i = 0; i < kDetectors.size(); ++i)
        if (kDetectors[i].name == name) return static_cast<int>(i);
    return -1;
}

static G4ThreeVector StationCentre(int station, bool he3) {
    const double phi = (120.0 * station) * deg;
    const G4ThreeVector radial(std::cos(phi), std::sin(phi), 0.0);
    const G4ThreeVector tangent(-std::sin(phi), std::cos(phi), 0.0);
    return kStationR * radial + (he3 ? -kTangOffset : kTangOffset) * tangent;
}

// ------------------------------------------------------------------ output files
class OutputManager {
public:
    static std::ofstream events, crossings, captures;

    static void Open() {
        fs::create_directories(gCfg.output);
        if (!HasDetectors()) return;
        events.open(gCfg.output + "/detector_events.csv");
        crossings.open(gCfg.output + "/detector_crossings.csv");
        captures.open(gCfg.output + "/he3_captures.csv");
        if (!events || !crossings || !captures)
            throw std::runtime_error("Cannot open CSV output files in " + gCfg.output);
        events << "event_id,detector,angle_deg,channel,neutron_entries,gamma_entries,"
                  "other_entries,unique_tracks,he3_captures,energy_deposited_MeV,"
                  "edep_heavy_charged_MeV,edep_electron_MeV,edep_other_MeV\n";
        crossings << "event_id,detector,angle_deg,channel,track_id,particle,"
                     "kinetic_energy_MeV,weight\n";
        captures << "event_id,detector,incident_energy_MeV,x_mm,y_mm,z_mm,process,secondaries\n";
    }

    static void Close() {
        for (auto* f : {&events, &crossings, &captures})
            if (f->is_open()) f->close();
    }
};
std::ofstream OutputManager::events;
std::ofstream OutputManager::crossings;
std::ofstream OutputManager::captures;

// ------------------------------------------------------------------ geometry
class DetectorConstruction final : public G4VUserDetectorConstruction {
public:
    G4VPhysicalVolume* Construct() override {
        auto* nist = G4NistManager::Instance();
        auto* air = nist->FindOrBuildMaterial("G4_AIR");
        auto* lead = nist->FindOrBuildMaterial("G4_Pb");

        // He-3 gas, 4 atm, 293.15 K; density from the ideal-gas law rho = P M / (R T).
        const G4double pressure = 4.0 * atmosphere, temperature = 293.15 * kelvin;
        const G4double molarMass = 3.0160293 * g / mole;
        const G4double rhoHe3 = pressure * molarMass / (k_Boltzmann * Avogadro * temperature);
        auto* he3Iso = new G4Isotope("He3_iso", 2, 3, molarMass);
        auto* he3Element = new G4Element("Helium3_element", "He3", 1);
        he3Element->AddIsotope(he3Iso, 100.0 * perCent);
        auto* he3Gas = new G4Material("He3Gas_4atm", rhoHe3, 1, kStateGas, temperature, pressure);
        he3Gas->AddElement(he3Element, 1.0);
        G4cout << "He-3 gas: density " << rhoHe3 / (g / cm3) << " g/cm3, "
               << he3Gas->GetTotNbOfAtomsPerVolume() * cm3 << " atoms/cm3" << G4endl;

        // NaI(Tl)-equivalent bulk material (0.1 % Tl by mass); no optical physics.
        auto* naiTl = new G4Material("NaI_Tl", 3.67 * g / cm3, 3);
        naiTl->AddElement(nist->FindOrBuildElement("Na"), 0.1534 * 0.999);
        naiTl->AddElement(nist->FindOrBuildElement("I"), 0.8466 * 0.999);
        naiTl->AddElement(nist->FindOrBuildElement("Tl"), 0.001);

        auto* worldLV = new G4LogicalVolume(new G4Box("WorldSolid", 50 * cm, 50 * cm, 50 * cm),
                                            air, "WorldLV");
        auto* worldPV = new G4PVPlacement(nullptr, G4ThreeVector(), worldLV, "WorldPV",
                                          nullptr, false, 0, true);

        if (HasCapsule()) {
            auto* outer = new G4Tubs("LeadOuter", 0.0, kOuterR, kOuterH, 0.0, twopi);
            auto* cavity = new G4Tubs("CapsuleCavity", 0.0, kCavityR, kCavityH, 0.0, twopi);
            auto* shell = new G4SubtractionSolid("LeadCapsuleSolid", outer, cavity);
            new G4PVPlacement(nullptr, G4ThreeVector(),
                              new G4LogicalVolume(shell, lead, "LeadCapsuleLV"),
                              kCapsulePV, worldLV, false, 0, true);
        }

        if (HasDetectors()) {
            auto* nLV = new G4LogicalVolume(new G4Tubs("He3DetectorSolid", 0.0, kDetR, kDetHalfZ,
                                                       0.0, twopi), he3Gas, "He3DetectorLV");
            auto* gLV = new G4LogicalVolume(new G4Tubs("NaIDetectorSolid", 0.0, kDetR, kDetHalfZ,
                                                       0.0, twopi), naiTl, "NaIDetectorLV");
            for (int i = 0; i < 3; ++i) {
                new G4PVPlacement(nullptr, StationCentre(i, true), nLV,
                                  "N_D" + std::to_string(i + 1), worldLV, false, i, true);
                new G4PVPlacement(nullptr, StationCentre(i, false), gLV,
                                  "G_D" + std::to_string(i + 1), worldLV, false, i, true);
            }
        }
        return worldPV;
    }
};

// ------------------------------------------------------------------ sources
// Am-Be neutrons: isotropic point source at the origin, energy from a tabulated
// histogram (bin centres in the file; uniform sampling inside each bin).
class AmBeSource final : public G4VUserPrimaryGeneratorAction {
public:
    AmBeSource() : gun_(std::make_unique<G4ParticleGun>(1)) {
        gun_->SetParticleDefinition(G4Neutron::NeutronDefinition());
        gun_->SetParticlePosition(G4ThreeVector());
        LoadSpectrum(gCfg.spectrum);
    }

    void GeneratePrimaries(G4Event* event) override {
        const double cost = 2.0 * G4UniformRand() - 1.0;
        const double sint = std::sqrt(std::max(0.0, 1.0 - cost * cost));
        const double phi = twopi * G4UniformRand();
        gun_->SetParticleMomentumDirection(G4ThreeVector(sint * std::cos(phi), sint * std::sin(phi), cost));

        const double u = G4UniformRand();
        const auto it = std::upper_bound(cumulative_.begin(), cumulative_.end(), u);
        std::size_t k = static_cast<std::size_t>(std::distance(cumulative_.begin(), it));
        if (k >= centres_.size()) k = centres_.size() - 1;
        const double e = edges_[k] + G4UniformRand() * (edges_[k + 1] - edges_[k]);
        gun_->SetParticleEnergy(e * MeV);
        gun_->GeneratePrimaryVertex(event);
    }

private:
    static bool ParseNumber(const std::string& s, double& x) {
        try {
            std::size_t pos = 0;
            x = std::stod(s, &pos);
            return s.find_first_not_of(" \t\r", pos) == std::string::npos;
        } catch (const std::exception&) {
            return false;
        }
    }

    void LoadSpectrum(const std::string& filename) {
        std::ifstream in(filename);
        if (!in) throw std::runtime_error("Cannot open " + filename +
                                          ". Run the application from the project root directory.");
        std::string line;
        std::vector<double> w;
        int skipped = 0;
        while (std::getline(in, line)) {
            if (line.empty() || line[0] == '#') continue;
            std::replace(line.begin(), line.end(), ';', ',');
            std::stringstream ss(line);
            std::string eText, wText;
            double e = 0.0, wt = 0.0;
            if (!std::getline(ss, eText, ',') || !std::getline(ss, wText, ',') ||
                !ParseNumber(eText, e) || !ParseNumber(wText, wt)) {
                ++skipped;                         // header or text line
                continue;
            }
            if (e <= 0.0 || wt < 0.0) throw std::runtime_error("Invalid energy/weight in " + filename);
            if (!centres_.empty() && e <= centres_.back())
                throw std::runtime_error("Spectrum energies must increase strictly in " + filename);
            centres_.push_back(e);
            w.push_back(wt);
        }
        if (centres_.size() < 2) throw std::runtime_error("Need at least two spectrum points in " + filename);
        const double total = std::accumulate(w.begin(), w.end(), 0.0);
        if (total <= 0.0) throw std::runtime_error("Spectrum weights sum to zero.");

        const std::size_t n = centres_.size();
        edges_.resize(n + 1);
        for (std::size_t i = 1; i < n; ++i) edges_[i] = 0.5 * (centres_[i - 1] + centres_[i]);
        edges_[0] = std::max(0.0, centres_[0] - (edges_[1] - centres_[0]));
        edges_[n] = centres_[n - 1] + (centres_[n - 1] - edges_[n - 1]);

        double running = 0.0, mean = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            running += w[i] / total;
            cumulative_.push_back(running);
            mean += w[i] / total * 0.5 * (edges_[i] + edges_[i + 1]);
        }
        cumulative_.back() = 1.0;
        G4cout << "Loaded " << n << " spectrum bins from " << filename << " (" << skipped
               << " header/text line(s) skipped); " << edges_[0] << "-" << edges_[n]
               << " MeV, mean " << mean << " MeV" << G4endl;
    }

    std::unique_ptr<G4ParticleGun> gun_;
    std::vector<double> centres_, edges_, cumulative_;
};

// Controlled He-3 capture test: thermal (0.0253 eV) neutrons from the origin aimed at
// the centre of N_D1, so each neutron crosses the gas along a full diameter (1.4 cm).
class ThermalBeam final : public G4VUserPrimaryGeneratorAction {
public:
    ThermalBeam() : gun_(std::make_unique<G4ParticleGun>(1)) {
        gun_->SetParticleDefinition(G4Neutron::NeutronDefinition());
        gun_->SetParticleEnergy(0.0253 * eV);
        gun_->SetParticlePosition(G4ThreeVector());
        gun_->SetParticleMomentumDirection(StationCentre(0, true).unit());
    }
    void GeneratePrimaries(G4Event* event) override { gun_->GeneratePrimaryVertex(event); }

private:
    std::unique_ptr<G4ParticleGun> gun_;
};

// ------------------------------------------------------------------ scoring
class EventAction final : public G4UserEventAction {
public:
    struct DetectorEvent {
        int neutronEntries = 0, gammaEntries = 0, otherEntries = 0, captures = 0;
        std::set<int> tracks;
        double edep = 0.0, edepHeavy = 0.0, edepElectron = 0.0, edepOther = 0.0;
    };
    struct Crossing {
        int idx;
        int trackID;
        std::string particle;
        double energyMeV, weight;
    };
    struct Capture {
        int idx;
        double energyMeV;
        G4ThreeVector pos;
        std::string process, secondaries;
    };

    void BeginOfEventAction(const G4Event*) override {
        for (auto& d : stats_) d = DetectorEvent{};
        crossings_.clear();
        captures_.clear();
    }

    void AddEntry(int idx, int trackID, const std::string& particle, double eMeV, double weight) {
        auto& d = stats_[idx];
        if (particle == "neutron") ++d.neutronEntries;
        else if (particle == "gamma") ++d.gammaEntries;
        else ++d.otherEntries;
        d.tracks.insert(trackID);
        crossings_.push_back({idx, trackID, particle, eMeV, weight});
    }

    void AddEdep(int idx, const G4ParticleDefinition* def, double eMeV) {
        auto& d = stats_[idx];
        d.edep += eMeV;
        const auto& name = def->GetParticleName();
        if (name == "e-" || name == "e+") d.edepElectron += eMeV;
        else if (def->GetPDGCharge() != 0.0) d.edepHeavy += eMeV;   // p, t, alpha, ions, ...
        else d.edepOther += eMeV;                                     // local deposits by n, gamma
    }

    void AddCapture(int idx, double eMeV, const G4ThreeVector& pos, const std::string& proc,
                    const std::string& secs) {
        ++stats_[idx].captures;
        captures_.push_back({idx, eMeV, pos, proc, secs});
    }

    void EndOfEventAction(const G4Event* event) override {
        const int id = event->GetEventID();
        for (const auto& c : crossings_) {
            const auto& d = kDetectors[c.idx];
            OutputManager::crossings << id << ',' << d.name << ',' << d.angleDeg << ',' << d.channel
                                     << ',' << c.trackID << ',' << c.particle << ',' << c.energyMeV
                                     << ',' << c.weight << '\n';
        }
        for (const auto& c : captures_) {
            OutputManager::captures << id << ',' << kDetectors[c.idx].name << ',' << c.energyMeV << ','
                                    << c.pos.x() / mm << ',' << c.pos.y() / mm << ',' << c.pos.z() / mm
                                    << ',' << c.process << ',' << c.secondaries << '\n';
        }
        for (std::size_t i = 0; i < stats_.size(); ++i) {
            const auto& d = kDetectors[i];
            const auto& s = stats_[i];
            OutputManager::events << id << ',' << d.name << ',' << d.angleDeg << ',' << d.channel << ','
                                  << s.neutronEntries << ',' << s.gammaEntries << ',' << s.otherEntries
                                  << ',' << s.tracks.size() << ',' << s.captures << ',' << s.edep << ','
                                  << s.edepHeavy << ',' << s.edepElectron << ',' << s.edepOther << '\n';
        }
    }

private:
    std::array<DetectorEvent, 6> stats_{};
    std::vector<Crossing> crossings_;
    std::vector<Capture> captures_;
};

class SteppingAction final : public G4UserSteppingAction {
public:
    SteppingAction(EventAction* ev, PhaseSpaceWriter* writer) : ev_(ev), writer_(writer) {}

    void UserSteppingAction(const G4Step* step) override {
        if (writer_) {                       // Stage A: record and kill at the capsule surface
            writer_->RecordBoundaryCrossing(step);
            return;
        }
        const auto* pre = step->GetPreStepPoint();
        const auto* post = step->GetPostStepPoint();
        const auto* track = step->GetTrack();
        const auto* def = track->GetDefinition();

        // Entry through a detector boundary (post point lies in the new volume).
        if (post->GetStepStatus() == fGeomBoundary && post->GetPhysicalVolume()) {
            const int idx = DetectorIndex(post->GetPhysicalVolume()->GetName());
            if (idx >= 0)
                ev_->AddEntry(idx, track->GetTrackID(), def->GetParticleName(),
                              post->GetKineticEnergy() / MeV, track->GetWeight());
        }

        const auto* prePV = pre->GetPhysicalVolume();
        if (!prePV) return;
        const int idx = DetectorIndex(prePV->GetName());
        if (idx < 0) return;

        const double edep = step->GetTotalEnergyDeposit() / MeV;
        if (edep > 0.0) ev_->AddEdep(idx, def, edep * track->GetWeight());

        // He-3(n,p)T capture: a neutron step in a He-3 volume that creates a proton and a triton.
        if (kDetectors[idx].channel == "neutron" && def == G4Neutron::Definition()) {
            const auto* secs = step->GetSecondaryInCurrentStep();
            if (!secs || secs->empty()) return;
            bool proton = false, triton = false;
            std::string list;
            for (const auto* s : *secs) {
                const auto& n = s->GetDefinition()->GetParticleName();
                proton = proton || n == "proton";
                triton = triton || n == "triton";
                list += (list.empty() ? "" : " ") + n;
            }
            if (proton && triton) {
                const auto* proc = post->GetProcessDefinedStep();
                ev_->AddCapture(idx, pre->GetKineticEnergy() / MeV, post->GetPosition(),
                                proc ? proc->GetProcessName() : "unknown", list);
            }
        }
    }

private:
    EventAction* ev_;
    PhaseSpaceWriter* writer_;
};

class RunAction final : public G4UserRunAction {
public:
    explicit RunAction(PhaseSpaceWriter* writer) : writer_(writer) {}

    void BeginOfRunAction(const G4Run*) override {
        OutputManager::Open();
        if (writer_) writer_->Open();
    }

    void EndOfRunAction(const G4Run* run) override {
        OutputManager::Close();
        const int n = run->GetNumberOfEvent();
        if (writer_) {
            writer_->Close(n);
            G4cout << "Stage A: " << writer_->Records() << " phase-space records from " << n
                   << " source histories -> " << gCfg.phaseSpace << G4endl;
        }
        std::ofstream meta(gCfg.output + "/run_metadata.json");
        meta << "{\n  \"mode\": \"" << gCfg.mode << "\",\n  \"events\": " << n
             << ",\n  \"geant4\": \"" << G4Version << "\",\n  \"physics_list\": \"QGSP_BIC_HP\",\n"
             << "  \"macro\": \"" << gCfg.macro << "\",\n  \"spectrum\": \"" << gCfg.spectrum << "\",\n"
             << "  \"phase_space\": \"" << gCfg.phaseSpace << "\"\n}\n";
        G4cout << "Output written to " << gCfg.output << "/" << G4endl;
    }

private:
    PhaseSpaceWriter* writer_;
};

class ActionInitialization final : public G4VUserActionInitialization {
public:
    void Build() const override {
        PhaseSpaceWriter* writer = nullptr;
        if (gCfg.mode == "stageA")
            writer = new PhaseSpaceWriter(gCfg.phaseSpace, kCapsulePV, kOuterR, kOuterH, true);

        if (gCfg.mode == "stageB") SetUserAction(new PhaseSpacePrimaryGenerator(gCfg.phaseSpace));
        else if (gCfg.mode == "he3test") SetUserAction(new ThermalBeam);
        else SetUserAction(new AmBeSource);

        auto* ev = new EventAction;
        SetUserAction(new RunAction(writer));   // the writer lives as long as the run manager
        SetUserAction(ev);
        SetUserAction(new SteppingAction(ev, writer));
    }
};

// ------------------------------------------------------------------ main
static void Usage() {
    std::cerr << "usage: neutron_capsule [macro] [--mode full|stageA|stageB|he3test]\n"
                 "                       [--phase-space FILE] [--spectrum FILE] [--output DIR]\n";
}

int main(int argc, char** argv) {
    try {
        for (int i = 1; i < argc; ++i) {
            const std::string a = argv[i];
            auto value = [&](const char* opt) {
                if (i + 1 >= argc) throw std::runtime_error(std::string("missing value after ") + opt);
                return std::string(argv[++i]);
            };
            if (a == "--mode") gCfg.mode = value("--mode");
            else if (a == "--phase-space") gCfg.phaseSpace = value("--phase-space");
            else if (a == "--spectrum") gCfg.spectrum = value("--spectrum");
            else if (a == "--output") gCfg.output = value("--output");
            else if (a == "-h" || a == "--help") { Usage(); return 0; }
            else if (!a.empty() && a[0] == '-') { Usage(); return 2; }
            else gCfg.macro = a;
        }
        if (gCfg.mode != "full" && gCfg.mode != "stageA" && gCfg.mode != "stageB" && gCfg.mode != "he3test") {
            Usage();
            return 2;
        }
        if (gCfg.output.empty()) gCfg.output = "results/" + gCfg.mode;
        if (gCfg.mode == "stageA")
            fs::create_directories(fs::path(gCfg.phaseSpace).parent_path().empty()
                                       ? fs::path(".") : fs::path(gCfg.phaseSpace).parent_path());

        auto runManager = std::make_unique<G4RunManager>();
        runManager->SetUserInitialization(new DetectorConstruction);

        G4PhysListFactory factory;
        auto* physics = factory.GetReferencePhysList("QGSP_BIC_HP");
        if (!physics) throw std::runtime_error("Could not construct QGSP_BIC_HP.");
        runManager->SetUserInitialization(physics);
        runManager->SetUserInitialization(new ActionInitialization);
        runManager->Initialize();

        G4cout << "Mode " << gCfg.mode << ", macro " << gCfg.macro << ", output " << gCfg.output << G4endl;
        const int status = G4UImanager::GetUIpointer()->ApplyCommand("/control/execute " + gCfg.macro);
        if (status != 0) {
            std::cerr << "Geant4 macro failed with status " << status << '\n';
            return 1;
        }
    } catch (const std::exception& e) {
        std::cerr << "FATAL: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
