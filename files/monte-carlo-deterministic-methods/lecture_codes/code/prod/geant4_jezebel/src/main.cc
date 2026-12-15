// main.cc -- Geant4 translation of the SCALE study detector.inp:
//            Jezebel (PU-MET-FAST-001) fission source -> sphere of dry air at x = 100 cm.
//
//   SCALE                         this program / script
//   ---------------------------   -----------------------------------------------------
//   CSAS6 / KENO-VI  (k-eff,      --mode keff : generation-by-generation fission-source
//   read grid 1, cds=yes)         iteration; k per generation; fission sites of the
//                                 active generations collected on the same 12x12x12 mesh
//                                 (-7..7 cm) -> fission_source_3dmap.csv, and their
//                                 energies -> fission_spectrum.csv
//   MT2MSM                        python/mt2msm.py : mesh tally -> normalised mesh source
//                                 (fission_source_msm.csv + energy pdf)
//   MAVRIC / Monaco (meshSource,  --mode fixed : fixed-source run from the mesh source,
//   mixture=1 allowResampling,    sampled only inside Jezebel (rejection = resampling),
//   noFissions, regionTally)      fission neutrons killed (= noFissions), track-length
//                                 flux in the air sphere per source neutron, in batches
//
// Geometry and materials follow the SCALE input exactly: Jezebel r = 6.38493 cm at the
// origin (Pu-239 0.037047, Pu-240 0.0017512, Pu-241 0.00011674, Ga 0.0013752 atoms/b-cm),
// an identical sphere of dry air at x = 100 cm, void inside the boundary sphere r = 114 cm
// centred at x = 57 cm (vacuum outside).  --cu puts copper in place of gallium, as in the
// first version of detector.inp.
//
// Differences that remain (see the course page): continuous-energy G4NDL data instead of
// the 200-group v7-200n47g library; Geant4 has no implicit capture, survival biasing or
// weight windows, so both stages are analog; KENO collects the fission source with
// track-length weights, here every fission neutron born is one site.
//
// Usage:
//   jezebel macros/jezebel.mac --mode keff  [--npg 20000 --gen 250 --nsk 50] [--cu]
//   python3 python/mt2msm.py results/keff
//   jezebel macros/jezebel.mac --mode fixed [--per-batch 1000000 --batches 10] [--cu]
// The macro only sets verbosity and random seeds; the generations/batches are run by main().
#include "G4Box.hh"
#include "G4Element.hh"
#include "G4Event.hh"
#include "G4HadronicProcessType.hh"
#include "G4Isotope.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4Neutron.hh"
#include "G4NistManager.hh"
#include "G4Orb.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4PhysListFactory.hh"
#include "G4PhysicalConstants.hh"
#include "G4RunManager.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4UImanager.hh"
#include "G4UserStackingAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4VProcess.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4ios.hh"
#include "Randomize.hh"

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <memory>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;

// ------------------------------------------------------------------ configuration
struct Config {
    std::string mode = "keff";
    std::string macro = "macros/jezebel.mac";
    std::string output;                    // default results/<mode>
    std::string msmDir = "results/keff";   // where mt2msm.py wrote the mesh source
    int npg = 20000, gen = 250, nsk = 50;  // KENO: npg=80000 gen=1525 nsk=25
    long perBatch = 1000000;               // MAVRIC: perBatch=10000000
    int batches = 10;
    bool gallium = true;
};
static Config gCfg;

static const G4double kJezebelR = 6.38493 * cm;
static const G4double kDetectorX = 100.0 * cm;
static const G4double kBoundaryR = 114.0 * cm, kBoundaryX = 57.0 * cm;
static const G4double kDetectorVolume = 1090.3277 * cm3;   // vol= of the SCALE input

// Mesh of "read grid 1": 12 x 12 x 12 over -7 ... 7 cm.
static const int kMesh = 12;
static const G4double kMeshLo = -7.0 * cm, kMeshHi = 7.0 * cm;

// Energy grids (MeV): fission spectrum 1 keV..20 MeV, flux 1e-5 eV..20 MeV, log bins.
static const int kNSpec = 100, kNFlux = 100;
static const double kSpecLo = 1e-3, kSpecHi = 20.0, kFluxLo = 1e-11, kFluxHi = 20.0;

static int LogBin(double e, double lo, double hi, int n) {
    if (e < lo || e >= hi) return -1;
    return std::min(n - 1, static_cast<int>(n * std::log(e / lo) / std::log(hi / lo)));
}

struct Site {
    G4ThreeVector pos, dir;
    double eMeV;
};

// Shared state of the two modes (sequential run manager).
struct State {
    std::vector<Site> source;   // sites of the current generation (keff)
    std::vector<Site> bank;     // fission neutrons born in the current generation
    bool active = false;
    std::vector<double> mesh = std::vector<double>(kMesh * kMesh * kMesh, 0.0);
    std::vector<double> spectrum = std::vector<double>(kNSpec, 0.0);
    // fixed source
    std::vector<double> cellCdf, specCdf;
    std::vector<int> cellIndex;
    double trackLength = 0.0;                           // neutron track length in air (mm)
    std::vector<double> fluxE = std::vector<double>(kNFlux, 0.0);
    long resampled = 0;
};
static State gS;

// ------------------------------------------------------------------ geometry
class DetectorConstruction final : public G4VUserDetectorConstruction {
public:
    G4VPhysicalVolume* Construct() override {
        auto* nist = G4NistManager::Instance();
        auto* vacuum = nist->FindOrBuildMaterial("G4_Galactic");
        auto* air = nist->FindOrBuildMaterial("G4_AIR");   // SCALE dry-air at 293 K [VERIFY density]

        // Jezebel from the number densities of the SCALE input (atoms/b-cm).
        struct Nuc { const char* name; int a; double amass, n; };
        const std::array<Nuc, 3> pu{{{"Pu239", 239, 239.0521634, 0.037047},
                                     {"Pu240", 240, 240.0538135, 0.0017512},
                                     {"Pu241", 241, 241.0568515, 0.00011674}}};
        auto* puEl = new G4Element("Plutonium_Jezebel", "Pu", 3);
        double nPu = 0.0, massPu = 0.0;
        for (const auto& p : pu) { nPu += p.n; massPu += p.n * p.amass; }
        for (const auto& p : pu)
            puEl->AddIsotope(new G4Isotope(p.name, 94, p.a, p.amass * g / mole), p.n / nPu);
        auto* minor = nist->FindOrBuildElement(gCfg.gallium ? "Ga" : "Cu");
        const double nMinor = 0.0013752;
        const double massMinor = nMinor * minor->GetA() / (g / mole);
        const double rho = (massPu + massMinor) * 1e24 / 6.02214076e23;   // g/cm3
        auto* jez = new G4Material("Jezebel", rho * g / cm3, 2);
        jez->AddElement(puEl, massPu / (massPu + massMinor));
        jez->AddElement(minor, massMinor / (massPu + massMinor));
        G4cout << "Jezebel: rho = " << rho << " g/cm3, " << (gCfg.gallium ? "Ga" : "Cu")
               << " as the minor component, " << jez->GetTotNbOfAtomsPerVolume() * cm3 * 1e-24
               << " atoms/b-cm" << G4endl;

        auto* worldLV = new G4LogicalVolume(new G4Box("World", 2 * m, 2 * m, 2 * m), vacuum, "WorldLV");
        auto* worldPV = new G4PVPlacement(nullptr, {}, worldLV, "WorldPV", nullptr, false, 0, true);
        // Boundary sphere 53 (r = 114 cm, centre x = 57 cm): void inside, nothing outside.
        auto* bLV = new G4LogicalVolume(new G4Orb("Boundary", kBoundaryR), vacuum, "BoundaryLV");
        new G4PVPlacement(nullptr, {kBoundaryX, 0, 0}, bLV, "BoundaryPV", worldLV, false, 0, true);
        // Daughters are placed relative to the boundary centre.
        new G4PVPlacement(nullptr, {-kBoundaryX, 0, 0},
                          new G4LogicalVolume(new G4Orb("Jezebel", kJezebelR), jez, "JezebelLV"),
                          "JezebelPV", bLV, false, 0, true);
        new G4PVPlacement(nullptr, {kDetectorX - kBoundaryX, 0, 0},
                          new G4LogicalVolume(new G4Orb("AirDetector", kJezebelR), air, "AirDetectorLV"),
                          "AirDetectorPV", bLV, false, 0, true);
        return worldPV;
    }
};

// ------------------------------------------------------------------ sources
static G4ThreeVector Isotropic() {
    const double mu = 2.0 * G4UniformRand() - 1.0, phi = twopi * G4UniformRand();
    const double s = std::sqrt(std::max(0.0, 1.0 - mu * mu));
    return {s * std::cos(phi), s * std::sin(phi), mu};
}

// Watt spectrum, Pu-239 (a = 0.966 MeV, b = 2.842 /MeV), MCNP rejection rule
// (mean 3a/2 + a^2 b/4 = 2.112 MeV, checked by sampling);
// used only for the first generation (KENO also starts from a fission spectrum).
static double SampleWatt(double a = 0.966, double b = 2.842) {
    const double k = 1.0 + a * b / 8.0;
    const double l = a * (k + std::sqrt(k * k - 1.0));
    const double mm = l / a - 1.0;
    while (true) {
        const double x = -std::log(G4UniformRand()), y = -std::log(G4UniformRand());
        if ((y - mm * (x + 1.0)) * (y - mm * (x + 1.0)) <= b * l * x) return l * x;
    }
}

class PrimaryGenerator final : public G4VUserPrimaryGeneratorAction {
public:
    PrimaryGenerator() : gun_(std::make_unique<G4ParticleGun>(1)) {
        gun_->SetParticleDefinition(G4Neutron::Definition());
    }

    void GeneratePrimaries(G4Event* event) override {
        Site s;
        if (gCfg.mode == "keff") s = gS.source.at(static_cast<std::size_t>(event->GetEventID()));
        else s = SampleMeshSource();
        gun_->SetParticlePosition(s.pos);
        gun_->SetParticleMomentumDirection(s.dir);
        gun_->SetParticleEnergy(s.eMeV * MeV);
        gun_->GeneratePrimaryVertex(event);
    }

private:
    // MAVRIC mesh source with mixture=1 allowResampling: choose a cell from the mesh pdf,
    // a uniform point in it, and resample until the point lies inside Jezebel.
    static Site SampleMeshSource() {
        const double d = (kMeshHi - kMeshLo) / kMesh;
        G4ThreeVector p;
        while (true) {
            const auto it = std::upper_bound(gS.cellCdf.begin(), gS.cellCdf.end(), G4UniformRand());
            const std::size_t c = std::min<std::size_t>(it - gS.cellCdf.begin(), gS.cellCdf.size() - 1);
            const int idx = gS.cellIndex[c];
            const int i = idx / (kMesh * kMesh), j = (idx / kMesh) % kMesh, k = idx % kMesh;
            p = {kMeshLo + (i + G4UniformRand()) * d, kMeshLo + (j + G4UniformRand()) * d,
                 kMeshLo + (k + G4UniformRand()) * d};
            if (p.mag() < kJezebelR) break;
            ++gS.resampled;
        }
        const auto it = std::upper_bound(gS.specCdf.begin(), gS.specCdf.end(), G4UniformRand());
        const int b = std::min<int>(static_cast<int>(it - gS.specCdf.begin()), kNSpec - 1);
        const double r = std::log(kSpecHi / kSpecLo) / kNSpec;
        const double e = kSpecLo * std::exp((b + G4UniformRand()) * r);   // log-uniform in the bin
        return {p, Isotropic(), e};
    }

    std::unique_ptr<G4ParticleGun> gun_;
};

// ------------------------------------------------------------------ physics bookkeeping
// Only neutrons are transported (the MAVRIC source and tally are neutron-only).
// Fission neutrons: keff mode -> banked for the next generation and killed here
// (generations are separated as in KENO); fixed mode -> killed (noFissions).
class StackingAction final : public G4UserStackingAction {
public:
    G4ClassificationOfNewTrack ClassifyNewTrack(const G4Track* t) override {
        if (t->GetParentID() == 0) return fUrgent;                  // primary
        if (t->GetDefinition() != G4Neutron::Definition()) return fKill;
        const auto* proc = t->GetCreatorProcess();
        if (!proc || proc->GetProcessSubType() != fFission) return fUrgent;   // (n,2n) etc.
        if (gCfg.mode == "keff") {
            gS.bank.push_back({t->GetPosition(), t->GetMomentumDirection(), t->GetKineticEnergy() / MeV});
            if (gS.active) {
                const G4ThreeVector& p = t->GetPosition();
                const double d = (kMeshHi - kMeshLo) / kMesh;
                const int i = static_cast<int>((p.x() - kMeshLo) / d);
                const int j = static_cast<int>((p.y() - kMeshLo) / d);
                const int k = static_cast<int>((p.z() - kMeshLo) / d);
                if (i >= 0 && i < kMesh && j >= 0 && j < kMesh && k >= 0 && k < kMesh)
                    gS.mesh[(i * kMesh + j) * kMesh + k] += 1.0;
                const int b = LogBin(t->GetKineticEnergy() / MeV, kSpecLo, kSpecHi, kNSpec);
                if (b >= 0) gS.spectrum[b] += 1.0;
            }
        }
        return fKill;
    }
};

class SteppingAction final : public G4UserSteppingAction {
public:
    void UserSteppingAction(const G4Step* step) override {
        if (gCfg.mode != "fixed") return;
        const auto* pv = step->GetPreStepPoint()->GetPhysicalVolume();
        if (!pv || pv->GetName() != "AirDetectorPV") return;
        const double w = step->GetTrack()->GetWeight() * step->GetStepLength();
        gS.trackLength += w;
        const int b = LogBin(step->GetPreStepPoint()->GetKineticEnergy() / MeV, kFluxLo, kFluxHi, kNFlux);
        if (b >= 0) gS.fluxE[b] += w;
    }
};

class ActionInitialization final : public G4VUserActionInitialization {
public:
    void Build() const override {
        SetUserAction(new PrimaryGenerator);
        SetUserAction(new StackingAction);
        SetUserAction(new SteppingAction);
    }
};

// ------------------------------------------------------------------ helpers
static double Mean(const std::vector<double>& v) { return std::accumulate(v.begin(), v.end(), 0.0) / v.size(); }
static double SdMean(const std::vector<double>& v) {
    if (v.size() < 2) return 0.0;
    const double m = Mean(v);
    double s = 0.0;
    for (double x : v) s += (x - m) * (x - m);
    return std::sqrt(s / (v.size() - 1) / v.size());
}

static void RunKeff(G4RunManager* rm) {
    fs::create_directories(gCfg.output);
    std::ofstream hist(gCfg.output + "/keff_history.csv");
    hist << "generation,active,k_generation,k_mean_active,sigma_mean\n";
    // Generation 1: all neutrons at the centre (nst=6, tfx=tfy=tfz=0), Watt energies.
    gS.source.clear();
    for (int i = 0; i < gCfg.npg; ++i) gS.source.push_back({{}, Isotropic(), SampleWatt()});
    std::vector<double> kAct;
    for (int g = 1; g <= gCfg.gen; ++g) {
        gS.active = g > gCfg.nsk;
        gS.bank.clear();
        rm->BeamOn(gCfg.npg);
        const double k = static_cast<double>(gS.bank.size()) / gCfg.npg;
        if (gS.active) kAct.push_back(k);
        const double km = kAct.empty() ? 0.0 : Mean(kAct), ks = SdMean(kAct);
        hist << g << ',' << gS.active << ',' << std::setprecision(6) << k << ',' << km << ',' << ks << '\n';
        G4cout << "generation " << std::setw(5) << g << (gS.active ? "  active " : "  skipped")
               << "  k = " << std::fixed << std::setprecision(5) << k;
        if (!kAct.empty()) G4cout << "   mean " << km << " +- " << ks;
        G4cout << std::defaultfloat << G4endl;
        if (gS.bank.empty()) throw std::runtime_error("No fission neutrons: check the G4NDL data.");
        // Next generation: npg sites drawn uniformly (with replacement) from the bank.
        gS.source.resize(gCfg.npg);
        for (auto& s : gS.source) {
            s = gS.bank[std::min<std::size_t>(gS.bank.size() - 1,
                                              static_cast<std::size_t>(G4UniformRand() * gS.bank.size()))];
            s.dir = Isotropic();
        }
    }
    // read grid 1 + cds=yes  ->  fission-source mesh ("3dmap") and fission spectrum.
    const double d = (kMeshHi - kMeshLo) / kMesh / cm;
    std::ofstream map(gCfg.output + "/fission_source_3dmap.csv");
    map << "i,j,k,x_lo_cm,x_hi_cm,y_lo_cm,y_hi_cm,z_lo_cm,z_hi_cm,fission_neutrons\n";
    for (int i = 0; i < kMesh; ++i)
        for (int j = 0; j < kMesh; ++j)
            for (int k = 0; k < kMesh; ++k) {
                const double lo = kMeshLo / cm;
                map << i << ',' << j << ',' << k << ',' << lo + i * d << ',' << lo + (i + 1) * d << ','
                    << lo + j * d << ',' << lo + (j + 1) * d << ',' << lo + k * d << ',' << lo + (k + 1) * d
                    << ',' << gS.mesh[(i * kMesh + j) * kMesh + k] << '\n';
            }
    std::ofstream spec(gCfg.output + "/fission_spectrum.csv");
    spec << "e_lo_MeV,e_hi_MeV,fission_neutrons\n";
    for (int b = 0; b < kNSpec; ++b) {
        const double r = std::log(kSpecHi / kSpecLo) / kNSpec;
        spec << kSpecLo * std::exp(b * r) << ',' << kSpecLo * std::exp((b + 1) * r) << ',' << gS.spectrum[b] << '\n';
    }
    std::ofstream res(gCfg.output + "/keff_result.txt");
    res << "k_eff = " << std::setprecision(6) << Mean(kAct) << " +- " << SdMean(kAct) << "  (" << kAct.size()
        << " active generations of " << gCfg.npg << ", " << gCfg.nsk << " skipped; sigma ignores"
        << " generation-to-generation correlation)\n";
    G4cout << "k_eff = " << Mean(kAct) << " +- " << SdMean(kAct) << G4endl;
}

static void LoadMeshSource() {
    const std::string mf = gCfg.msmDir + "/fission_source_msm.csv";
    const std::string sf = gCfg.msmDir + "/fission_spectrum_pdf.csv";
    std::ifstream m(mf), s(sf);
    if (!m || !s) throw std::runtime_error("Missing " + mf + " or " + sf + ": run python/mt2msm.py first.");
    std::string line;
    std::getline(m, line);
    double run = 0.0;
    while (std::getline(m, line)) {            // i,j,k,probability
        std::stringstream ss(line);
        std::string a, b, c, p;
        std::getline(ss, a, ','); std::getline(ss, b, ','); std::getline(ss, c, ','); std::getline(ss, p, ',');
        const double pr = std::stod(p);
        if (pr <= 0.0) continue;
        run += pr;
        gS.cellIndex.push_back((std::stoi(a) * kMesh + std::stoi(b)) * kMesh + std::stoi(c));
        gS.cellCdf.push_back(run);
    }
    std::getline(s, line);
    double runE = 0.0;
    while (std::getline(s, line)) {            // e_lo_MeV,e_hi_MeV,probability
        std::stringstream ss(line);
        std::string lo, hi, p;
        std::getline(ss, lo, ','); std::getline(ss, hi, ','); std::getline(ss, p, ',');
        runE += std::stod(p);
        gS.specCdf.push_back(runE);
    }
    if (gS.cellCdf.empty() || static_cast<int>(gS.specCdf.size()) != kNSpec)
        throw std::runtime_error("Mesh source files are empty or have the wrong energy grid.");
    for (auto& x : gS.cellCdf) x /= run;
    for (auto& x : gS.specCdf) x /= runE;
    G4cout << "Mesh source: " << gS.cellCdf.size() << " non-empty cells" << G4endl;
}

static void RunFixed(G4RunManager* rm) {
    LoadMeshSource();
    fs::create_directories(gCfg.output);
    const double v = kDetectorVolume / mm3;
    std::vector<double> phi;
    std::vector<double> fluxSum(kNFlux, 0.0);
    std::ofstream bt(gCfg.output + "/region_tally_batches.csv");
    bt << "batch,histories,flux_per_cm2_per_source_neutron\n";
    for (int b = 1; b <= gCfg.batches; ++b) {
        gS.trackLength = 0.0;
        std::fill(gS.fluxE.begin(), gS.fluxE.end(), 0.0);
        rm->BeamOn(static_cast<G4int>(gCfg.perBatch));
        // track length [mm] / V [mm3] = 1/mm2 per history; x 100 -> 1/cm2
        const double fcm = gS.trackLength / v / gCfg.perBatch * 100.0;
        phi.push_back(fcm);
        for (int k = 0; k < kNFlux; ++k) fluxSum[k] += gS.fluxE[k] / v / gCfg.perBatch * 100.0;
        bt << b << ',' << gCfg.perBatch << ',' << std::setprecision(8) << fcm << '\n';
        G4cout << "batch " << b << "  flux = " << fcm << " /cm2 per source neutron" << G4endl;
    }
    std::ofstream rt(gCfg.output + "/region_tally.txt");
    rt << "regionTally 1 (unit=1 region=2, air sphere at x = 100 cm), neutrons, all energies\n"
       << "flux = " << std::setprecision(6) << Mean(phi) << " +- " << SdMean(phi)
       << " /cm2 per fission-source neutron (" << gCfg.batches << " batches of " << gCfg.perBatch << ")\n"
       << "source points rejected outside Jezebel (resampled): " << gS.resampled << "\n";
    std::ofstream fe(gCfg.output + "/region_tally_energy.csv");
    fe << "e_lo_MeV,e_hi_MeV,flux_per_cm2_per_source_neutron\n";
    const double r = std::log(kFluxHi / kFluxLo) / kNFlux;
    for (int k = 0; k < kNFlux; ++k)
        fe << kFluxLo * std::exp(k * r) << ',' << kFluxLo * std::exp((k + 1) * r) << ','
           << fluxSum[k] / gCfg.batches << '\n';
    G4cout << "flux = " << Mean(phi) << " +- " << SdMean(phi) << " /cm2 per source neutron" << G4endl;
}

// ------------------------------------------------------------------ main
static void Usage() {
    std::cerr << "usage: jezebel [macro] --mode keff|fixed [--npg N --gen N --nsk N]\n"
                 "               [--per-batch N --batches N] [--msm DIR] [--output DIR] [--cu]\n";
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
            else if (a == "--npg") gCfg.npg = std::stoi(value("--npg"));
            else if (a == "--gen") gCfg.gen = std::stoi(value("--gen"));
            else if (a == "--nsk") gCfg.nsk = std::stoi(value("--nsk"));
            else if (a == "--per-batch") gCfg.perBatch = std::stol(value("--per-batch"));
            else if (a == "--batches") gCfg.batches = std::stoi(value("--batches"));
            else if (a == "--msm") gCfg.msmDir = value("--msm");
            else if (a == "--output") gCfg.output = value("--output");
            else if (a == "--cu") gCfg.gallium = false;
            else if (a == "-h" || a == "--help") { Usage(); return 0; }
            else if (!a.empty() && a[0] == '-') { Usage(); return 2; }
            else gCfg.macro = a;
        }
        if ((gCfg.mode != "keff" && gCfg.mode != "fixed") || gCfg.npg < 1 || gCfg.gen <= gCfg.nsk ||
            gCfg.nsk < 0 || gCfg.perBatch < 1 || gCfg.batches < 2) {
            Usage();
            return 2;
        }
        if (gCfg.output.empty()) gCfg.output = "results/" + gCfg.mode;

        auto rm = std::make_unique<G4RunManager>();
        rm->SetUserInitialization(new DetectorConstruction);
        G4PhysListFactory factory;
        auto* physics = factory.GetReferencePhysList("QGSP_BIC_HP");
        if (!physics) throw std::runtime_error("Could not construct QGSP_BIC_HP.");
        rm->SetUserInitialization(physics);
        rm->SetUserInitialization(new ActionInitialization);
        rm->Initialize();
        if (G4UImanager::GetUIpointer()->ApplyCommand("/control/execute " + gCfg.macro) != 0)
            throw std::runtime_error("macro " + gCfg.macro + " failed");

        if (gCfg.mode == "keff") RunKeff(rm.get());
        else RunFixed(rm.get());
    } catch (const std::exception& e) {
        std::cerr << "FATAL: " << e.what() << '\n';
        return 1;
    }
    return 0;
}
