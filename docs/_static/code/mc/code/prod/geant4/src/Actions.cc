// Actions.cc -- source sampling, scoring and output.
#include "Actions.hh"
#include "DetectorConstruction.hh"
#include "G4ParticleGun.hh"
#include "G4Neutron.hh"
#include "G4Event.hh"
#include "G4Run.hh"
#include "G4Step.hh"
#include "G4Track.hh"
#include "G4VProcess.hh"
#include "G4LogicalVolume.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"
#include "Randomize.hh"
#include <fstream>
#include <cmath>

// ------------------------------------------------------------------ source
PrimaryGeneratorAction::PrimaryGeneratorAction(const DetectorConstruction* det) : fDet(det)
{
  fGun = new G4ParticleGun(1);
  fGun->SetParticleDefinition(G4Neutron::Definition());
  fGun->SetParticlePosition(G4ThreeVector(0, 0, 0));
}
PrimaryGeneratorAction::~PrimaryGeneratorAction() { delete fGun; }

// Watt sampling: draw E from the Maxwellian-like envelope g(E) ~ E^(1/2) exp(-E/a') is
// avoided; we use the classic algorithm of the MCNP manual / Everett & Cashwell [VERIFY]:
//   K = 1 + a b/8,  L = a (K + sqrt(K^2 - 1)),  M = L/a - 1
//   repeat: x = -ln xi1, y = -ln xi2  until (y - M(x+1))^2 <= b L x ;  E = L x
G4double PrimaryGeneratorAction::SampleWatt(G4double a, G4double b) const
{
  const G4double K = 1.0 + a*b/8.0;
  const G4double L = a*(K + std::sqrt(K*K - 1.0));
  const G4double M = L/a - 1.0;
  while (true) {
    const G4double x = -std::log(G4UniformRand());
    const G4double y = -std::log(G4UniformRand());
    if ((y - M*(x + 1.0))*(y - M*(x + 1.0)) <= b*L*x) return L*x;   // MeV
  }
}

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* ev)
{
  const bool A = (fDet->Problem() == "A");
  const G4double E = A ? SampleWatt(1.025, 2.926) : SampleWatt(0.988, 2.249);
  // isotropic direction
  const G4double mu = 2.0*G4UniformRand() - 1.0, ph = twopi*G4UniformRand();
  const G4double st = std::sqrt(1.0 - mu*mu);
  fGun->SetParticleMomentumDirection(G4ThreeVector(st*std::cos(ph), st*std::sin(ph), mu));
  fGun->SetParticleEnergy(E*MeV);
  if (!A) {   // Godiva: start uniformly inside the sphere (r = R xi^(1/3))
    const G4double r = 8.7407*cm*std::cbrt(G4UniformRand());
    const G4double m2 = 2.0*G4UniformRand() - 1.0, p2 = twopi*G4UniformRand();
    const G4double s2 = std::sqrt(1.0 - m2*m2);
    fGun->SetParticlePosition(G4ThreeVector(r*s2*std::cos(p2), r*s2*std::sin(p2), r*m2));
  }
  fGun->GeneratePrimaryVertex(ev);
}

// ------------------------------------------------------------------ scoring
RunAction::RunAction(const DetectorConstruction* det) : fDet(det) {}
void RunAction::BeginOfRunAction(const G4Run*) { fTL.fill(0); fTL2.fill(0); fNP.fill(0); fFissN = 0; }

void RunAction::EndOfRunAction(const G4Run* run)
{
  const G4double N = run->GetNumberOfEvent();
  if (N == 0) return;
  const G4double V = fDet->DetVolume();                       // cm^3
  std::ofstream out("nsrc_problem" + fDet->Problem() + ".csv");
  out << "R_cm,theta_deg,flux_per_src_cm-2,rel_err_approx,He3np_per_src\n";
  for (int i = 0; i < 15; ++i) {
    const G4double phi = fTL[i]/cm/V/N;                       // track-length estimator
    // per-step variance (approximate: ignores correlation of steps within a history)
    const G4double m1 = fTL[i]/cm/N, m2 = fTL2[i]/(cm*cm)/N;
    const G4double rel = (m1 > 0) ? std::sqrt(std::max(0.0, m2 - m1*m1)/N)/m1 : 0.0;
    out << fDet->detR[i] << "," << fDet->detTheta[i] << "," << phi << "," << rel << ","
        << fNP[i]/N << "\n";
  }
  if (fDet->Problem() == "B")   // first-generation multiplication (NOT the fundamental-mode k)
    out << "# fission neutrons per source neutron (k_1 estimate) = " << fFissN/N << "\n";
  G4cout << "nsrc: results written for problem " << fDet->Problem() << G4endl;
}

void SteppingAction::UserSteppingAction(const G4Step* step)
{
  const G4Track* tr = step->GetTrack();
  if (tr->GetDefinition() != G4Neutron::Definition()) {
    return;
  }
  auto* lv = step->GetPreStepPoint()->GetTouchableHandle()->GetVolume()->GetLogicalVolume();
  for (int i = 0; i < 15; ++i)
    if (lv == fDet->detLV[i]) {
      fRun->AddTrackLength(i, step->GetStepLength());
      const G4VProcess* p = step->GetPostStepPoint()->GetProcessDefinedStep();
      if (p && p->GetProcessName() == "neutronInelastic") fRun->AddReaction(i);  // He-3(n,p)
      break;
    }
  // Godiva: count secondary neutrons created by fission
  const G4VProcess* p = step->GetPostStepPoint()->GetProcessDefinedStep();
  if (p && p->GetProcessName() == "nFission")
    for (const auto* sec : *step->GetSecondaryInCurrentStep())
      if (sec->GetDefinition() == G4Neutron::Definition()) fRun->AddFissionNeutrons(1);
}

void ActionInitialization::Build() const
{
  auto* run = new RunAction(fDet);
  SetUserAction(new PrimaryGeneratorAction(fDet));
  SetUserAction(run);
  SetUserAction(new SteppingAction(fDet, run));
}
