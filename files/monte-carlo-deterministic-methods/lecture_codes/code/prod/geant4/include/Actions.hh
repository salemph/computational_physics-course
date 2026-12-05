// Actions.hh -- primary generator, run/stepping actions and the action initialization.
#ifndef Actions_h
#define Actions_h 1
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4VUserActionInitialization.hh"
#include "G4UserRunAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4Accumulable.hh"
#include "globals.hh"
#include <array>
class G4ParticleGun;
class DetectorConstruction;

// Isotropic point source at the origin; energy sampled from a Watt spectrum
//   f(E) ~ exp(-E/a) sinh(sqrt(b E)),  a = 1.025 MeV, b = 2.926 /MeV (Cf-252)
//   For Godiva the same Watt form with U-235 thermal-fission parameters is used
//   only as the *first-generation* source (a = 0.988 MeV, b = 2.249 /MeV) [VERIFY].
class PrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction
{
public:
  explicit PrimaryGeneratorAction(const DetectorConstruction* det);
  ~PrimaryGeneratorAction() override;
  void GeneratePrimaries(G4Event*) override;
private:
  G4double SampleWatt(G4double a, G4double b) const;   // Kalos-Whitlock style rejection
  G4ParticleGun* fGun;
  const DetectorConstruction* fDet;
};

// Scoring: track-length flux estimator in each detector,  phi = sum(step length)/V,
// plus a count of He-3(n,p) reactions, plus (Godiva) neutrons born in fission.
class RunAction : public G4UserRunAction
{
public:
  explicit RunAction(const DetectorConstruction* det);
  void BeginOfRunAction(const G4Run*) override;
  void EndOfRunAction(const G4Run*) override;
  void AddTrackLength(int i, G4double l) { fTL[i] += l; fTL2[i] += l*l; }
  void AddReaction(int i) { fNP[i] += 1.0; }
  void AddFissionNeutrons(int n) { fFissN += n; }
private:
  const DetectorConstruction* fDet;
  std::array<G4double, 15> fTL{}, fTL2{}, fNP{};
  G4double fFissN = 0;
};

class SteppingAction : public G4UserSteppingAction
{
public:
  SteppingAction(const DetectorConstruction* det, RunAction* run) : fDet(det), fRun(run) {}
  void UserSteppingAction(const G4Step*) override;
private:
  const DetectorConstruction* fDet;
  RunAction* fRun;
};

class ActionInitialization : public G4VUserActionInitialization
{
public:
  explicit ActionInitialization(const DetectorConstruction* det) : fDet(det) {}
  void Build() const override;
private:
  const DetectorConstruction* fDet;
};
#endif
