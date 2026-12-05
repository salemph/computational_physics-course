// nsrc.cc -- main(): builds the run manager, physics list and user actions.
// Physics: QGSP_BIC_HP = Binary-cascade hadronics + high-precision (G4NDL,
// ENDF-based) neutron transport below 20 MeV; G4ThermalNeutrons adds the
// S(alpha,beta) thermal-scattering models for materials whose element is a
// "TS_" element (here TS_H_of_Polyethylene)  [VERIFY for your Geant4 version].
#include "G4RunManagerFactory.hh"
#include "G4UImanager.hh"
#include "QGSP_BIC_HP.hh"
#include "G4ThermalNeutrons.hh"
#include "DetectorConstruction.hh"
#include "Actions.hh"
#include "Randomize.hh"

int main(int argc, char** argv)
{
  G4Random::setTheEngine(new CLHEP::MixMaxRng);
  auto* run = G4RunManagerFactory::CreateRunManager(G4RunManagerType::Serial);

  auto* det = new DetectorConstruction();          // geometry + materials (Problem A or B)
  run->SetUserInitialization(det);

  auto* phys = new QGSP_BIC_HP();                   // reference physics list
  phys->RegisterPhysics(new G4ThermalNeutrons());   // thermal S(alpha,beta) for TS_ materials
  run->SetUserInitialization(phys);

  run->SetUserInitialization(new ActionInitialization(det));  // source, scoring, output

  auto* ui = G4UImanager::GetUIpointer();
  if (argc > 1) ui->ApplyCommand(G4String("/control/execute ") + argv[1]);
  delete run;
  return 0;
}
