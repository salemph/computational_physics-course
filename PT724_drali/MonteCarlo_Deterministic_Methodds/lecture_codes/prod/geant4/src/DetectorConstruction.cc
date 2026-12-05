// DetectorConstruction.cc
// Problem A: PE cube 30 cm (rho 0.95, H bound in polyethylene -> TS_H_of_Polyethylene),
//            Pb slab 5 cm on the +x face, room air, 15 He-3 detector spheres.
// Problem B: Godiva bare HEU sphere R = 8.7407 cm in vacuum, same 15 detectors.
// Detector spheres: r = 2 cm, He-3 at 4 atm; centres at R = 25, 50, 100 cm and
// theta = 0, 45, 90, 135, 180 deg (from +x, in the x-y plane).
#include "DetectorConstruction.hh"
#include "G4NistManager.hh"
#include "G4Material.hh"
#include "G4Element.hh"
#include "G4Isotope.hh"
#include "G4Box.hh"
#include "G4Orb.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4GenericMessenger.hh"
#include "G4SystemOfUnits.hh"
#include "G4PhysicalConstants.hh"

DetectorConstruction::DetectorConstruction()
{
  // UI command:  /nsrc/problem A|B   (must precede /run/initialize)
  fMessenger = new G4GenericMessenger(this, "/nsrc/", "problem selection");
  fMessenger->DeclareProperty("problem", fProblem, "A = Cf-252 shielded source, B = Godiva");
}
DetectorConstruction::~DetectorConstruction() { delete fMessenger; }

G4double DetectorConstruction::DetVolume() const { return 4.0/3.0*pi*std::pow(2.0, 3); }
G4double DetectorConstruction::FissileVolume() const { return 4.0/3.0*pi*std::pow(8.7407, 3); }

G4VPhysicalVolume* DetectorConstruction::Construct()
{
  auto* nist = G4NistManager::Instance();

  // ---- He-3 detector gas: 4 atm, 293.15 K -----------------------------------
  auto* iHe3 = new G4Isotope("He3", 2, 3, 3.0160293*g/mole);
  auto* elHe3 = new G4Element("Helium3", "He3", 1);
  elHe3->AddIsotope(iHe3, 1.0);
  const G4double pHe = 4.0*atmosphere, THe = 293.15*kelvin;
  const G4double rhoHe = pHe*(3.0160293*g/mole)/(k_Boltzmann*Avogadro*THe);
  auto* he3 = new G4Material("He3gas", rhoHe, 1, kStateGas, THe, pHe);
  he3->AddElement(elHe3, 1);

  // ---- world ------------------------------------------------------------------
  G4Material* worldMat = (fProblem == "A") ? nist->FindOrBuildMaterial("G4_AIR")
                                           : nist->FindOrBuildMaterial("G4_Galactic");
  auto* worldS = new G4Orb("World", 200*cm);
  auto* worldLV = new G4LogicalVolume(worldS, worldMat, "World");
  auto* worldPV = new G4PVPlacement(nullptr, {}, worldLV, "World", nullptr, false, 0, true);

  if (fProblem == "A") {
    // polyethylene with thermal-scattering hydrogen
    auto* elH_TS = new G4Element("TS_H_of_Polyethylene", "H_PE", 1.0, 1.0079*g/mole);
    auto* elC = nist->FindOrBuildElement("C");
    auto* pe = new G4Material("PE_TS", 0.95*g/cm3, 2, kStateSolid, 293.6*kelvin);
    pe->AddElement(elH_TS, 2);
    pe->AddElement(elC, 1);
    auto* pb = nist->FindOrBuildMaterial("G4_Pb");

    auto* blockLV = new G4LogicalVolume(new G4Box("PE", 15*cm, 15*cm, 15*cm), pe, "PE");
    new G4PVPlacement(nullptr, {}, blockLV, "PE", worldLV, false, 0, true);
    auto* shieldLV = new G4LogicalVolume(new G4Box("Pb", 2.5*cm, 15*cm, 15*cm), pb, "Pb");
    new G4PVPlacement(nullptr, G4ThreeVector(17.5*cm, 0, 0), shieldLV, "Pb", worldLV, false, 0, true);
  } else {
    // Godiva HEU metal: atom densities (atoms/b-cm) -> mass fractions
    const G4double N[3] = {4.9184e-4, 4.4994e-2, 2.4984e-3};       // U-234, U-235, U-238
    const G4double A[3] = {234.0409521, 235.0439299, 238.0507882};  // g/mol
    auto* elU = new G4Element("U_Godiva", "U", 3);
    elU->AddIsotope(new G4Isotope("U234", 92, 234, A[0]*g/mole), N[0]/(N[0]+N[1]+N[2]));
    elU->AddIsotope(new G4Isotope("U235", 92, 235, A[1]*g/mole), N[1]/(N[0]+N[1]+N[2]));
    elU->AddIsotope(new G4Isotope("U238", 92, 238, A[2]*g/mole), N[2]/(N[0]+N[1]+N[2]));
    G4double rho = 0;                                               // g/cm3 = sum N_i A_i / N_A * 1e24
    for (int i = 0; i < 3; ++i) rho += N[i]*1e24*A[i]/6.02214076e23;
    auto* heu = new G4Material("HEU_Godiva", rho*g/cm3, 1);
    heu->AddElement(elU, 1);
    auto* coreLV = new G4LogicalVolume(new G4Orb("Core", 8.7407*cm), heu, "Core");
    new G4PVPlacement(nullptr, {}, coreLV, "Core", worldLV, false, 0, true);
  }

  // ---- 15 detectors -------------------------------------------------------------
  const G4double radii[3] = {25., 50., 100.};
  const G4double thetas[5] = {0., 45., 90., 135., 180.};
  auto* detS = new G4Orb("Det", 2.0*cm);
  int id = 0;
  for (G4double R : radii)
    for (G4double th : thetas) {
      auto* lv = new G4LogicalVolume(detS, he3, "Det" + std::to_string(id));
      G4ThreeVector pos(R*std::cos(th*deg)*cm, R*std::sin(th*deg)*cm, 0);
      new G4PVPlacement(nullptr, pos, lv, "Det" + std::to_string(id), worldLV, false, id, true);
      detLV.push_back(lv); detR.push_back(R); detTheta.push_back(th);
      ++id;
    }
  return worldPV;
}
