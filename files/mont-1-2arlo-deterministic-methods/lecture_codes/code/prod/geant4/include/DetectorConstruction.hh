// DetectorConstruction.hh -- geometry/materials for Problem A or B.
#ifndef DetectorConstruction_h
#define DetectorConstruction_h 1
#include "G4VUserDetectorConstruction.hh"
#include "G4ThreeVector.hh"
#include "globals.hh"
#include <vector>
class G4LogicalVolume;
class G4GenericMessenger;

class DetectorConstruction : public G4VUserDetectorConstruction
{
public:
  DetectorConstruction();
  ~DetectorConstruction() override;
  G4VPhysicalVolume* Construct() override;

  const G4String& Problem() const { return fProblem; }        // "A" or "B"
  // detector bookkeeping shared with the scoring classes
  static constexpr int kNDet = 15;
  std::vector<G4LogicalVolume*> detLV;                        // one per detector
  std::vector<G4double> detR, detTheta;                       // cm, degrees
  G4double DetVolume() const;                                 // cm^3
  G4double FissileVolume() const;                             // Godiva only

private:
  G4String fProblem = "A";
  G4GenericMessenger* fMessenger = nullptr;
};
#endif
