#ifndef GRAINITACALOSDACTION_H
#define GRAINITACALOSDACTION_H 1

#include "DDG4/Geant4SensDetAction.h"
#include "DDSegmentation/Segmentation.h"

#include "G4ThreeVector.hh"

#include <cmath>
#include <string>
#include <vector>

namespace dd4hep {
namespace DDSegmentation {
  class FCCSWGridRhoPhiTheta_k4geo;
}
namespace sim {

  class GrainitaCaloSDData {
  public:
    GrainitaCaloSDData() = default;
    ~GrainitaCaloSDData() = default;

    Geant4Sensitive* sensitive{};
    int rawCollectionID = 0;
    std::string rawCollectionName = "GrainitaCalorimeterHitsRaw";
    // Arm length, in cells along phi and along theta, of the diamond-shaped
    // light-sharing window centred on the hit cell; 0 keeps only the hit cell.
    int neighborRadius = 3;
    const DDSegmentation::FCCSWGridRhoPhiTheta_k4geo* segmentation{};
    double fiberAttenuationLength = 1000.; // mm
    double outerRadius = 2645.;            // mm

    // Light response function parameters
    bool useLightResponseFunction = true;
    // Light response function:
    //    y = slope*x + intersect (x<x0)
    //    y = norm*exp(-x/AttLength) (x>=x0)
    double x0 = 0.856;
    double AttLength = 3.4; // mm
    double slope = 0.93;
    double intersect = 0.206;
    double norm = 1. / std::exp(-1. * x0 / AttLength);

    // Per-step work buffers, kept to avoid reallocating them for every step
    std::vector<CellID> cellIDs;
    std::vector<CellID> neighbourIDs;
    std::vector<G4ThreeVector> cellPositions;
    std::vector<DDSegmentation::Vector3D> segmentationPositions;
    std::vector<G4double> responses;

    double lightResponse(double distance) const {
      if (distance < x0) {
        return slope * distance + intersect;
      }
      return norm * std::exp(-distance / AttLength);
    }
  };

  using GrainitaCaloSDAction = Geant4SensitiveAction<GrainitaCaloSDData>;

} // namespace sim
} // namespace dd4hep

#endif
