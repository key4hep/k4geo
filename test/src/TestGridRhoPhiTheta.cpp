// Test FCCSWGridRhoPhiTheta_k4geo::neighboursInWindow() and positions():
//  - the window must match a brute-force window whose phi wrapping is done geometrically (position() of the
//    unwrapped bin, then cellID() of that position), inside the detector, at the phi seam and at a theta boundary;
//  - positions() must be bit-identical to position(), also for a window larger than its trigonometry cache.

#include <DD4hep/DDTest.h>
#include <DD4hep/Detector.h>
#include <DD4hep/IDDescriptor.h>
#include <DD4hep/Readout.h>
#include <DD4hep/Segmentations.h>

#include "detectorSegmentations/FCCSWGridRhoPhiTheta_k4geo.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>

static dd4hep::DDTest test("GridRhoPhiTheta");

namespace {

using dd4hep::DDSegmentation::CellID;
using dd4hep::DDSegmentation::FCCSWGridRhoPhiTheta_k4geo;
using dd4hep::DDSegmentation::Vector3D;

/// Diamond window of radius n in phi and theta, in ascending order, with phi wrapped through the cell position.
std::vector<CellID> referenceWindow(const FCCSWGridRhoPhiTheta_k4geo& seg, const dd4hep::IDDescriptor& ids, CellID cell,
                                    int n) {
  const int phi = seg.decoder()->get(cell, seg.fieldNamePhi());
  const int theta = seg.decoder()->get(cell, seg.fieldNameTheta());
  std::vector<CellID> window;
  for (int dPhi = -n; dPhi <= n; ++dPhi) {
    for (int dTheta = std::abs(dPhi) - n; dTheta <= n - std::abs(dPhi); ++dTheta) {
      if ((dPhi == 0 && dTheta == 0) || theta + dTheta < seg.firstThetaBin() || theta + dTheta > seg.lastThetaBin())
        continue;
      const Vector3D pos = seg.position(ids.encode({{"phi", phi + dPhi}, {"theta", theta + dTheta}}));
      window.push_back(seg.cellID(pos, pos, 0));
    }
  }
  std::sort(window.begin(), window.end());
  return window;
}

void checkWindow(const FCCSWGridRhoPhiTheta_k4geo& seg, const dd4hep::IDDescriptor& ids, CellID cell, int n,
                 std::size_t expectedSize, const std::string& what) {
  std::vector<CellID> window;
  seg.neighboursInWindow(cell, window, n, n, 0);
  test(window.size(), expectedSize, what + ": number of neighbours");
  test(window == referenceWindow(seg, ids, cell, n), what + ": IDs and order match the reference");
}

} // namespace

int main(int argc, char** argv) {
  if (argc != 3)
    throw std::runtime_error("usage: TestGridRhoPhiTheta <compact file> <readout name>");

  dd4hep::Detector& lcdd = dd4hep::Detector::getInstance();
  lcdd.fromCompact(argv[1]);
  const dd4hep::Readout readout = lcdd.readout(argv[2]);
  const dd4hep::IDDescriptor ids = readout.idSpec();
  const auto* seg = dynamic_cast<const FCCSWGridRhoPhiTheta_k4geo*>(readout.segmentation().segmentation());
  if (!seg)
    throw std::runtime_error(std::string("readout ") + argv[2] + " does not use FCCSWGridRhoPhiTheta_k4geo");

  // The first phi bin is the one at -pi; the last one is its neighbour across the seam.
  const int firstPhi = static_cast<int>(std::floor(0.5 - 0.5 * seg->phiBins() - seg->offsetPhi() / seg->gridSizePhi()));
  const int lastPhi = firstPhi + seg->phiBins() - 1;
  const int midTheta = (seg->firstThetaBin() + seg->lastThetaBin()) / 2;

  // A radius-3 diamond has 2 * 3 * 3 + 2 * 3 = 24 neighbours; at a theta boundary 7 + 5 + 3 + 1 - 1 = 15 remain.
  checkWindow(*seg, ids, ids.encode({{"phi", 0}, {"theta", midTheta}}), 3, 24, "inside");
  const CellID seam = ids.encode({{"phi", firstPhi}, {"theta", midTheta}});
  checkWindow(*seg, ids, seam, 3, 24, "phi seam");
  std::vector<CellID> window;
  seg->neighboursInWindow(seam, window, 3, 3, 0);
  test(std::find(window.begin(), window.end(), ids.encode({{"phi", lastPhi}, {"theta", midTheta}})) != window.end(),
       "phi seam: the last phi bin is a neighbour of the first");
  checkWindow(*seg, ids, ids.encode({{"phi", 0}, {"theta", seg->firstThetaBin()}}), 3, 15, "theta boundary");

  // Radius 8 spans 17 theta and phi bins, more than the positionsCacheSize = 16 that positions() caches.
  std::vector<CellID> cells{ids.encode({{"phi", 0}, {"theta", midTheta}})};
  seg->neighboursInWindow(cells.front(), window, 8, 8, 0);
  cells.insert(cells.end(), window.begin(), window.end());
  std::vector<Vector3D> batch;
  seg->positions(cells, batch);
  bool same = batch.size() == cells.size();
  for (std::size_t i = 0; same && i < cells.size(); ++i) {
    const Vector3D single = seg->position(cells[i]);
    same = batch[i].X == single.X && batch[i].Y == single.Y && batch[i].Z == single.Z;
  }
  test(same, "positions() is identical to position() for a window larger than the cache");

  return 0;
}
