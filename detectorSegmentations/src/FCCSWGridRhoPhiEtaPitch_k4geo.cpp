#include "detectorSegmentations/FCCSWGridRhoPhiEtaPitch_k4geo.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>

namespace {
/// Map a phi bin onto the range starting at the bin of phi = -pi.
int wrapPhiBin(int bin, int nPhi) {
  const int first = -(nPhi / 2);
  return first + ((bin - first) % nPhi + nPhi) % nPhi;
}
} // namespace

namespace dd4hep {
namespace DDSegmentation {

  FCCSWGridRhoPhiEtaPitch_k4geo::FCCSWGridRhoPhiEtaPitch_k4geo(const BitFieldCoder* decoder) : Segmentation(decoder) {
    _type = "FCCSWGridRhoPhiEtaPitch_k4geo";
    _description = "Rho-phi-eta segmentation in the global coordinates, with a constant pitch at the front face";

    registerParameter("pitch", "Transverse cell size at the front face, perpendicular to the ray from the IP", m_pitch,
                      0., SegmentationParameter::LengthUnit);
    registerParameter("rho_bins", "Edges of the rho bins, as depth behind the front face along the ray from the IP",
                      m_rhoBins, std::vector<double>{}, SegmentationParameter::NoUnit);
    registerParameter("offset_R", "Barrel: radius of the front face", m_offsetR, 0., SegmentationParameter::LengthUnit,
                      true);
    registerParameter("offset_Z", "Endcap: |z| of the front face", m_offsetZ, 0., SegmentationParameter::LengthUnit,
                      true);
    registerParameter("min_theta", "Minimum theta of the detector (endcap: of the +z side)", m_minTheta, 0.,
                      SegmentationParameter::AngleUnit);
    registerParameter("max_theta", "Maximum theta of the detector (endcap: of the +z side)", m_maxTheta, 0.,
                      SegmentationParameter::AngleUnit);
    registerParameter("clear_extra_fields", "Clear cellID fields other than system, phi, theta and rho",
                      m_clearExtraFields, true, SegmentationParameter::NoUnit, true);

    m_phiIndex = decoder->index("phi");
    m_thetaIndex = decoder->index("theta");
    m_rhoIndex = decoder->index("rho");
  }

  Vector3D FCCSWGridRhoPhiEtaPitch_k4geo::position(const CellID& cID) const {
    const int etaBin = decoder()->get(cID, m_thetaIndex);
    const int rhoBin = decoder()->get(cID, m_rhoIndex);
    const double eta = binToPosition(etaBin, gridSizeEta());
    const double phi = binToPosition(decoder()->get(cID, m_phiIndex), gridSizePhiInEtaBin(etaBin));
    // barrel: cot(theta) = sinh(eta); endcap: |tan(theta)| = sinh(|eta|), on the side given by the sign of eta
    const double theta =
        isEndcap() ? std::atan2(std::sinh(std::fabs(eta)), std::copysign(1., eta)) : std::atan2(1., std::sinh(eta));
    const double rho = frontOffset() * std::cosh(eta) + 0.5 * (m_rhoBins.at(rhoBin) + m_rhoBins.at(rhoBin + 1));
    const double r = rho * std::sin(theta);
    return Vector3D(r * std::cos(phi), r * std::sin(phi), rho * std::cos(theta));
  }

  CellID FCCSWGridRhoPhiEtaPitch_k4geo::cellID(const Vector3D& /* localPosition */, const Vector3D& globalPosition,
                                               const VolumeID& vID) const {
    const double r = std::hypot(globalPosition.X, globalPosition.Y);
    const double eta = etaFromRZ(r, globalPosition.Z);
    const double phi = std::atan2(globalPosition.Y, globalPosition.X);
    const int etaBin = positionToBin(eta, gridSizeEta());
    const int phiBin = positionToBin(phi, gridSizePhiInEtaBin(etaBin));

    // Points outside the rho bins are assigned to the first or last bin.
    const double depth = std::hypot(r, globalPosition.Z) - frontOffset() * std::cosh(eta);
    const int rhoBin = std::upper_bound(m_rhoBins.begin(), m_rhoBins.end(), depth) - m_rhoBins.begin() - 1;

    CellID cID = vID;
    clearExtraFields(cID);
    decoder()->set(cID, m_thetaIndex, etaBin);
    decoder()->set(cID, m_phiIndex, wrapPhiBin(phiBin, phiBinsInEtaBin(etaBin)));
    decoder()->set(cID, m_rhoIndex, std::clamp(rhoBin, 0, static_cast<int>(m_rhoBins.size()) - 2));
    return cID;
  }

  void FCCSWGridRhoPhiEtaPitch_k4geo::neighbours(const CellID& cID, std::set<CellID>& neighbours) const {
    neighboursInWindow(cID, neighbours, 1);
    const int rhoBin = decoder()->get(cID, m_rhoIndex);
    for (const int bin : {rhoBin - 1, rhoBin + 1}) {
      if (bin < 0 || bin > static_cast<int>(m_rhoBins.size()) - 2)
        continue;
      CellID neighbour = cID;
      clearExtraFields(neighbour);
      decoder()->set(neighbour, m_rhoIndex, bin);
      neighbours.insert(neighbour);
    }
  }

  void FCCSWGridRhoPhiEtaPitch_k4geo::neighboursInWindow(const CellID& cID, std::set<CellID>& neighbours,
                                                         int radius) const {
    CellID base = cID;
    clearExtraFields(base);
    const int etaBin = decoder()->get(cID, m_thetaIndex);
    const double phi = binToPosition(decoder()->get(cID, m_phiIndex), gridSizePhiInEtaBin(etaBin));
    for (int dEta = -radius; dEta <= radius; ++dEta) {
      const int ring = etaBin + dEta;
      if (dEta != 0 && !etaBinInCoverage(ring))
        continue;
      // Endcap rings have different phi grids: count from the bin containing the phi of this cell.
      const int phiBin = positionToBin(phi, gridSizePhiInEtaBin(ring));
      const int phiRadius = radius - std::abs(dEta);
      for (int dPhi = -phiRadius; dPhi <= phiRadius; ++dPhi) {
        CellID neighbour = base;
        decoder()->set(neighbour, m_thetaIndex, ring);
        decoder()->set(neighbour, m_phiIndex, wrapPhiBin(phiBin + dPhi, phiBinsInEtaBin(ring)));
        if (neighbour != base)
          neighbours.insert(neighbour);
      }
    }
  }

  double FCCSWGridRhoPhiEtaPitch_k4geo::gridSizePhiInEtaBin(int etaBin) const {
    return 2 * M_PI / phiBinsInEtaBin(etaBin);
  }

  double FCCSWGridRhoPhiEtaPitch_k4geo::etaFromRZ(double r, double z) const {
    return isEndcap() ? std::copysign(std::asinh(r / std::fabs(z)), z) : std::asinh(z / r);
  }

  int FCCSWGridRhoPhiEtaPitch_k4geo::phiBinsInEtaBin(int etaBin) const {
    const double frontR = isEndcap() ? m_offsetZ * std::sinh(std::abs(etaBin) * gridSizeEta()) : m_offsetR;
    return std::max(1L, std::lround(2 * M_PI * frontR / m_pitch));
  }

  bool FCCSWGridRhoPhiEtaPitch_k4geo::etaBinInCoverage(int etaBin) const {
    // eta increases with theta in the endcap and decreases in the barrel
    const auto [etaMin, etaMax] = std::minmax(
        {etaFromRZ(std::sin(m_minTheta), std::cos(m_minTheta)), etaFromRZ(std::sin(m_maxTheta), std::cos(m_maxTheta))});
    const int bin = isEndcap() ? std::abs(etaBin) : etaBin;
    return (bin + 0.5) * gridSizeEta() > etaMin && (bin - 0.5) * gridSizeEta() <= etaMax;
  }

  void FCCSWGridRhoPhiEtaPitch_k4geo::clearExtraFields(CellID& cID) const {
    if (!m_clearExtraFields)
      return;
    for (const auto& field : decoder()->fields()) {
      const std::string& name = field.name();
      if (name != "system" && name != "phi" && name != "theta" && name != "rho")
        field.set(cID, 0);
    }
  }

} // namespace DDSegmentation
} // namespace dd4hep
