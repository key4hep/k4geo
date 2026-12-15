#include "detectorSegmentations/FCCSWGridRhoPhiEtaPitch_k4geo.h"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <stdexcept>

namespace dd4hep {
namespace DDSegmentation {

  /// default constructor using an encoding string
  FCCSWGridRhoPhiEtaPitch_k4geo::FCCSWGridRhoPhiEtaPitch_k4geo(const std::string& cellEncoding)
      : Segmentation(cellEncoding) {
    commonSetup();
  }

  FCCSWGridRhoPhiEtaPitch_k4geo::FCCSWGridRhoPhiEtaPitch_k4geo(const BitFieldCoder* decoder) : Segmentation(decoder) {
    commonSetup();
  }

  /// Initialization common to all ctors.
  void FCCSWGridRhoPhiEtaPitch_k4geo::commonSetup() {
    // define type and description
    _type = "FCCSWGridRhoPhiEtaPitch_k4geo";
    _description = "Rho-phi-eta segmentation in the global coordinates, with a constant pitch at the front face";

    // register all necessary parameters
    registerParameter("pitch", "Transverse cell size at the front face, perpendicular to the ray from the IP", m_pitch,
                      0., SegmentationParameter::LengthUnit);
    registerParameter("rho_bins", "Edges of the rho bins, as depth behind the front face along the ray from the IP",
                      m_rhoBins, std::vector<double>{}, SegmentationParameter::NoUnit);
    registerParameter("offset_R", "Barrel mode: radius of the front face", m_offsetR, 0.,
                      SegmentationParameter::LengthUnit, true);
    registerParameter("offset_Z", "Endcap mode: |z| of the front face", m_offsetZ, 0.,
                      SegmentationParameter::LengthUnit, true);
    registerParameter("offset_phi", "Angular offset in phi", m_offsetPhi, 0., SegmentationParameter::AngleUnit, true);
    registerParameter("min_theta", "Minimum physical theta (endcap: of the +z side)", m_minTheta, 0.,
                      SegmentationParameter::AngleUnit, true);
    registerParameter("max_theta", "Maximum physical theta (endcap: of the +z side)", m_maxTheta, M_PI,
                      SegmentationParameter::AngleUnit, true);
    registerParameter("clear_extra_fields", "Clear CellID fields other than system, phi, eta and rho",
                      m_clearExtraFields, true, SegmentationParameter::NoUnit, true);
    registerIdentifier("identifier_phi", "Cell ID identifier for phi", m_phiID, "phi");
    registerIdentifier("identifier_eta", "Cell ID identifier for eta", m_etaID, "eta");
    registerIdentifier("identifier_rho", "Cell ID identifier for rho", m_rhoID, "rho");

    m_phiIndex = decoder()->index(m_phiID);
    m_etaIndex = decoder()->index(m_etaID);
    m_rhoIndex = decoder()->index(m_rhoID);
  }

  double FCCSWGridRhoPhiEtaPitch_k4geo::frontOffset() const {
    if (!(m_pitch > 0.) || (m_offsetR > 0.) == (m_offsetZ > 0.) || m_rhoBins.size() < 2)
      throw std::runtime_error("FCCSWGridRhoPhiEtaPitch_k4geo: need pitch > 0, exactly one of offset_R (barrel) and "
                               "offset_Z (endcap) > 0, and at least 2 rho_bins edges");
    return isEndcap() ? m_offsetZ : m_offsetR;
  }

  double FCCSWGridRhoPhiEtaPitch_k4geo::etaFromRZ(double r, double z) const {
    return isEndcap() ? std::copysign(std::asinh(r / std::fabs(z)), z) : std::asinh(z / r);
  }

  double FCCSWGridRhoPhiEtaPitch_k4geo::thetaFromEta(double eta) const {
    // barrel: cot(theta) = sinh(eta); endcap: |tan(theta)| = sinh(|eta|), on the side given by the sign of eta
    return isEndcap() ? std::atan2(std::sinh(std::fabs(eta)), std::copysign(1., eta)) : std::atan2(1., std::sinh(eta));
  }

  /// determine the position based on the cell ID
  Vector3D FCCSWGridRhoPhiEtaPitch_k4geo::position(const CellID& cID) const {
    const double cellRho = rho(cID), cellTheta = theta(cID), cellPhi = phi(cID);
    const double r = cellRho * std::sin(cellTheta);
    return Vector3D(r * std::cos(cellPhi), r * std::sin(cellPhi), cellRho * std::cos(cellTheta));
  }

  /// determine the cell ID based on the position
  CellID FCCSWGridRhoPhiEtaPitch_k4geo::cellID(const Vector3D& /* localPosition */, const Vector3D& globalPosition,
                                               const VolumeID& vID) const {
    CellID cID = vID;
    const double r = std::hypot(globalPosition.X, globalPosition.Y);
    const double pointEta = etaFromRZ(r, globalPosition.Z);
    const double pointPhi = std::atan2(globalPosition.Y, globalPosition.X);

    // The phi grid depends on the eta ring, hence eta is binned first.
    const int etaBin = positionToBin(pointEta, gridSizeEta());
    const int nPhi = phiBinsInEtaBin(etaBin);
    decoder()->set(cID, m_etaIndex, etaBin);
    decoder()->set(cID, m_phiIndex,
                   wrapPhiBin(positionToBin(pointPhi, 2 * M_PI / static_cast<double>(nPhi), m_offsetPhi), nPhi));

    // Depth behind the front face. Points outside the rho bins are assigned to the first or last bin.
    const double depth = std::hypot(r, globalPosition.Z) - frontOffset() * std::cosh(pointEta);
    const auto edge = std::upper_bound(m_rhoBins.begin(), m_rhoBins.end(), depth);
    const int rhoBin = static_cast<int>(edge - m_rhoBins.begin()) - 1;
    decoder()->set(cID, m_rhoIndex, std::clamp(rhoBin, 0, static_cast<int>(m_rhoBins.size()) - 2));

    clearExtraFields(cID);
    return cID;
  }

  std::vector<double> FCCSWGridRhoPhiEtaPitch_k4geo::cellDimensions(const CellID& cID) const {
    const int etaBin = static_cast<int>(decoder()->get(cID, m_etaIndex));
    const double cellRho = rho(cID);
    // dTheta = dEta / cosh(eta) in both modes
    return {cellRho * gridSizeEta() / std::cosh(eta(cID)),
            cellRho * std::sin(theta(cID)) * gridSizePhiInEtaBin(etaBin)};
  }

  double FCCSWGridRhoPhiEtaPitch_k4geo::eta(const CellID& cID) const {
    return binToPosition(decoder()->get(cID, m_etaIndex), gridSizeEta());
  }

  double FCCSWGridRhoPhiEtaPitch_k4geo::theta(const CellID& cID) const { return thetaFromEta(eta(cID)); }

  double FCCSWGridRhoPhiEtaPitch_k4geo::phi(const CellID& cID) const {
    const int etaBin = static_cast<int>(decoder()->get(cID, m_etaIndex));
    return binToPosition(decoder()->get(cID, m_phiIndex), gridSizePhiInEtaBin(etaBin), m_offsetPhi);
  }

  double FCCSWGridRhoPhiEtaPitch_k4geo::rho(const CellID& cID) const {
    const double front = frontOffset() * std::cosh(eta(cID));
    const std::size_t rhoBin = static_cast<std::size_t>(decoder()->get(cID, m_rhoIndex));
    return front + 0.5 * (m_rhoBins.at(rhoBin) + m_rhoBins.at(rhoBin + 1));
  }

  int FCCSWGridRhoPhiEtaPitch_k4geo::phiBinsInEtaBin(int etaBin) const {
    // Radius of the ring at the front face
    const double frontR = isEndcap() ? m_offsetZ * std::sinh(std::abs(etaBin) * gridSizeEta()) : m_offsetR;
    return static_cast<int>(std::max(1L, std::lround(2 * M_PI * frontR / m_pitch)));
  }

  double FCCSWGridRhoPhiEtaPitch_k4geo::gridSizePhiInEtaBin(int etaBin) const {
    return 2 * M_PI / static_cast<double>(phiBinsInEtaBin(etaBin));
  }

  std::pair<int, int> FCCSWGridRhoPhiEtaPitch_k4geo::etaBinCoverage() const {
    const auto& etaField = (*decoder())[m_etaIndex];
    const double cellSize = gridSizeEta();
    // Clamp before the conversion to a bin: eta is infinite at theta = 0 in the barrel.
    auto boundaryBin = [&](double boundaryEta) {
      return positionToBin(std::clamp(boundaryEta, etaField.minValue() * cellSize, etaField.maxValue() * cellSize),
                           cellSize);
    };
    if (isEndcap()) // eta increases with theta; same coverage in |eta| on both sides
      return {boundaryBin(std::asinh(std::tan(m_minTheta))),
              boundaryBin(std::asinh(std::tan(std::min(m_maxTheta, M_PI / 2.))))};
    // eta decreases with theta
    return {boundaryBin(std::asinh(std::cos(m_maxTheta) / std::sin(m_maxTheta))),
            boundaryBin(std::asinh(std::cos(m_minTheta) / std::sin(m_minTheta)))};
  }

  bool FCCSWGridRhoPhiEtaPitch_k4geo::etaBinInCoverage(int etaBin) const {
    const auto& etaField = (*decoder())[m_etaIndex];
    if (etaBin < etaField.minValue() || etaBin > etaField.maxValue())
      return false;
    const auto [first, last] = etaBinCoverage();
    const int bin = isEndcap() ? std::abs(etaBin) : etaBin;
    return bin >= first && bin <= last;
  }

  int FCCSWGridRhoPhiEtaPitch_k4geo::wrapPhiBin(int bin, int nPhi) const {
    // atan2() gives phi in [-pi, pi], hence phi bins are generally signed.  The first bin is
    // positionToBin(-pi), written as floor(0.5 - n/2 - offset/size) so that it is exact for zero offset.
    const double gridSize = 2 * M_PI / static_cast<double>(nPhi);
    const int firstPhiBin = static_cast<int>(std::floor(0.5 - 0.5 * nPhi - m_offsetPhi / gridSize));
    return firstPhiBin + ((bin - firstPhiBin) % nPhi + nPhi) % nPhi;
  }

  void FCCSWGridRhoPhiEtaPitch_k4geo::clearExtraFields(CellID& cID) const {
    if (!m_clearExtraFields)
      return;

    for (const auto& field : decoder()->fields()) {
      const std::string& name = field.name();
      if (name == "system" || name == m_phiID || name == m_etaID || name == m_rhoID)
        continue;
      field.set(cID, 0);
    }
  }

  // overrides the DDSegmentation::Segmentation::neighbours method
  void FCCSWGridRhoPhiEtaPitch_k4geo::neighbours(const CellID& cID, std::set<CellID>& neighbours) const {
    neighboursInWindow(cID, neighbours, 1, 1, 1);
  }

  void FCCSWGridRhoPhiEtaPitch_k4geo::neighboursInWindow(const CellID& cID, std::set<CellID>& neighbours, int rPhi,
                                                         int rEta, int rRho) const {
    const int phiBin = static_cast<int>(decoder()->get(cID, m_phiIndex));
    const int etaBin = static_cast<int>(decoder()->get(cID, m_etaIndex));
    const int rhoBin = static_cast<int>(decoder()->get(cID, m_rhoIndex));
    // Clean the module and sector ID, so the neighbour finding only work by comparing the eta/phi/rho IDs.
    CellID base = cID;
    clearExtraFields(base);

    // Allowed (offset, bin) pairs along eta and rho, including the cell's own bin.
    // Phi candidates depend on the eta ring and are built in the loop below.
    std::vector<std::pair<int, int>> etaCandidates{{0, etaBin}}, rhoCandidates{{0, rhoBin}};

    for (int d = 1; d <= rEta; ++d) {
      for (const int offset : {-d, d}) {
        if (etaBinInCoverage(etaBin + offset))
          etaCandidates.push_back({offset, etaBin + offset});
      }
    }

    const int maxRhoBin = static_cast<int>(m_rhoBins.size()) - 2;
    for (int d = 1; d <= rRho; ++d) {
      for (const int offset : {-d, d}) {
        if (rhoBin + offset >= 0 && rhoBin + offset <= maxRhoBin)
          rhoCandidates.push_back({offset, rhoBin + offset});
      }
    }

    // Diamond (L1) window: |dPhi|/rPhi + |dEta|/rEta + |dRho|/rRho <= 1, evaluated in integers.
    // An axis with radius 0 only has offset 0, so its weight value is irrelevant.
    const long wPhi = std::max(rPhi, 1), wEta = std::max(rEta, 1), wRho = std::max(rRho, 1);
    // Endcap rings have different phi grids: in another ring, the phi offsets are counted from the bin
    // containing the phi of this cell's centre.  Rings with the same grid use phiBin directly.
    const int nPhi = phiBinsInEtaBin(etaBin);
    const double phiCentre = phi(cID);
    for (const auto& [dEta, e] : etaCandidates) {
      const int nPhiRing = phiBinsInEtaBin(e);
      const int phiBinRing =
          (nPhiRing == nPhi)
              ? phiBin
              : wrapPhiBin(positionToBin(phiCentre, 2 * M_PI / static_cast<double>(nPhiRing), m_offsetPhi), nPhiRing);
      std::vector<std::pair<int, int>> phiCandidates{{0, phiBinRing}};
      if (nPhiRing > 1) {
        for (int d = 1; d <= rPhi; ++d) {
          phiCandidates.push_back({-d, wrapPhiBin(phiBinRing - d, nPhiRing)});
          phiCandidates.push_back({d, wrapPhiBin(phiBinRing + d, nPhiRing)});
        }
      }
      for (const auto& [dPhi, p] : phiCandidates) {
        for (const auto& [dRho, r] : rhoCandidates) {
          if (std::abs(dPhi) * wEta * wRho + std::abs(dEta) * wPhi * wRho + std::abs(dRho) * wPhi * wEta >
              wPhi * wEta * wRho)
            continue;
          CellID neighbour = base;
          decoder()->set(neighbour, m_phiIndex, p);
          decoder()->set(neighbour, m_etaIndex, e);
          decoder()->set(neighbour, m_rhoIndex, r);
          // A phi window wider than the full circle wraps back onto the cell itself.
          if (neighbour != base)
            neighbours.insert(neighbour);
        }
      }
    }
  }

} // namespace DDSegmentation
} // namespace dd4hep
