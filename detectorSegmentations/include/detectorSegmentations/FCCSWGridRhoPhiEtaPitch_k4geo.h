#ifndef DETECTORSEGMENTATIONS_GRIDRHOPHIETAPITCH_K4GEO_H
#define DETECTORSEGMENTATIONS_GRIDRHOPHIETAPITCH_K4GEO_H

#include "DDSegmentation/Segmentation.h"

#include <set>
#include <vector>

/** FCCSWGridRhoPhiEtaPitch_k4geo
 *
 *  IP-pointing segmentation in rho, phi and eta, with the same transverse cell size (pitch) everywhere on the
 *  detector front face.  The front face is a cylinder R = offset_R (barrel) or the planes |z| = offset_Z (endcap).
 *
 *  Polar grid: uniform bins of size pitch / offset in
 *    barrel: eta = asinh(z / R), the pseudorapidity
 *    endcap: eta = sign(z) * asinh(R / |z|), the equivalent coordinate for a plane (NOT the pseudorapidity)
 *  In both cases the front face is at rho = offset * cosh(eta).  The theta field holds the signed eta bin.
 *
 *  Azimuthal grid: 2 pi R_front / pitch bins, rounded, with R_front the radius of the eta ring at the front face.
 *
 *  Longitudinal grid: rho_bins are the bin edges in depth behind the front face, along the ray from the IP.
 *
 *  With clear_extra_fields (default), all cellID fields other than system, phi, theta and rho are set to 0.
 */

namespace dd4hep {
namespace DDSegmentation {
  class FCCSWGridRhoPhiEtaPitch_k4geo : public Segmentation {
  public:
    FCCSWGridRhoPhiEtaPitch_k4geo(const BitFieldCoder* decoder);
    virtual ~FCCSWGridRhoPhiEtaPitch_k4geo() = default;

    /// Global position of the cell centre.
    virtual Vector3D position(const CellID& aCellID) const override;
    /// Cell ID from the global position (the local position is not used).
    virtual CellID cellID(const Vector3D& aLocalPosition, const Vector3D& aGlobalPosition,
                          const VolumeID& aVolumeID) const override;
    /// Add the face-sharing neighbours in rho, phi and eta.
    virtual void neighbours(const CellID& cellID, std::set<CellID>& neighbours) const override;
    /// Add the cells of the same rho bin with |dPhi| + |dEta| <= radius (in bins), without the cell itself.
    void neighboursInWindow(const CellID& cellID, std::set<CellID>& neighbours, int radius) const;

    /// Whether the front face is a plane |z| = offset_Z (endcap) instead of a cylinder R = offset_R (barrel).
    inline bool isEndcap() const { return m_offsetZ > 0.; }
    /// Radius (barrel) or |z| (endcap) of the front face.
    inline double frontOffset() const { return isEndcap() ? m_offsetZ : m_offsetR; }
    /// Bin size in eta.
    inline double gridSizeEta() const { return m_pitch / frontOffset(); }
    /// Bin size in phi in the ring of the given eta bin.
    double gridSizePhiInEtaBin(int etaBin) const;
    /// Edges of the rho bins, as depth behind the front face.
    inline const std::vector<double>& rhoBins() const { return m_rhoBins; }

  private:
    double etaFromRZ(double r, double z) const;
    int phiBinsInEtaBin(int etaBin) const;
    /// Whether an eta bin overlaps with [min_theta, max_theta] (both sides in the endcap).
    bool etaBinInCoverage(int etaBin) const;
    /// Clear all cellID fields except system, phi, theta and rho when enabled.
    void clearExtraFields(CellID& cellID) const;

    /// transverse cell size at the front face
    double m_pitch;
    /// radius of the front face (barrel)
    double m_offsetR;
    /// |z| of the front face (endcap)
    double m_offsetZ;
    /// edges of the rho bins
    std::vector<double> m_rhoBins;
    /// theta coverage of the detector (endcap: of the +z side), limits the neighbours
    double m_minTheta;
    double m_maxTheta;
    /// whether placement and other non-grid cellID fields are cleared
    bool m_clearExtraFields;

    /// the field indices
    int m_phiIndex = -1;
    int m_thetaIndex = -1;
    int m_rhoIndex = -1;
  };
} // namespace DDSegmentation
} // namespace dd4hep
#endif /* DETECTORSEGMENTATIONS_GRIDRHOPHIETAPITCH_K4GEO_H */
