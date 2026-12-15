#ifndef DETECTORSEGMENTATIONS_GRIDRHOPHIETAPITCH_K4GEO_H
#define DETECTORSEGMENTATIONS_GRIDRHOPHIETAPITCH_K4GEO_H

#include "DDSegmentation/Segmentation.h"

#include <set>
#include <string>
#include <utility>
#include <vector>

/** FCCSWGridRhoPhiEtaPitch_k4geo Detector/detectorSegmentations/detectorSegmentations/FCCSWGridRhoPhiEtaPitch_k4geo.h
 * FCCSWGridRhoPhiEtaPitch_k4geo.h
 *
 *  IP-pointing segmentation in rho, phi and eta, with the same transverse cell size (pitch) everywhere on the
 *  detector front face.  The pitch is measured perpendicular to the ray from the IP.
 *
 *  Front face, with rho the distance from the IP:
 *    barrel (offset_R > 0): cylinder R = offset_R,   rho = offset_R / sin(theta)
 *    endcap (offset_Z > 0): planes |z| = offset_Z,   rho = offset_Z / |cos(theta)|
 *
 *  Polar grid: a cell of constant width needs dTheta = pitch / rho(theta), i.e. uniform bins of size pitch / offset in
 *    barrel: eta = asinh(z / R), the pseudorapidity
 *    endcap: eta = sign(z) * asinh(R / |z|), the equivalent coordinate for a plane (NOT the pseudorapidity)
 *  In both cases rho = offset * cosh(eta).  Bin 0 is centred at eta = 0; the eta field must be signed.
 *
 *  Azimuthal grid: number of phi bins = round(2 pi R_front / pitch), with R_front = offset_R in the barrel and
 *  offset_Z * |tan(theta)| at the centre of the eta ring in the endcap.
 *
 *  Longitudinal grid: rho_bins are the bin edges in depth behind the front face, along the ray from the IP.
 */

namespace dd4hep {
namespace DDSegmentation {
  class FCCSWGridRhoPhiEtaPitch_k4geo : public Segmentation {
  public:
    /// default constructor using an arbitrary type
    FCCSWGridRhoPhiEtaPitch_k4geo(const std::string& aCellEncoding);
    /// Default constructor used by derived classes passing an existing decoder
    FCCSWGridRhoPhiEtaPitch_k4geo(const BitFieldCoder* decoder);

    /// destructor
    virtual ~FCCSWGridRhoPhiEtaPitch_k4geo() = default;

    /**  Determine the global position of the cell centre based on the cell ID.
     *   @param[in] aCellId ID of a cell.
     *   return Position in the global coordinates.
     */
    virtual Vector3D position(const CellID& aCellID) const override;
    /**  Determine the cell ID based on the position.
     *   @param[in] aLocalPosition (not used).
     *   @param[in] aGlobalPosition position in the global coordinates.
     *   @param[in] aVolumeId ID of a volume.
     *   return Cell ID.
     */
    virtual CellID cellID(const Vector3D& aLocalPosition, const Vector3D& aGlobalPosition,
                          const VolumeID& aVolumeID) const override;
    /**  Transverse cell dimensions (lengths) at the cell centre, perpendicular to the ray from the IP.
     *   return (size along theta, size along phi), the order of cellSize0 / cellSize1 in LayeredCalorimeterData.
     */
    virtual std::vector<double> cellDimensions(const CellID& aCellID) const override;

    /** Add the face-sharing neighbours in rho, phi and eta.
     *  Equivalent to neighboursInWindow(cellID, neighbours, 1, 1, 1).
     */
    virtual void neighbours(const CellID& cellID, std::set<CellID>& neighbours) const override;
    /** Add the cells within a diamond-shaped window around cellID, i.e. bin
     *  offsets satisfying |dPhi|/rPhi + |dEta|/rEta + |dRho|/rRho <= 1
     *  (an axis with radius 0 is not varied).  With (1, 1, 1) this gives the
     *  face-sharing neighbours.  Phi neighbours wrap around at 2 pi; rho and
     *  eta do not.  The cell itself is never added.
     */
    void neighboursInWindow(const CellID& cellID, std::set<CellID>& neighbours, int rPhi, int rEta, int rRho) const;

    /// Centre of the cell in the polar grid coordinate (pseudorapidity only in the barrel, see above).
    double eta(const CellID& aCellID) const;
    /// Polar angle of the cell centre.
    double theta(const CellID& aCellID) const;
    /// Azimuthal angle of the cell centre.
    double phi(const CellID& aCellID) const;
    /// Distance from the IP to the cell centre.
    double rho(const CellID& aCellID) const;

    /// Whether the front face is a plane |z| = offset_Z (endcap) instead of a cylinder R = offset_R (barrel).
    inline bool isEndcap() const { return m_offsetZ > 0.; }
    /// Transverse cell size at the front face.
    inline double pitch() const { return m_pitch; }
    /// Radius (barrel) or |z| (endcap) of the front face. Throws if the parameters are not valid.
    double frontOffset() const;
    /// Bin size of the polar grid coordinate.
    inline double gridSizeEta() const { return m_pitch / frontOffset(); }
    /// Number of phi bins in the ring of the given eta bin.
    int phiBinsInEtaBin(int etaBin) const;
    /// Phi cell size (angle) in the ring of the given eta bin.
    double gridSizePhiInEtaBin(int etaBin) const;
    /// Whether an eta bin is inside the physical coverage (both sides in the endcap) and the eta field range.
    bool etaBinInCoverage(int etaBin) const;

    /// Edges of the rho bins, as depth behind the front face.
    inline const std::vector<double>& rhoBins() const { return m_rhoBins; }
    /// Azimuthal angle of the centre of phi bin 0, the same in every ring.
    inline double offsetPhi() const { return m_offsetPhi; }

    /// Field names
    inline const std::string& fieldNamePhi() const { return m_phiID; }
    inline const std::string& fieldNameEta() const { return m_etaID; }
    inline const std::string& fieldNameRho() const { return m_rhoID; }

  private:
    /// Initialization common to all ctors.
    void commonSetup();
    /// Polar grid coordinate of a point at the radius r and z.
    double etaFromRZ(double r, double z) const;
    /// Polar angle for a value of the polar grid coordinate.
    double thetaFromEta(double eta) const;
    /// First and last eta bin of the physical coverage: signed bins in the barrel, |bin| in the endcap.
    std::pair<int, int> etaBinCoverage() const;
    /// Map a phi bin onto the range [firstPhiBin, firstPhiBin + nPhi - 1] of a ring with nPhi phi bins.
    int wrapPhiBin(int bin, int nPhi) const;
    /// Clear all CellID fields except system, phi, eta and rho when enabled.
    void clearExtraFields(CellID& cellID) const;

    /// transverse cell size at the front face
    double m_pitch;
    /// barrel mode (> 0): radius of the front face
    double m_offsetR;
    /// endcap mode (> 0): |z| of the front face
    double m_offsetZ;
    /// the coordinate offset in phi
    double m_offsetPhi;
    /// edges of the rho bins
    std::vector<double> m_rhoBins;
    /// physical theta coverage of the segmented detector (endcap: of the +z side)
    double m_minTheta;
    double m_maxTheta;
    /// whether placement and other non-grid CellID fields are cleared
    bool m_clearExtraFields;

    /// the field names
    std::string m_phiID;
    std::string m_etaID;
    std::string m_rhoID;
    /// the field indices
    int m_phiIndex = -1;
    int m_etaIndex = -1;
    int m_rhoIndex = -1;
  };
} // namespace DDSegmentation
} // namespace dd4hep
#endif /* DETECTORSEGMENTATIONS_GRIDRHOPHIETAPITCH_K4GEO_H */
