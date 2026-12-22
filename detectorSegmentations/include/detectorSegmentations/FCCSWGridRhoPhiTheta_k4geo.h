#ifndef DETECTORSEGMENTATIONS_GRIDRHOPHITHETA_K4GEO_H
#define DETECTORSEGMENTATIONS_GRIDRHOPHITHETA_K4GEO_H

// FCCSW
#include "detectorSegmentations/FCCSWGridPhiTheta_k4geo.h"

/** FCCSWGridRhoPhiTheta_k4geo Detector/detectorSegmentations/detectorSegmentations/FCCSWGridRhoPhiTheta_k4geo.h
 * FCCSWGridRhoPhiTheta_k4geo.h
 *
 *  Segmentation in rho, theta and phi.
 *  Based on FCCSWGridPhiTheta_k4geo, addition of Rho segmentation
 *
 */

namespace dd4hep {
namespace DDSegmentation {
  class FCCSWGridRhoPhiTheta_k4geo : public FCCSWGridPhiTheta_k4geo {
  public:
    /// default constructor using an arbitrary type
    FCCSWGridRhoPhiTheta_k4geo(const std::string& aCellEncoding);
    /// Default constructor used by derived classes passing an existing decoder
    FCCSWGridRhoPhiTheta_k4geo(const BitFieldCoder* decoder);

    /// destructor
    virtual ~FCCSWGridRhoPhiTheta_k4geo() = default;

    /**  Determine the global position based on the cell ID.
     *   The distance to the origin is offset_R / sin(theta) plus the centre of the cell's rho bin.
     *   @param[in] aCellId ID of a cell.
     *   return Position of the cell centre.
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

    /** Add the face-sharing neighbours in rho, phi and theta.
     *  Equivalent to neighboursInWindow(cellID, neighbours, 1, 1, 1).
     */
    virtual void neighbours(const CellID& cellID, std::set<CellID>& neighbours) const override;

    /** Add the cells within a diamond-shaped window around cellID, i.e. bin
     *  offsets satisfying |dPhi|/rPhi + |dTheta|/rTheta + |dRho|/rRho <= 1
     *  (an axis with radius 0 is not varied).  With (1, 1, 1) this gives the
     *  face-sharing neighbours.  Phi neighbours wrap around at 2 pi; rho and
     *  theta do not.  The cell itself is never added.
     */
    void neighboursInWindow(const CellID& cellID, std::set<CellID>& neighbours, int rPhi, int rTheta, int rRho) const;
    /** Same window, returned in a vector (cleared first) in ascending cellID order, i.e. the
     *  order of the std::set version, without allocating per neighbour.
     */
    void neighboursInWindow(const CellID& cellID, std::vector<CellID>& window, int rPhi, int rTheta, int rRho) const;

    /** Positions of several cells (cleared first, same order), identical to calling position() for each.
     *  Cells sharing a theta or phi bin, as in a neighbour window, share the trigonometry: the sines and
     *  cosines of up to positionsCacheSize distinct theta and phi bins are kept per call.  Bins beyond
     *  that are recomputed for every cell (still exact, only slower).  A diamond window of radius N spans
     *  at most 2N+1 bins per axis, so windows up to N = 7 are fully cached.
     */
    void positions(const std::vector<CellID>& cellIDs, std::vector<Vector3D>& cellPositions) const;
    /// Number of distinct theta (and phi) bins whose trigonometry positions() keeps per call.
    static constexpr std::size_t positionsCacheSize = 16;

    /// First/last theta bin inside the physical coverage [min_theta, max_theta] (and the theta field range).
    int firstThetaBin() const;
    int lastThetaBin() const;

    /**  Find neighbours of the cell.
     *   Definition of neighbours is explained on slide 9:
     * https://indico.cern.ch/event/1475808/contributions/6219554/attachments/2966253/5218774/FCC_FullSim_HCal_slides.pdf
     *   @param[in] cID ID of a cell.
     *   @param[in] aDiagonal if true, will include neighbours from diagonal positions in the next and previous layers.
     *   return vector of neighbour cellIDs.
     */
    // std::vector<uint64_t> neighbours(const CellID cID, bool aDiagonal) const;

    /**  Find neighbours of the cell.
     *   Implement the signature from the Segmentation base class.
     */
    // virtual void neighbours(const CellID& cellID, std::set<CellID>& neighbours) const override;

  protected:
    /// Get rho from cellID
    double rho(const CellID cID) const;
    /// Get rho from cellID, given sin(theta) of the cell
    double rho(const CellID cID, double sinTheta) const;

  private:
    /// Clear all CellID fields except system, phi, theta and rho when enabled.
    void clearExtraFields(CellID& cellID) const;
    /// Map a phi bin onto the range [firstPhiBin, firstPhiBin + phiBins() - 1] used for all phi IDs.
    int wrapPhiBin(int bin) const;

    /// the grid size in rho
    double m_grid_rho;
    std::vector<double> m_rhoBins;
    /// number of bins for a uniform rho grid (0 keeps the legacy field-range fallback)
    int m_rhoBinCount;

    /// physical theta coverage of the segmented detector
    double m_minTheta;
    double m_maxTheta;

    /// whether placement and other non-grid CellID fields are cleared
    bool m_clearExtraFields;

    /// the coordinate offset in rho / R
    double m_offsetR; // In cylinder case: offset depends on R not rho.

    /// the field name used for rho
    std::string m_rhoID;

    /// Initialization common to all ctors.
    void commonSetup();
    /// the field index used for theta
    int m_thetaIndex = -1;
    /// the field index used for phi
    int m_phiIndex = -1;
    /// the field index used for rho
    int m_rhoIndex = -1;
  };
} // namespace DDSegmentation
} // namespace dd4hep
#endif /* DETSEGMENTATION_GRIDRHOPHITHETA_H */
