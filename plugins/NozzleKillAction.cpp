//==========================================================================
//  NozzleKillAction
//--------------------------------------------------------------------------
//  Geant4 stepping action that stops tracking particles deep inside the
//  forward nozzles of Muon Collider detectors.
//
//  Motivation
//  ----------
//  Muon Collider detector simulations of forward going particles hitting the
//  nozzles are expensive, and the part of the shower developing deep inside
//  the nozzle produces no useful information.
//
//  Kill region
//  -----------
//  Two cones with their tips on the beam axis at z = +TipZ and z = -TipZ,
//  each opening away from the interaction point with half-angle OpeningAngle
//  (measured from the beam axis), and ending at the end of the nozzle on
//  that side, zEnd.  A track whose post-step point satisfies
//
//      TipZ < |z| < zEnd   and   r < (|z| - TipZ) * tan(OpeningAngle)
//
//  is stopped, whatever it is and whatever material it is in (bore, tungsten,
//  borated polyethylene).  Nothing is killed beyond the end of the nozzle.
//
//  Nozzle geometry
//  ---------------
//  At the beginning of each run the action collects the volumes of the
//  Geant4 region NozzleRegion (the MuColl compact files put every nozzle
//  piece in "NozzleRegion"), and builds the outer radius of the nozzle as a
//  function of |z| on each side.  zEnd is the largest |z| of those volumes.
//  Every volume in the region must be a polycone coaxial with the beam axis,
//  otherwise the run stops with an error.
//
//  Clearance check: the action computes the widest opening angle for which
//  the cones stay at least NozzleMargin inside the nozzle outer radius
//  everywhere between TipZ and zEnd.  If OpeningAngle is wider, it is
//  reduced to that limit and a warning is printed.  The nozzle must cover
//  every |z| between TipZ and zEnd: a gap, where the cones would kill tracks
//  outside the nozzle, stops the run with an error.  Set NozzleMargin < 0 to
//  skip the check (the cones are still capped at zEnd).
//
//  Configuration (from the ddsim steering file, using g4units):
//      SIM.action.step = ("NozzleKillAction", {
//          "TipZ":        200 * cm,        # cone tips at +-TipZ
//          "OpeningAngle": 5 * deg,         # cone half-angle from the beam axis
//          "NozzleMargin": 5 * cm,          # min. distance to the nozzle outer radius
//          "NozzleRegion": "NozzleRegion",  # region holding the nozzle volumes
//      })
//
//  Values are in Geant4 internal units (mm, rad).  The properties are read
//  and validated at the beginning of each run, after the steering file has
//  been applied.  The action only ever kills tracks; it never creates hits.
//==========================================================================

#include "DD4hep/DD4hepUnits.h"
#include "DD4hep/DetElement.h"
#include "DD4hep/Detector.h"
#include "DD4hep/InstanceCount.h"
#include "DD4hep/Printout.h"
#include "DD4hep/Volumes.h"
#include "DDG4/Geant4Context.h"
#include "DDG4/Geant4RunAction.h"
#include "DDG4/Geant4SteppingAction.h"

#include "CLHEP/Units/SystemOfUnits.h"
#include "G4ParticleDefinition.hh"
#include "G4Run.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4ThreeVector.hh"
#include "G4Track.hh"
#include "G4TrackStatus.hh"

#include "TGeoMatrix.h"
#include "TGeoPcon.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <limits>
#include <string>
#include <utility>
#include <vector>

class G4SteppingManager;

namespace dd4hep {
namespace sim {

  /// Stepping action stopping tracks deep inside the forward nozzles
  //
  // Units: dd4hep::cm (TGeo, = 1) and CLHEP::cm (Geant4, = 10) are both visible
  // in this namespace, so every unit below is written with its namespace.
  class NozzleKillAction : public Geant4SteppingAction {
  public:
    /// Standard constructor
    NozzleKillAction(Geant4Context* ctxt, const std::string& nam) : Geant4SteppingAction(ctxt, nam) {
      declareProperty("TipZ", m_tipZ);
      declareProperty("OpeningAngle", m_openingAngle);
      declareProperty("NozzleMargin", m_nozzleMargin);
      declareProperty("NozzleRegion", m_nozzleRegion);
      // Property values are only final once the steering file has been
      // applied, so derived quantities are computed at begin of run.
      context()->runAction().callAtBegin(this, &NozzleKillAction::beginRun);
      InstanceCount::increment(this);
    }

    /// Destructor: report what the action did.  Each worker thread has its own
    /// instance (ddsim creates the user actions per worker), so in multi-threaded
    /// runs this prints once per thread with that thread's counts.
    virtual ~NozzleKillAction() {
      if (m_nCalls)
        info("NozzleKill: %llu steps, killed gamma=%llu e+-=%llu mu+-=%llu neutron=%llu other=%llu", m_nCalls, m_nGamma,
             m_nElectron, m_nMuon, m_nNeutron, m_nOther);
      InstanceCount::decrement(this);
    }

    /// Begin-of-run callback: validate the properties and derive the cuts.
    /// Runs after the steering-file properties have been applied.
    void beginRun(const G4Run* /* run */) {
      // Written so that NaN fails every check: a NaN would otherwise disable the cuts silently.
      if (!std::isfinite(m_tipZ) || m_tipZ <= 0.0)
        except("NozzleKill: TipZ must be finite and positive, got %.1f cm.", m_tipZ / CLHEP::cm);
      if (!std::isfinite(m_openingAngle) || m_openingAngle < 0.0 || m_openingAngle >= 90.0 * CLHEP::deg)
        except("NozzleKill: OpeningAngle must be in [0, 90) deg, got %.3f deg.", m_openingAngle / CLHEP::deg);
      if (!std::isfinite(m_nozzleMargin))
        except("NozzleKill: NozzleMargin must be finite, got %.1f cm.", m_nozzleMargin / CLHEP::cm);

      const Sides sides = collectNozzleSegments();
      for (int side : {0, 1})
        if (m_zEnd[side] <= m_tipZ)
          except("NozzleKill: TipZ = %.1f cm is beyond the %s end of the nozzle (|z| = %.1f cm).", m_tipZ / CLHEP::cm,
                 kSideName[side], m_zEnd[side] / CLHEP::cm);

      double angle = m_openingAngle;
      if (m_nozzleMargin >= 0.0) {
        const double maxAngle = maxOpeningAngle(sides);
        if (angle > maxAngle) {
          warning("NozzleKill: OpeningAngle %.2f deg brings the cone within %.1f cm of the outer "
                  "radius of %s; limited to %.2f deg",
                  angle / CLHEP::deg, m_nozzleMargin / CLHEP::cm, m_nozzleRegion.c_str(), maxAngle / CLHEP::deg);
          angle = maxAngle;
        }
      }
      m_tanAngle = std::tan(angle);

      info("NozzleKill: active - killing tracks in cones from |z| = %.1f cm "
           "with opening angle %.2f deg",
           m_tipZ / CLHEP::cm, angle / CLHEP::deg);
      info("NozzleKill: cones end with the nozzle at z = %.1f cm and z = -%.1f cm", m_zEnd[0] / CLHEP::cm,
           m_zEnd[1] / CLHEP::cm);
    }

    /// Stepping callback
    void operator()(const G4Step* step, G4SteppingManager* /* mgr */) override {
      ++m_nCalls;
      const G4ThreeVector& pos = step->GetPostStepPoint()->GetPosition();

      // Cheap test first: most steps are nowhere near the nozzle.
      const double absZ = std::fabs(pos.z());
      const double dz = absZ - m_tipZ;
      if (dz <= 0.0 || absZ >= m_zEnd[sideOf(pos.z())])
        return;

      // Inside a cone: kill whatever it is.
      const double rCone = dz * m_tanAngle;
      if (pos.perp2() >= rCone * rCone)
        return;

      G4Track* track = step->GetTrack();
      track->SetTrackStatus(fStopAndKill);
      switch (std::abs(track->GetParticleDefinition()->GetPDGEncoding())) {
      case 22:
        ++m_nGamma;
        break;
      case 11:
        ++m_nElectron;
        break;
      case 13:
        ++m_nMuon;
        break;
      case 2112:
        ++m_nNeutron;
        break;
      default:
        ++m_nOther;
      }
    }

  private:
    /// Straight piece of a nozzle outer surface, in |z| (Geant4 units, z1 < z2)
    struct Segment {
      double z1, z2, r1, r2;
    };
    /// Outer-surface segments of the nozzle volumes on each side (0: z > 0, 1: z < 0)
    using Sides = std::array<std::vector<Segment>, 2>;

    static constexpr const char* kSideName[2] = {"+z", "-z"};
    static int sideOf(double z) { return z > 0.0 ? 0 : 1; }

    /// Radius of a segment at |z| (z need not lie inside it)
    static double radiusAt(const Segment& s, double z) { return s.r1 + (s.r2 - s.r1) * (z - s.z1) / (s.z2 - s.z1); }

    /// Outer radius of the nozzle on one side, just below |z| (dir < 0) or just above it (dir > 0):
    /// the largest rmax of the pieces covering that side of z, -1 if none does.  The one-sided
    /// limits matter where the radius jumps, at the boundary between two pieces.
    static double outerRadius(const std::vector<Segment>& segs, double z, int dir) {
      double rOut = -1.0;
      for (const Segment& s : segs)
        if (dir < 0 ? (z > s.z1 && z <= s.z2) : (z >= s.z1 && z < s.z2))
          rOut = std::max(rOut, radiusAt(s, z));
      return rOut;
    }

    /// Collect the outer-surface segments of the nozzle volumes and set the nozzle end on each side
    Sides collectNozzleSegments() {
      const double toG4 = CLHEP::cm / dd4hep::cm; // TGeo length -> Geant4 length
      Detector& description = context()->detectorDescription();
      Sides sides;
      m_zEnd = {0.0, 0.0};
      int nVolumes = 0;
      for (const auto& entry : description.detectors()) {
        DetElement de(entry.second);
        if (!de.isValid() || !de.placement().isValid())
          continue;
        Volume vol = de.volume();
        Region reg = vol.region();
        if (!reg.isValid() || reg.name() != m_nozzleRegion)
          continue;
        const TGeoPcon* pcon = dynamic_cast<const TGeoPcon*>(vol.solid().ptr());
        if (!pcon)
          except("NozzleKill: %s is in region %s but is not a polycone. NozzleKillAction reads the nozzle shape "
                 "from the polycones in that region, so every volume in it must be a nozzle polycone; skipping "
                 "this one could leave part of the nozzle unchecked.",
                 de.name(), m_nozzleRegion.c_str());

        // The piece must be coaxial with the beam: its local origin lies on the world z axis
        // and its local z axis maps onto the world z axis.
        const Alignment nominal = de.nominal(); // named, so the matrix reference below outlives no temporary
        const TGeoHMatrix& m = nominal.worldTransformation();
        const double localOrigin[3] = {0.0, 0.0, 0.0}, localAxis[3] = {0.0, 0.0, 1.0};
        double worldOrigin[3], worldAxis[3];
        m.LocalToMaster(localOrigin, worldOrigin);
        m.LocalToMasterVect(localAxis, worldAxis);
        if (std::hypot(worldAxis[0], worldAxis[1]) > 1e-9 ||
            std::hypot(worldOrigin[0], worldOrigin[1]) > 1e-6 * dd4hep::mm)
          except("NozzleKill: %s is not coaxial with the beam axis; NozzleKillAction needs it to be.", de.name());
        // World z (Geant4 units) of a point on the piece's local z axis
        const auto worldZ = [&m, toG4](double localZ) {
          const double local[3] = {0.0, 0.0, localZ};
          double world[3];
          m.LocalToMaster(local, world);
          return world[2] * toG4;
        };

        ++nVolumes;
        for (int i = 0; i + 1 < pcon->GetNz(); ++i) {
          double za = worldZ(pcon->GetZ(i)), ra = pcon->GetRmax(i) * toG4;
          double zb = worldZ(pcon->GetZ(i + 1)), rb = pcon->GetRmax(i + 1) * toG4;
          if (za * zb < 0.0)
            continue; // crosses the interaction point, not a forward nozzle piece
          if (std::fabs(za) > std::fabs(zb)) {
            std::swap(za, zb);
            std::swap(ra, rb);
          }
          if (std::fabs(zb) <= std::fabs(za))
            continue; // zero length
          const int side = sideOf(za + zb);
          sides[side].push_back({std::fabs(za), std::fabs(zb), ra, rb});
          m_zEnd[side] = std::max(m_zEnd[side], std::fabs(zb));
        }
      }
      if (!nVolumes)
        except("NozzleKill: no polycone volumes found in region %s. Set NozzleRegion to the region "
               "holding the nozzle volumes.",
               m_nozzleRegion.c_str());
      return sides;
    }

    /// Widest opening angle keeping both cones NozzleMargin inside the nozzle outer radius
    //
    // The outer radius R(z) is piecewise linear: between two consecutive break points (the ends of
    // the pieces and the points where two overlapping pieces cross) it follows a single straight
    // piece.  On such an interval (R(z) - NozzleMargin) / (z - TipZ) is a ratio of two linear
    // functions, hence monotonic, so its minimum over the interval is at one of the two ends,
    // taking the radius on the interval's side of each end.  Checking those values is exact.
    double maxOpeningAngle(const Sides& sides) const {
      // Intervals shorter than this are rounding between adjacent pieces, not real gaps or sections
      const double minLength = 1.0 * CLHEP::um;
      double maxTan = std::numeric_limits<double>::max();
      double limitZ = 0.0;
      for (int side : {0, 1}) {
        const std::vector<Segment>& segs = sides[side];
        const double zEnd = m_zEnd[side];

        // Break points of R(z) in [TipZ, zEnd]
        std::vector<double> zs = {m_tipZ, zEnd};
        const auto addBreak = [&zs, zEnd, this](double z) {
          if (z > m_tipZ && z < zEnd)
            zs.push_back(z);
        };
        for (std::size_t i = 0; i < segs.size(); ++i) {
          addBreak(segs[i].z1);
          addBreak(segs[i].z2);
          for (std::size_t j = i + 1; j < segs.size(); ++j) {
            const double lo = std::max(segs[i].z1, segs[j].z1), hi = std::min(segs[i].z2, segs[j].z2);
            if (hi <= lo)
              continue;
            const double dLo = radiusAt(segs[i], lo) - radiusAt(segs[j], lo);
            const double dHi = radiusAt(segs[i], hi) - radiusAt(segs[j], hi);
            if (dLo * dHi < 0.0)
              addBreak(lo + (hi - lo) * dLo / (dLo - dHi));
          }
        }
        std::sort(zs.begin(), zs.end());

        for (std::size_t k = 0; k + 1 < zs.size(); ++k) {
          const double za = zs[k], zb = zs[k + 1];
          if (zb - za < minLength)
            continue;
          if (outerRadius(segs, 0.5 * (za + zb), +1) < 0.0)
            except("NozzleKill: no volume of %s covers %.1f cm < |z| < %.1f cm on the %s side. The cones "
                   "run from |z| = %.1f cm to the end of the nozzle (|z| = %.1f cm), so they would kill "
                   "tracks in whatever sits in that gap; NozzleKillAction cannot be used with this nozzle "
                   "geometry and TipZ.",
                   m_nozzleRegion.c_str(), za / CLHEP::cm, zb / CLHEP::cm, kSideName[side], m_tipZ / CLHEP::cm,
                   zEnd / CLHEP::cm);
          for (const auto& [z, dir] : {std::pair{za, +1}, std::pair{zb, -1}}) {
            const double rOut = outerRadius(segs, z, dir);
            const double room = rOut - m_nozzleMargin;
            if (room <= 0.0)
              except("NozzleKill: at |z| = %.1f cm the nozzle is only %.1f cm in outer radius, less than "
                     "NozzleMargin = %.1f cm. This usually means the nozzle has a gap there (e.g. a cut for "
                     "a forward detector, bridged only by a thin beam tube). The cones end at the end of the "
                     "nozzle (|z| = %.1f cm), so they would run through the gap and kill tracks in whatever "
                     "sits in it; NozzleKillAction cannot be used with this nozzle geometry.",
                     z / CLHEP::cm, rOut / CLHEP::cm, m_nozzleMargin / CLHEP::cm, zEnd / CLHEP::cm);
            if (z <= m_tipZ)
              continue; // the cone has zero radius at its tip
            const double t = room / (z - m_tipZ);
            if (t < maxTan) {
              maxTan = t;
              limitZ = side == 0 ? z : -z;
            }
          }
        }
      }
      const double maxAngle = std::atan(maxTan);
      info("NozzleKill: widest opening angle keeping %.1f cm clearance from %s is %.2f deg (limited at z = %.1f cm)",
           m_nozzleMargin / CLHEP::cm, m_nozzleRegion.c_str(), maxAngle / CLHEP::deg, limitZ / CLHEP::cm);
      return maxAngle;
    }

    /// Position of the cone tips on the beam axis (+-TipZ)
    double m_tipZ = 200.0 * CLHEP::cm;
    /// Cone half-angle, measured from the beam axis
    double m_openingAngle = 5.0 * CLHEP::deg;
    /// Minimum distance between the cone and the nozzle outer radius; < 0 skips the check
    double m_nozzleMargin = 5.0 * CLHEP::cm;
    /// Region holding the nozzle volumes
    std::string m_nozzleRegion = "NozzleRegion";

    /// Derived at begin of run; with zEnd = 0 the action kills nothing until then
    double m_tanAngle = 0.0;
    /// End of the nozzle in |z| on each side (0: z > 0, 1: z < 0)
    std::array<double, 2> m_zEnd = {0.0, 0.0};

    unsigned long long m_nCalls = 0;
    unsigned long long m_nGamma = 0;
    unsigned long long m_nElectron = 0;
    unsigned long long m_nMuon = 0;
    unsigned long long m_nNeutron = 0;
    unsigned long long m_nOther = 0;
  };

} // namespace sim
} // namespace dd4hep

#include "DDG4/Factories.h"
DECLARE_GEANT4ACTION(NozzleKillAction)
