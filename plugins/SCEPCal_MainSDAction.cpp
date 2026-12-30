//===============================
// Author: Wonyong Chung
//         Princeton University
//===============================
#include "DDG4/Factories.h"
#include "DDG4/Geant4SensDetAction.inl"
#include "DDG4/Geant4StackingAction.h"
#include "G4EmProcessSubType.hh"
#include "G4LogicalVolume.hh"
#include "G4OpticalPhoton.hh"
#include "G4Poisson.hh"
#include "G4ProcessType.hh"
#include "G4VProcess.hh"
#include "G4VSensitiveDetector.hh"
#include "G4VTouchable.hh"
#include "Randomize.hh"

#include "detectorSegmentations/SCEPCal_MainSegmentation_k4geo.h"
#include <cmath>
#include <unordered_set>

namespace SCEPCal {
// Sensitive detectors that count Cerenkov photons at creation (per thread).  An SD registers itself in the
// charged step that creates the photons, i.e. before they are stacked, so SCEPCal_CerenkovKill (below) only
// drops photons that have already been counted.
inline std::unordered_set<const G4VSensitiveDetector*>& countingAtCreation() {
  static thread_local std::unordered_set<const G4VSensitiveDetector*> sds;
  return sds;
}

class SCEPCal_MainSDAction {
public:
  std::size_t m_collectionID_scint{0};
  std::size_t m_collectionID_ceren{0};

  double m_scintPhotoEleGeV{2000.0};   // default value
  double m_cherenBinomialCut{0.00147}; // default value
  bool m_countCerenAtCreation{true};   // count Cerenkov photons in the step that creates them (see process())
  bool m_registered{false};            // this SD is in countingAtCreation()

  // This function takes in input the ionizing energy deposit (in MeV) from a step in the main scepcal section
  // and returns the corresponding number of sipm fired cells (or photo-electrons).
  // It reproduces a scintillating light yield of 2000 p.e./GeV which is expected from test-beam data.
  // The smearing is done by a single poissoninan sampling. De facto one must have two samplings:
  // a poissonian sampling for light emission fluctuations and a Binomial sampling for light detection
  // fluctuations. Thanks to the Poissonian thinning theorem this is equivalent to a single poissonian
  // sampling reproducing on average the expected light yield.
  int SmearSsignal(G4double edep) const {
    return G4Poisson((edep / CLHEP::GeV) * m_scintPhotoEleGeV); // MeV->GeV
  }

  // This function is a Bernoully trial to decide wether a Cerenkov photon is detected or not
  // in the scepcal. Cerenkov photons are created by Geant4 inside crystals, already taking
  // into account their poissonian emission fluctuations, therefore we only need to add a
  // Binomial sampling that reproduces the expected light yield of 100 p.e./GeV
  bool SmearCsignal() const { return G4UniformRand() < m_cherenBinomialCut; }

  // The same Bernoulli trial for nPhotons photons at once: Binomial(nPhotons, p), sampled exactly by skipping
  // over the failures (the gap to the next success is geometric), i.e. n*p + 1 random numbers on average.
  // Not CLHEP::RandBinomial: for small n*p, CLHEP 2.4.7 caps the count at int(mean + 10 sigma). At p = 0.00147
  // it always returns 0 for n <= 6 and is about 1-3% low for n = 8-20.  Proposed fix:
  // https://gitlab.cern.ch/CLHEP/CLHEP/-/merge_requests/32
  long SmearCsignal(long nPhotons) const {
    // With a CLHEP that has the fix, the rest of this function can be replaced by
    // (needs #include "CLHEP/Random/RandBinomial.h"):
    // return static_cast<long>(
    //     CLHEP::RandBinomial::shoot(G4Random::getTheEngine(), nPhotons, m_cherenBinomialCut));
    const double logq = std::log1p(-m_cherenBinomialCut);
    long k = 0;
    for (double pos = std::floor(std::log(G4UniformRand()) / logq); pos < nPhotons;
         pos += 1. + std::floor(std::log(G4UniformRand()) / logq))
      ++k;
    return k;
  }
};
} // namespace SCEPCal

namespace dd4hep {
namespace sim {
  using namespace SCEPCal;

  template <>
  void Geant4SensitiveAction<SCEPCal_MainSDAction>::defineCollections() {
    m_collectionID = defineCollection<Geant4Calorimeter::Hit>("SCEPCal_MainEdep");
    m_userData.m_collectionID_scint = defineCollection<Geant4Calorimeter::Hit>("SCEPCal_MainScounts");
    m_userData.m_collectionID_ceren = defineCollection<Geant4Calorimeter::Hit>("SCEPCal_MainCcounts");
  }

  template <>
  Geant4SensitiveAction<SCEPCal_MainSDAction>::Geant4SensitiveAction(Geant4Context* ctxt, const std::string& nam,
                                                                     DetElement det, Detector& lcdd_ref)
      : Geant4Sensitive(ctxt, nam, det, lcdd_ref), m_collectionID(0) {
    initialize();
    defineCollections();
    InstanceCount::increment(this);
    declareProperty("scintPhotoElePerGeV", m_userData.m_scintPhotoEleGeV = 2000.);
    declareProperty("cherenBinomialCut", m_userData.m_cherenBinomialCut = 0.00147);
    declareProperty("countCerenAtCreation", m_userData.m_countCerenAtCreation = true);
  }

  template <>
  bool Geant4SensitiveAction<SCEPCal_MainSDAction>::process(const G4Step* step, G4TouchableHistory* /*hist*/) {
    G4StepPoint* thePrePoint = step->GetPreStepPoint();
    G4TouchableHandle thePreStepTouchable = thePrePoint->GetTouchableHandle();

    auto vID = thePreStepTouchable->GetCopyNumber(0);
    G4Track* track = step->GetTrack();
    // get phi from grandparent
    auto cellID2 = thePreStepTouchable->GetCopyNumber(2);

    dd4hep::Segmentation* _geoSeg = &m_segmentation;
    auto segmentation = dynamic_cast<dd4hep::DDSegmentation::SCEPCal_MainSegmentation_k4geo*>(_geoSeg->segmentation());
    G4double edep = step->GetTotalEnergyDeposit();

    auto newOrExistingHitIn = [&](std::size_t id, bool isCherenkov = false) -> Geant4Calorimeter::Hit* {
      Geant4HitCollection* coll = collection(id);

      auto cellID_phi = segmentation->setPhi(vID, cellID2);
      auto cIDwithChannel = segmentation->setCellID(cellID_phi, isCherenkov);

      auto* hit = coll->findByKey<Geant4Calorimeter::Hit>(cIDwithChannel);

      if (!hit) {
        DDSegmentation::Vector3D pos =
            segmentation->position(cellID_phi); // always use scintillation channel for position
        Position global(pos.x(), pos.y(), pos.z());
        hit = new Geant4Calorimeter::Hit(global / dd4hep::mm);

        hit->cellID = cIDwithChannel;
        coll->add(cIDwithChannel, hit);
      }

      return hit;
    };

    // Count at creation.  A Cerenkov photon used to be counted at its first step, which starts in the crystal
    // it was created in (the volume of this step), with probability m_cherenBinomialCut, and then killed.  Here
    // the same trial is made in the step that creates it, for all its Cerenkov photons at once (a sum of
    // Bernoulli trials is a binomial).  The photons are not tracked further if the SCEPCal_CerenkovKill
    // stacking action is used; without it they take their first step and are killed below, uncounted.
    if (m_userData.m_countCerenAtCreation && track->GetDefinition() != G4OpticalPhoton::OpticalPhotonDefinition()) {
      if (!m_userData.m_registered) {
        countingAtCreation().insert(thePrePoint->GetSensitiveDetector());
        m_userData.m_registered = true;
      }
      long nCeren = 0;
      for (const G4Track* sec : *step->GetSecondaryInCurrentStep()) {
        if (sec->GetDefinition() != G4OpticalPhoton::OpticalPhotonDefinition())
          continue;
        const G4VProcess* creator = sec->GetCreatorProcess();
        if (creator && creator->GetProcessSubType() == G4EmProcessSubType::fCerenkov)
          ++nCeren;
      }
      if (nCeren > 0) {
        if (long nDet = m_userData.SmearCsignal(nCeren); nDet > 0) {
          auto* hitC = newOrExistingHitIn(m_userData.m_collectionID_ceren, true);
          hitC->energyDeposit += nDet * CLHEP::GeV; // C counts, see below
        }
      }
    }

    // Cerenkov hits
    if (track->GetDefinition() == G4OpticalPhoton::OpticalPhotonDefinition()) {
      auto procSubType = track->GetCreatorProcess()->GetProcessSubType();
      bool isCerenkov = (procSubType == G4EmProcessSubType::fCerenkov);
      if (!isCerenkov) {
        track->SetTrackStatus(fStopAndKill);
        return true;
      } else if (track->GetCurrentStepNumber() == 1) {
        // photons created in a step of a counting-at-creation SD were counted there already
        const G4VTouchable* origin = track->GetOriginTouchable();
        const bool counted =
            origin && origin->GetVolume() &&
            countingAtCreation().count(origin->GetVolume()->GetLogicalVolume()->GetSensitiveDetector());
        // create a hit only if the photon is detected
        if (!counted && m_userData.SmearCsignal()) {
          auto* hitC = newOrExistingHitIn(m_userData.m_collectionID_ceren, true);
          // The EDM4HEP converter divides this entry by CLHEP::GeV to save energies in GeV unit.
          // Here, we are saving C counts so we multiply by CLHEP::GeV to have the correct number in the output file.
          hitC->energyDeposit += 1 * CLHEP::GeV;
        } // if SmearCsignal

        // counted -> kill || not detected -> kill
        track->SetTrackStatus(fStopAndKill);
      } else // keep it until it passes the reflection
        return true;
    } // if optical photon

    if (edep <= 0.)
      return true; // do not save hits with no energy deposit

    // Scintillation signal for this step.  NOTE: this early return also gates the edep collection
    // below, so SCEPCal_MainEdep is deliberately NOT a complete record of the ionizing energy
    // deposited in the crystals.  It stores only the deposits that produced a scintillation signal,
    // so that every edep hit -- and the MC-truth contribution attached to it -- has a matching S hit
    // in the same cell.
    auto Scount = m_userData.SmearSsignal(edep);
    if (Scount <= 0)
      return true;

    // edep hits (truth): only for steps with a scintillation signal -- see the note above
    auto* hitedep = newOrExistingHitIn(m_collectionID, false);
    HitContribution contrib = Geant4Calorimeter::Hit::extractContribution(step);
    hitedep->energyDeposit += contrib.deposit;
    hitedep->truth.emplace_back(contrib);
    Geant4StepHandler h(step);
    mark(h.track);

    // scintillation hits
    auto* hitS = newOrExistingHitIn(m_userData.m_collectionID_scint, false);
    // The EDM4HEP converter divides this entry by CLHEP::GeV to save energies in GeV unit.
    // Here, we are saving S counts so we multiply by CLHEP::GeV to have the correct number in the output file.
    hitS->energyDeposit += Scount * CLHEP::GeV;

    return true;
  } // process
} // namespace sim
} // namespace dd4hep

namespace dd4hep {
namespace sim {
  typedef Geant4SensitiveAction<SCEPCal_MainSDAction> SCEPCal_MainSDAction;
}
} // namespace dd4hep

DECLARE_GEANT4SENSITIVE(SCEPCal_MainSDAction)

namespace SCEPCal {
/// Stacking action: drop optical photons created in a volume of an SD that counts Cerenkov photons at creation
/// (SCEPCal_MainSDAction with countCerenAtCreation), before they are tracked.  Steering: SIM.action.stack =
/// [{"name": "SCEPCal_CerenkovKill"}].  Photons of any other volume, or of an SD counting at the first step, are kept.
class SCEPCal_CerenkovKill : public dd4hep::sim::Geant4StackingAction {
  unsigned long m_killed{0};

public:
  SCEPCal_CerenkovKill(dd4hep::sim::Geant4Context* ctxt, const std::string& nam)
      : dd4hep::sim::Geant4StackingAction(ctxt, nam) {}
  ~SCEPCal_CerenkovKill() override { info("dropped %lu optical photons counted at creation", m_killed); }
  dd4hep::sim::TrackClassification classifyNewTrack(G4StackManager*, const G4Track* track) override {
    if (track->GetDefinition() != G4OpticalPhoton::OpticalPhotonDefinition())
      return {};
    const G4VTouchable* t = track->GetTouchable(); // volume of the creating step
    if (!t || !t->GetVolume() ||
        !countingAtCreation().count(t->GetVolume()->GetLogicalVolume()->GetSensitiveDetector()))
      return {};
    ++m_killed;
    return dd4hep::sim::TrackClassification(fKill);
  }
};
} // namespace SCEPCal
DECLARE_GEANT4ACTION_NS(SCEPCal, SCEPCal_CerenkovKill)
