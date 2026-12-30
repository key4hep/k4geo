"""DDSim configuration for the AGORA tracker, calorimeter and muon geometry in FCCee/k4geo.

Run with ddsim; use -G for a particle gun, or --inputFiles for generator input.
The geometric 33 mrad crossing angle is separate from crossingAngleBoost.
"""

import os
from pathlib import Path

from DDSim.DD4hepSimulation import DD4hepSimulation
from g4units import MeV  # Geant4 units: MeV == 1

SIM = DD4hepSimulation()
k4geo = Path(os.environ.get("K4GEO", "."))
SIM.compactFile = str(k4geo / "FCCee/AGORA/compact/AGORA_o1_v01/AGORA_o1_v01.xml")
SIM.runType = "batch"
SIM.outputFile = "AGORA_o1_v01_sim.edm4hep.root"
SIM.outputConfig.forceEDM4HEP = True
SIM.physics.list = "QGSP_BERT"

# Match CEPCSW's field-stepping tolerances (Simulation/DetSimGeom/DDG4DetElemTool.h)
# so that hit positions on charged tracks agree to sub-nm level between the
# two frameworks. Tighter values cost extra steps near volume boundaries.
from g4units import mm

SIM.field.delta_intersection = 1.0e-8 * mm  # CEPCSW: 1.0e-8 mm
SIM.field.delta_one_step = 1.0e-7 * mm  # CEPCSW: 1.0e-7 mm
SIM.field.eps_min = 1.0e-10  # CEPCSW: 1.0e-10 (G4 default 5e-5)
SIM.field.eps_max = 1.0e-8  # CEPCSW: 1.0e-8  (G4 default 1e-3)
# G4FieldDefaults (G4 11.4 G4FieldParameters.hh) - already the ddsim defaults,
# set explicitly to document that they match CEPCSW (which does not override them).
# SIM.field.min_chord_step     = 0.01 * mm        # G4FieldDefaults::kMinimumStep
# SIM.field.delta_chord        = 0.25 * mm        # G4FieldDefaults::kDeltaChord

SIM.action.calo = "Geant4ScintillatorCalorimeterAction"
SIM.action.tracker = (
    "Geant4TrackerWeightedAction",
    {"HitPositionCombination": 2, "CollectSingleDeposits": False},
)
# The CEPCSW muon detectors record tracker hits per step in sensitive BC420 strips.
SIM.action.mapActions["muon"] = "Geant4TrackerAction"
# Use k4geo's pad-row-aware TPC action; retain boundary steps for hit centring.
SIM.action.mapActions["tpc"] = ("TPCSDAction", {"TPCLowPtCut": 10.0 * MeV})  # 10 MeV, as in CEPCSW
SIM.filter.mapDetFilter["TPC"] = None

# No generator boost for the geometry particle-gun validation. Supply the
# appropriate beam configuration explicitly for a future FCC production run.
SIM.crossingAngleBoost = 0.0
