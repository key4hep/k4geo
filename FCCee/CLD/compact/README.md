CLD
====

FCCee_o2_v01
------------

This option was used for flavourtagging studies with the smaller radius beampipe and vertex detector, presented in the
(CLD Note)[https://arxiv.org/abs/1911.12230]. It reduces the radius and width of the two inner most barrel layers, and
preserves the length of the staves.

FCCee_o2_v02
------------

This model is an update of v01 with a fixed TrackerEndcapSupport

FCCee_o2_v03
------------

This model was taken from FCCDetectors `FCCee_o2_v02`. It doesn't fit in the option 2 category based on its too large
vertex detector radius. This model is _obsolete_.

FCCee_o2_v04
------------

This model was taken from FCCDetectors `FCCee_o2_v03`. It presents an alternate implementation of the vertex detector
with a smaller radius, which preserves angular coverage of the vertex barrel. Various issues of the Tracker structure
where inherited from the FCCDetectors `FCCee_o2_v02` model.

CLD_o2_v05
----------

This model is based on `FCCee_o2_v02` from k4geo. It has an updated design of the beampipe corresponding to the latest
standard design (low-impedance, no HOM absorber); changed Vertex Detector Barrel layers to fit the beampipe contraints (reduced barrel length); fixed
Overlaps in the Inner and Outer Tracker.

CLD_o2_v06
----------

This model is based on `CLD_o2_v05` with the following changes: LumiCal outer radius from 112 mm to 115 mm, remove
unused nose shield parameters, place LumiCal at 1074*mm along the beam-axis, instead of at 1074*mm in Z, moves LumiCal by 100*micron.

CLD_o2_v07
----------

This model is based on `CLD_o2_v06` with the following changes: reduced loading time by adding stave assemblies in the tracker barrel.
Additionally, a non-cylindrical (polycone) tracking volume was added that excludes the LumiCal. To profit from this feature the `Geant4TVUserParticleHandler`
needs to be used in `ddsim`. The definitions for the cylindrical volume were kept to be backwards compatible to the `Geant4TCUserParticleHandler`.
Overlaps related to the LumiCal were fixed that were present in the v06 model

CLD_o2_v08
----------

This model is based on `CLD_o2_v07` with the following changes:

* correct the material used for the scintillator to G4_POLYSTYRENE so Birks' Law is taken into account.

CLD_o2_v09
----------

This model is based on `CLD_o2_v08` with the following changes:

* Correct the material budget of the vertex disks to 0.7% X0 per double-disk (see https://github.com/key4hep/k4geo/issues/613), to be in line with the CLD paper (https://arxiv.org/abs/1911.12230)

CLD_o3_v01
----------

This model is based on CLD_o2_v05. The tracker size is reduced to accomodate the ARC detector for PID.

CLD_o4_v05
----------

This model is based on CLD_o2_v05. The ECAL barrel is replaced by the Noble Liquid calorimeter from ALLEGRO to enable PandoraPFA technical developments. To accomodate the thicker ALLEGRO calorimeter, the CLD detectors after ECAL were pushed towards higher radius. 

CLD_o5_v01
----------

This model is based on CLD_o2_v09. The vertex detector is replaced with the FCC-SEED vertex detector hosted in ILD_common_FCCee.
December 2026: Fixing https://github.com/key4hep/k4geo/issues/686, so DDKalTest should correctly estimate the material budget of insensitive volumes in the FCC-SEED barrel.