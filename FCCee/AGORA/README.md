# AGORA detector geometries

AGORA combines a silicon vertex detector, silicon trackers and a time projection
chamber (TPC) with a crystal ECAL and a glass-scintillator HCAL. Both models
include the solenoid, muon barrel and endcaps, and passive paraffin disks.
They use a 3 T central field and omit LumiCal.

| Compact entry | Beam pipe and interaction region | Full crossing angle | Inner radius of the first silicon layer |
| --- | --- | --- | --- |
| [AGORA_o1_v01](compact/AGORA_o1_v01/AGORA_o1_v01.xml) | CEPC TDR reference | 33 mrad | 11.06254 mm |
| [AGORA_FCCee_o1_v01](compact/AGORA_FCCee_o1_v01/AGORA_FCCee_o1_v01.xml) | FCC-ee draft | 30 mrad | 12.00 mm |

The reference model is adapted from `TDR_o1_v01` in CEPCSW `tdr25.8.0`
(commit `347e29853b5586bf9c6435853b8b17c8b77d5e94`). Both models use the
same AGORA detector factories, readouts and materials outside the interaction
region. The drivers build with k4geo without a CEPCSW installation.
The installed headers `k4geo/AGORATrackerData.h` and
`k4geo/AGORACalorimeterData.h` provide reconstruction metadata for the
vertex detector, inner tracker endcaps and ECAL endcaps.

## Source credits

The names in the driver histories and compact XML `author` fields credit the
original components and their earlier revisions. For example, S. Lu wrote
the original DD4hep HCAL barrel driver and F. Gaede added support for multiple
segmentations in v04. The AGORA port uses the CEPCSW version of that driver
and registers it as `AGORA_SHcalSc04_Barrel_v04` in k4geo.

## FCC-ee machine-detector interface

The FCC-ee entry uses k4geo's [shared dimensions and materials](../MDI/compact/MDI_o1_ShapeBased_v01/MDI_Dimensions_Materials_o1_v01.xml),
[beam pipe and shielding](../MDI/compact/MDI_o1_v00/Beampipe_o4_v05.xml)
and [compensating and screening solenoids](../MDI/compact/MDI_o1_v00/BeamInstrumentation_o1_v01.xml).
The solenoids are physical volumes. The field model includes only the AGORA
solenoidal field. The draft omits the final-focus quadrupoles and legacy HOM absorber.

The FCC-ee beam pipe has an outer radius of 11.70 mm at the interaction point.
Moving the first vertex layer out to 12.00 mm leaves 0.30 mm of nominal radial
clearance. The sensors retain their width, so each curved module covers about
165° instead of 179°. The mechanical clearance and the effect of the two gaps
on tracking efficiency still need study.

## Build and check both models

From the repository root in a [Key4hep environment](../../README.md#download-and-installation),
build k4geo and load the local libraries.

```bash
cmake -S . -B build -DCMAKE_INSTALL_PREFIX="$PWD/install" \
  -DINSTALL_COMPACT_FILES=ON -DBUILD_TESTING=ON
cmake --build build -j4
cmake --install build
source build/thisk4geo.sh
export LD_LIBRARY_PATH="$PWD/build/lib:$LD_LIBRARY_PATH"
ctest --test-dir build -R 't_name_check_AGORA|t_test_files_versions_FCCee' --output-on-failure
```

The name checks load each compact file with DD4hep and compare its detector
name to the file name. The FCCee check compares files that share a name.

## Simulate a muon

Set `model` to either entry in the table. The [DDSim steering file](../../example/SteeringFile_AGORA_o1_v01.py)
configures the TPC pad-row action, silicon and muon tracking actions, and
calorimeter hits. It uses zero crossing-angle boost for the particle gun.

```bash
model=AGORA_FCCee_o1_v01
ddsim --steeringFile example/SteeringFile_AGORA_o1_v01.py \
  --compactFile "FCCee/AGORA/compact/$model/$model.xml" \
  --runType batch -G -N 1 --gun.particle mu- --gun.energy '10*GeV' \
  --gun.direction 0.96,0.28,0.2 --random.seed 1988301045 \
  --outputFile "$model.edm4hep.root"
```
