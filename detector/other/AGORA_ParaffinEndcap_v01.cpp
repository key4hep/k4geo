// Adapted from CEPCSW tdr25.8.0, Detector/DetCRD/src/Other/ParaffinEndcap_v01.cpp
#include "DD4hep/DetFactoryHelper.h"
#include <string>

static dd4hep::Ref_t create_detector(dd4hep::Detector& detector, xml_h e, dd4hep::SensitiveDetector) {
  xml_det_t x_det = e;
  xml_dim_t pos(x_det.child(_U(position)));
  xml_dim_t dim(x_det.child(_U(dimensions)));
  const std::string name = x_det.nameStr();
  dd4hep::DetElement endcaps(name, x_det.id());
  dd4hep::Assembly assembly("assembly");
  dd4hep::Volume disk(name + "_vol", dd4hep::Tube(dim.rmin(), dim.rmax(), dim.dz()),
                      detector.material(x_det.attr<std::string>(_U(material))));

  // Preserve the reference child IDs and placement order. Neither disk has a readout.
  dd4hep::DetElement plus(endcaps, name + "_A", 1770);
  dd4hep::DetElement minus(endcaps, name + "_B", 1769);
  plus.setPlacement(assembly.placeVolume(disk, dd4hep::Position(pos.x(), pos.y(), pos.z())));
  minus.setPlacement(assembly.placeVolume(disk, dd4hep::Position(pos.x(), pos.y(), -pos.z())));
  endcaps.setPlacement(detector.pickMotherVolume(endcaps).placeVolume(assembly));
  return endcaps;
}

DECLARE_DETELEMENT(AGORA_ParaffinEndcap_v01, create_detector)
