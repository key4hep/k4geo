// Adapted from CEPCSW tdr25.8.0, Detector/DetCRD/src/Muon/Muon_Endcap_v01_02.cpp
#include "DD4hep/DetFactoryHelper.h"
#include "DD4hep/OpticalSurfaces.h"
#include <cmath>
#include <string>

static dd4hep::Ref_t create_detector(dd4hep::Detector& theDetector, xml_h e, dd4hep::SensitiveDetector sens) {

  xml_det_t x_det = e;

  std::string det_name = x_det.nameStr();
  xml_dim_t pos(x_det.child(_U(position)));
  xml_dim_t dim(x_det.child(_U(dimensions)));

  double env_rmax = theDetector.constant<double>("Muon_standard_scale") *
                    std::sqrt((1.5 * 1.5 + (3 + 1.5 * std::sqrt(3)) * (3 + 1.5 * std::sqrt(3))));

  double r1 = theDetector.constant<double>("Muon_endcap_length_cut_1");
  double r2 = theDetector.constant<double>("Muon_endcap_length_cut_2");
  double r_gap = theDetector.constant<double>("Muon_endcap_length_cut_gap");
  double gap = theDetector.constant<double>("Muon_endcap_gap");

  dd4hep::Material det_mat(theDetector.material(x_det.materialStr()));

  dd4hep::Assembly assembly(det_name);

  dd4hep::DetElement sdet(det_name + "_A", 1);

  dd4hep::Volume envelope("Muon_endcap_envelope", dd4hep::Tube(dim.rmin(), env_rmax, dim.dz()), det_mat);
  envelope.setVisAttributes(theDetector.visAttributes(x_det.visStr()));

  // DDSim writes SimTrackerHits for the sensitive scintillator strips.
  sens.setType("tracker");

  // All strips share the component specification. Only their lengths and placements vary.
  xml_coll_t dcStrip(x_det, Unicode("stripe"));
  xml_comp_t x_strip = dcStrip;
  dd4hep::Material strip_mat(theDetector.material(x_strip.materialStr()));
  xml_dim_t strip_dim(x_strip.child(_U(dimensions)));

  std::string surface_name, BC420_name, cut3_name, SiPM_name;
  std::string surface_vis, BC420_vis, cut3_vis, SiPM_vis;
  dd4hep::Material surface_mat, BC420_mat, cut3_mat, SiPM_mat;
  xml_dim_t surface_pos, BC420_pos, cut3_pos, SiPM_pos;
  xml_dim_t surface_dim, BC420_dim, cut3_dim, SiPM_dim;
  for (xml_coll_t dcModule(x_strip, Unicode("component")); dcModule; dcModule++) {
    xml_comp_t x_module = dcModule;

    if (x_module.id() == 0) {
      surface_name = x_module.nameStr();
      surface_vis = x_module.visStr();
      surface_mat = theDetector.material(x_module.materialStr());
      surface_pos = xml_dim_t(x_module.child(_U(position)));
      surface_dim = xml_dim_t(x_module.child(_U(dimensions)));
    }
    if (x_module.id() == 1) {
      BC420_name = x_module.nameStr();
      BC420_vis = x_module.visStr();
      BC420_mat = theDetector.material(x_module.materialStr());
      BC420_pos = xml_dim_t(x_module.child(_U(position)));
      BC420_dim = xml_dim_t(x_module.child(_U(dimensions)));

      xml_coll_t dcCut3(x_module, Unicode("cut"));
      xml_comp_t x_cut3 = dcCut3;
      cut3_name = x_cut3.nameStr();
      cut3_vis = x_cut3.visStr();
      cut3_mat = theDetector.material(x_cut3.materialStr());
      cut3_pos = xml_dim_t(x_cut3.child(_U(position)));
      cut3_dim = xml_dim_t(x_cut3.child(_U(dimensions)));
    }
    if (x_module.id() == 2) {
      SiPM_name = x_module.nameStr();
      SiPM_vis = x_module.visStr();
      SiPM_mat = theDetector.material(x_module.materialStr());
      SiPM_pos = xml_dim_t(x_module.child(_U(position)));
      SiPM_dim = xml_dim_t(x_module.child(_U(dimensions)));
    }
  }

  for (int i = 0; i < theDetector.constant<int>("Muon_endcap_superlayer_num"); i++) {
    std::string superlayer_name = "superlayer_1" + dd4hep::_toString(i, "_%d");
    dd4hep::Assembly superlayer_vol(superlayer_name);
    dd4hep::Transform3D superlayer_transform(
        dd4hep::Rotation3D(), dd4hep::Position(0, 0,
                                               theDetector.constant<double>("Muon_endcap_iron_init") +
                                                   theDetector.constant<double>("Muon_endcap_iron_gap") * (i + 1) +
                                                   theDetector.constant<double>("Muon_strip_y") * (i + 0.5)));
    for (int i0 = 0; i0 < theDetector.constant<int>("Muon_endcap_part_num"); i0++) {
      std::string env_name = "part_1" + dd4hep::_toString(i0, "_%d");
      const double dx = (i0 == 0 || i0 == 3) ? gap : -gap;
      const double dy = (i0 < 2) ? gap : -gap;
      dd4hep::Assembly env_vol(env_name);
      dd4hep::Transform3D env_transform(dd4hep::Rotation3D(dd4hep::RotationZ(i0 * 90 * dd4hep::degree)),
                                        dd4hep::Position(dx, dy, 0));
      for (int i1 = 0; i1 < theDetector.constant<int>("Muon_endcap_layer_num"); i1++) {

        // Continue strip numbering across the two radial bands.
        const double pitch = theDetector.constant<double>("Muon_strip_x");
        const double thickness = theDetector.constant<double>("Muon_strip_y");
        const int firstCount = theDetector.constant<int>("Muon_endcap_strip_num_1");
        for (int band = 1; band <= 2; ++band) {
          const auto suffix = std::to_string(band);
          const double outer = band == 1 ? r1 : r2;
          const double inner = band == 1 ? dim.rmin() : r_gap;
          const int count = theDetector.constant<int>("Muon_endcap_strip_num_" + suffix);
          const int cut = theDetector.constant<int>("Muon_endcap_strip_num_cut_" + suffix);
          for (int strip = 0; strip < count; ++strip) {
            const double edge = strip * pitch;
            const double farEdge = std::sqrt(outer * outer - edge * edge);
            const double nearEdge = strip < cut ? std::sqrt(inner * inner - edge * edge) : 0.;
            const double strip_halfZ = 0.5 * (farEdge - nearEdge);
            const double center = farEdge - strip_halfZ;
            const double transverse = pitch * (strip + 0.5);
            const double strip_posX = i1 == 1 ? transverse : center;
            const double strip_posY = i1 == 1 ? center : transverse;
            // Swap the two strip planes in alternating quadrants.
            const int lnum = (i0 % 2 == i1) ? 1 : 0;
            const double strip_posZ = (0.5 - lnum) * thickness;
            dd4hep::Rotation3D strip_rot(dd4hep::RotationX(90 * dd4hep::degree));
            if (i1 == 0)
              strip_rot = dd4hep::RotationX(90 * dd4hep::degree) * dd4hep::RotationY(90 * dd4hep::degree);
            const double SiPM_posZ = strip_halfZ - 0.5 * theDetector.constant<double>("Muon_strip_surf");
            const double activeHalfZ = strip_halfZ - theDetector.constant<double>("Muon_strip_surf");
            std::string strip_name = x_strip.nameStr() + dd4hep::_toString(band, "_%d") + dd4hep::_toString(i, "_%d") +
                                     dd4hep::_toString(i0, "_%d") + dd4hep::_toString(i1, "_%d") +
                                     dd4hep::_toString(strip, "_%d");
            dd4hep::Box strip_solid(strip_dim.dx(), strip_dim.dy(), strip_halfZ);
            dd4hep::Volume strip_vol(strip_name, strip_solid, strip_mat);
            strip_vol.setVisAttributes(theDetector.visAttributes(x_strip.visStr()));
            dd4hep::Transform3D strip_transform(strip_rot, dd4hep::Position(strip_posX, strip_posY, strip_posZ));

            dd4hep::Box surface_solid(surface_dim.dx(), surface_dim.dy(), activeHalfZ);
            dd4hep::Box BC420_solid(BC420_dim.dx(), BC420_dim.dy(), activeHalfZ);
            dd4hep::Tube cut3_solid(cut3_dim.rmin(), cut3_dim.rmax(), activeHalfZ);
            dd4hep::Box SiPM_solid(SiPM_dim.dx(), SiPM_dim.dy(), SiPM_dim.dz());

            dd4hep::Transform3D surface_transform(dd4hep::Rotation3D(),
                                                  dd4hep::Position(surface_pos.x(), surface_pos.y(), surface_pos.z()));
            dd4hep::Transform3D BC420_transform(dd4hep::Rotation3D(),
                                                dd4hep::Position(BC420_pos.x(), BC420_pos.y(), BC420_pos.z()));
            dd4hep::Transform3D cut3_transform(dd4hep::Rotation3D(),
                                               dd4hep::Position(cut3_pos.x(), cut3_pos.y(), cut3_pos.z()));
            dd4hep::Transform3D SiPM_transform1(dd4hep::Rotation3D(),
                                                dd4hep::Position(SiPM_pos.x(), SiPM_pos.y(), SiPM_posZ));
            dd4hep::Transform3D SiPM_transform2(dd4hep::Rotation3D(),
                                                dd4hep::Position(SiPM_pos.x(), SiPM_pos.y(), -1 * SiPM_posZ));

            dd4hep::Volume surface_vol(surface_name, surface_solid, surface_mat);
            surface_vol.setVisAttributes(theDetector.visAttributes(surface_vis));

            dd4hep::Volume cut3_vol(cut3_name, cut3_solid, cut3_mat);
            cut3_vol.setVisAttributes(theDetector.visAttributes(cut3_vis));

            dd4hep::Volume BC420_vol(BC420_name, BC420_solid, BC420_mat);
            BC420_vol.setVisAttributes(theDetector.visAttributes(BC420_vis));
            BC420_vol.setSensitiveDetector(sens);

            dd4hep::Volume SiPM_vol(SiPM_name, SiPM_solid, SiPM_mat);
            SiPM_vol.setVisAttributes(theDetector.visAttributes(SiPM_vis));

            BC420_vol.placeVolume(cut3_vol, cut3_transform);
            dd4hep::PlacedVolume cladding_place, core_place;
            for (xml_coll_t dcSection(x_strip, Unicode("fiber")); dcSection; dcSection++) {
              xml_comp_t x_section = dcSection;
              std::string section_name = x_section.nameStr();
              dd4hep::Material section_mat = theDetector.material(x_section.materialStr());

              xml_dim_t section_pos(x_section.child(_U(position)));
              xml_dim_t section_dim(x_section.child(_U(dimensions)));

              dd4hep::Tube section_solid(section_dim.rmin(), section_dim.rmax(), activeHalfZ);
              dd4hep::Volume section_vol(section_name, section_solid, section_mat);
              section_vol.setVisAttributes(theDetector.visAttributes(x_section.visStr()));

              dd4hep::Transform3D section_transform(
                  dd4hep::Rotation3D(), dd4hep::Position(section_pos.x(), section_pos.y(), section_pos.z()));
              if (x_section.id() == 0) {
                cladding_place = cut3_vol.placeVolume(section_vol, section_transform);
              }
              if (x_section.id() == 1) {
                core_place = cut3_vol.placeVolume(section_vol, section_transform);
              }
            }

            dd4hep::PlacedVolume BC420_place = surface_vol.placeVolume(BC420_vol, BC420_transform);

            dd4hep::PlacedVolume surf_place = strip_vol.placeVolume(surface_vol, surface_transform);

            dd4hep::PlacedVolume SiPM_place1 = strip_vol.placeVolume(SiPM_vol, SiPM_transform1);

            dd4hep::PlacedVolume SiPM_place2 = strip_vol.placeVolume(SiPM_vol, SiPM_transform2);

            // The reference labels passive SiPMs only in the inner band.
            if (band == 1) {
              SiPM_place1.addPhysVolID("SiPM", 1);
              SiPM_place2.addPhysVolID("SiPM", 2);
            }
            dd4hep::PlacedVolume strip_place = env_vol.placeVolume(strip_vol, strip_transform);
            strip_place.addPhysVolID("Stripe", (band == 1 ? 0 : firstCount) + strip + 1)
                .addPhysVolID("Layer", lnum + 1);
            dd4hep::OpticalSurfaceManager surfMgr = theDetector.surfaceManager();
            std::string optical_surf = strip_name + "_surf";
            std::string optical_fiber = strip_name + "_fiber";
            dd4hep::OpticalSurface Surf_stripe = surfMgr.opticalSurface("Muon_surf_stripe");
            dd4hep::OpticalSurface Surf_fiber = surfMgr.opticalSurface("Muon_surf_fiber");
            dd4hep::BorderSurface surface_stripe(theDetector, sdet, optical_surf, Surf_stripe, BC420_place, surf_place);
            dd4hep::BorderSurface surface_fiber(theDetector, sdet, optical_fiber, Surf_fiber, core_place,
                                                cladding_place);
          }
        }
      }
      dd4hep::PlacedVolume env_place = superlayer_vol.placeVolume(env_vol, env_transform);
      env_place.addPhysVolID("Env", i0 + 1);
    }
    dd4hep::PlacedVolume superlayer_place = envelope.placeVolume(superlayer_vol, superlayer_transform);
    superlayer_place.addPhysVolID("Superlayer", i + 1);
  }
  dd4hep::PlacedVolume pv;
  dd4hep::DetElement both_endcap(det_name, x_det.id());
  dd4hep::Volume motherVol = theDetector.pickMotherVolume(both_endcap);
  dd4hep::DetElement negativeEndcap = sdet.clone(det_name + "_B", 2002);
  pv = assembly.placeVolume(envelope, dd4hep::Transform3D(dd4hep::Rotation3D(dd4hep::RotationZ(90 * dd4hep::degree)),
                                                          dd4hep::Position(0, 0, pos.y())));
  pv.addPhysVolID("Endcap", 1);

  sdet.setPlacement(pv);

  pv = assembly.placeVolume(envelope, dd4hep::Transform3D(dd4hep::Rotation3D(dd4hep::RotationZ(90 * dd4hep::degree) *
                                                                             dd4hep::RotationY(180 * dd4hep::degree)),
                                                          dd4hep::Position(0, 0, -1 * pos.y())));
  pv.addPhysVolID("Endcap", 2);

  negativeEndcap.setPlacement(pv);

  pv = motherVol.placeVolume(assembly);
  pv.addPhysVolID("system", x_det.id());
  both_endcap.setPlacement(pv);
  both_endcap.add(sdet);
  both_endcap.add(negativeEndcap);

  return both_endcap;
}

DECLARE_DETELEMENT(AGORA_Muon_Endcap_v01_02, create_detector)
