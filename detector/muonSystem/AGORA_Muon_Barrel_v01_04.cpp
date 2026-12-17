// Adapted from CEPCSW tdr25.8.0, Detector/DetCRD/src/Muon/Muon_Barrel_v01_04.cpp
#include "DD4hep/DetFactoryHelper.h"
#include "XML/Utilities.h"
#include <cmath>
#include <stdexcept>
#include <string>

static dd4hep::Ref_t create_detector(dd4hep::Detector& theDetector, xml_h e, dd4hep::SensitiveDetector sens) {

  xml_det_t x_det = e;

  std::string det_name = x_det.nameStr();

  dd4hep::DetElement sdet(det_name, x_det.id());

  dd4hep::Assembly envelope(det_name);

  dd4hep::xml::setDetectorTypeFlag(e, sdet);

  dd4hep::Volume motherVol = theDetector.pickMotherVolume(sdet);

  // DDSim writes SimTrackerHits for the sensitive scintillator strips.
  sens.setType("tracker");

  xml_coll_t dcEnv(x_det, Unicode("barrel"));
  xml_comp_t x_env = dcEnv;
  xml_coll_t dcFe(x_env, Unicode("iron"));
  xml_comp_t x_Fe = dcFe;

  std::string Fe_name = x_Fe.nameStr();
  dd4hep::Material Fe_mat(theDetector.material(x_Fe.materialStr()));
  xml_dim_t Fe_pos(x_Fe.child(_U(position)));
  xml_dim_t Fe_dim(x_Fe.child(_U(dimensions)));

  xml_coll_t dcSuperlayer(x_Fe, Unicode("superlayer"));
  xml_comp_t x_superlayer = dcSuperlayer;

  // Six superlayer lengths followed by the two half-barrel lengths.
  constexpr int strip_type_num_total = 8;

  dd4hep::Volume strip_vol[strip_type_num_total], strip_vol_fixed[strip_type_num_total];

  xml_coll_t dcStrip(x_superlayer, Unicode("stripe"));
  xml_comp_t x_strip = dcStrip;

  dd4hep::Material strip_mat(theDetector.material(x_strip.materialStr()));
  xml_dim_t strip_dim(x_strip.child(_U(dimensions)));
  double fixed_width = theDetector.constant<double>("Muon_barrel_strip_width_fixed");

  if (x_superlayer.id() != 6 || theDetector.constant<int>("Muon_barrel_barrel_num") != 2)
    throw std::runtime_error("AGORA MuonBarrel expects six superlayers in each of two halves");
  for (int i = 0; i < strip_type_num_total; i++) {
    double strip_halfZ;
    if (i < 6) {
      std::string num_name = "Muon_barrel_strip_num" + dd4hep::_toString(i, "_%d");
      int strip_num = theDetector.constant<int>(num_name);
      strip_halfZ = 0.5 * strip_num * theDetector.constant<double>("Muon_strip_x") +
                    theDetector.constant<double>("Muon_strip_surf");
    }

    else {
      int fixed_num = i - 6;
      std::string num_name = "Muon_barrel_strip_num_fixed" + dd4hep::_toString(fixed_num, "_%d");
      int strip_num = theDetector.constant<int>(num_name);
      strip_halfZ = 0.5 * fixed_width + 0.5 * strip_num * theDetector.constant<double>("Muon_strip_x") +
                    theDetector.constant<double>("Muon_strip_surf");
    }

    std::string strip_name = x_strip.nameStr() + dd4hep::_toString(i, "_%d");

    dd4hep::Box strip_solid(strip_dim.dx(), strip_dim.dy(), strip_halfZ);
    dd4hep::Box strip_solid_fixed(fixed_width, strip_dim.dy(), strip_halfZ);
    strip_vol[i] = dd4hep::Volume(strip_name, strip_solid, strip_mat);
    strip_vol_fixed[i] = dd4hep::Volume(strip_name, strip_solid_fixed, strip_mat);
    strip_vol[i].setSensitiveDetector(sens);
    strip_vol_fixed[i].setSensitiveDetector(sens);
    strip_vol[i].setVisAttributes(theDetector.visAttributes(x_strip.visStr()));
  }

  for (int i0 = 0; i0 < x_env.id(); i0++) {
    std::string env_name = x_env.nameStr() + dd4hep::_toString(i0, "_%d");
    xml_dim_t env_pos(x_env.child(_U(position)));

    double Fe_halfX1 = 0.5 * theDetector.constant<double>("Muon_standard_scale");
    double Fe_halfX2 = Fe_halfX1 + theDetector.constant<double>("Muon_barrel_iron_z") * std::sqrt(3);
    double Fe_posZ = -1 * theDetector.constant<double>("Muon_standard_scale") * (2.5 + 1.5 * std::sqrt(3));
    dd4hep::Assembly env_vol(env_name);
    double env_rot = i0 * 360 * dd4hep::degree / x_env.id();
    dd4hep::Transform3D env_transform(dd4hep::Rotation3D(dd4hep::RotationY(env_rot)),
                                      dd4hep::Position(env_pos.x(), 0, env_pos.z()));

    dd4hep::Trd2 Fe_solid(Fe_halfX1, Fe_halfX2, Fe_dim.y1(), Fe_dim.y2(), Fe_dim.dz());
    dd4hep::Volume Fe_vol(Fe_name, Fe_solid, Fe_mat);
    Fe_vol.setVisAttributes(theDetector.visAttributes(x_Fe.visStr()));
    dd4hep::Transform3D Fe_transform(dd4hep::Rotation3D(), dd4hep::Position(Fe_pos.x(), Fe_pos.y(), Fe_posZ));
    for (int i1 = 0; i1 < theDetector.constant<int>("Muon_barrel_barrel_num"); i1++) {

      for (int i2 = 0; i2 < x_superlayer.id(); i2++) {
        std::string superlayer_name =
            x_superlayer.nameStr() + dd4hep::_toString(i1, "_%d") + dd4hep::_toString(i2, "_%d");
        std::string num_name = "Muon_barrel_strip_num" + dd4hep::_toString(i2, "_%d");

        int strip_num = theDetector.constant<int>(num_name);
        // Alternate the long and short halves between adjacent superlayers.
        const int superlayer_posy_num = (i1 == i2 % 2) ? 1 : 0;
        std::string superlayer_posy_name =
            "Muon_barrel_strip_num_fixed" + dd4hep::_toString(superlayer_posy_num, "_%d");
        std::string superlayer_length_name =
            "Muon_barrel_superlayer_length" + dd4hep::_toString(superlayer_posy_num, "_%d");
        double superlayer_length = theDetector.constant<double>(superlayer_length_name);

        double superlayer_halfZ = 0.5 * superlayer_length;

        double superlayer_posy =
            (2 * i1 - 1) * (0.5 * theDetector.constant<double>("Muon_total_length") -
                            theDetector.constant<double>("Muon_barrel_superlayer_endcap_gap") - superlayer_halfZ);
        double superlayer_posZ = i2 * theDetector.constant<double>("Muon_barrel_superlayer_gap") +
                                 theDetector.constant<double>("Muon_barrel_superlayer_init");
        dd4hep::Assembly superlayer_vol(superlayer_name);
        dd4hep::Transform3D superlayer_transform(dd4hep::Rotation3D(dd4hep::RotationX(90 * dd4hep::degree)),
                                                 dd4hep::Position(0, superlayer_posy, superlayer_posZ));

        for (int i3 = 0; i3 < 2; i3++) {
          int num;
          int type;
          if (i3 == 0) {
            num = strip_num;
          } else {
            num = theDetector.constant<int>(superlayer_posy_name);
            dd4hep::Transform3D strip_transform_fixed(
                dd4hep::Rotation3D(dd4hep::RotationY(90 * dd4hep::degree)),
                dd4hep::Position(0, -0.5 * theDetector.constant<double>("Muon_strip_y"),
                                 theDetector.constant<double>("Muon_strip_x") * (num - 0.5) -
                                     0.5 * num * theDetector.constant<double>("Muon_strip_x")));
            dd4hep::PlacedVolume strip_place_fixed =
                superlayer_vol.placeVolume(strip_vol_fixed[i2], strip_transform_fixed);
            strip_place_fixed.addPhysVolID("Stripe", num + 1)
                .addPhysVolID("Layer", i3 + 1)
                .addPhysVolID("Superlayer", i2 + 1)
                .addPhysVolID("Env", i1 + 1);
          }
          for (int i4 = 0; i4 < num; i4++) {
            double strip_posX, strip_posY, strip_posZ;
            dd4hep::Rotation3D strip_rot;
            if (i3 == 0) {
              type = superlayer_posy_num + 6;
              strip_posX = theDetector.constant<double>("Muon_strip_x") * (i4 + 0.5 * (1 - strip_num));
              strip_posY = 0.5 * theDetector.constant<double>("Muon_strip_y");
              strip_posZ = 0;
            } else {
              type = i2;
              strip_rot = dd4hep::Rotation3D(dd4hep::RotationY(90 * dd4hep::degree));
              strip_posX = 0;
              strip_posY = -0.5 * theDetector.constant<double>("Muon_strip_y");
              strip_posZ = theDetector.constant<double>("Muon_strip_x") * (i4 + 0.5) -
                           0.5 * num * theDetector.constant<double>("Muon_strip_x") - 0.5 * fixed_width;
            }

            dd4hep::Transform3D strip_transform(strip_rot, dd4hep::Position(strip_posX, strip_posY, strip_posZ));
            dd4hep::PlacedVolume strip_place = superlayer_vol.placeVolume(strip_vol[type], strip_transform);
            strip_place.addPhysVolID("Stripe", i4 + 1)
                .addPhysVolID("Layer", i3 + 1)
                .addPhysVolID("Superlayer", i2 + 1)
                .addPhysVolID("Env", i1 + 1);
          }
        }

        Fe_vol.placeVolume(superlayer_vol, superlayer_transform);
      }
    }
    dd4hep::PlacedVolume Fe_place = env_vol.placeVolume(Fe_vol, Fe_transform);
    Fe_place.addPhysVolID("Fe", i0 + 1);
    envelope.placeVolume(env_vol, env_transform);
  }
  dd4hep::Transform3D pv(dd4hep::Rotation3D(dd4hep::RotationX(90 * dd4hep::degree)), dd4hep::Position(0, 0, 0));
  dd4hep::PlacedVolume phv = motherVol.placeVolume(envelope, pv);
  phv.addPhysVolID("system", x_det.id());
  sdet.setPlacement(phv);

  return sdet;
}

DECLARE_DETELEMENT(AGORA_Muon_Barrel_v01_04, create_detector)
