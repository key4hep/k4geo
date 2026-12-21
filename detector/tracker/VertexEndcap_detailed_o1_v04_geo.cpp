//====================================================================
//  Vertex Detector implementation for the FCC-ee IDEA detector
//--------------------------------------------------------------------
//
//  Based on VertexEndcap_o2_v06_geo.cpp from M. Petric, which was
//  originaly forked form SiTrackerEndcap2 by M. Frank
//
//  Author     : A. Ilg
//
//  This code allows to build a tracker/vertex endcap made out of staves
//  as it is used in the IDEA vertex detector design by F. Palla and
//  F. Bosi as of mid-2023.
//  The staves are arranged in petals, and can feature any number of modules.
//  The modules can be built by smaller rectangular structures to represent
//  both sensitive and insensitive (periphery) parts so that e.g Quad
//  modules can be bult.
//  Updates from o1_v02 to o1_v03: ignoring components with zero thickness,
//  changes to volume naming, possibility to include sensor definition with
//  external file, possibliity to have partially insensitive sensors (in
//  thickness).
//  Updates from o1_v03 to o1_v04: Fixed the treatment of insensitive volumes.
//  They now receive a surface, which is needed for the material evaluation
//  in DDKalTest and thus conformal tracking. This surface can be skipped
//  with the 'notPlaceSurface' option, e.g. if the on-stave volumes have
//  already been included in the 'other_insensitive_thickness_below'/above
//  of the sensor definition. For sensor elements, 'notPlaceSurface' is only
//  allowed on non-sensitive parts, since a sensitive volume must carry a
//  surface for hit association in tracking. Insensitive volumes get their own
//  DetElement so that the surfaces are correctly attached. The sensitive surfaces are
//  installed directly by this constructor, so the
//  DD4hep_GenericSurfaceInstallerPlugin is no longer needed for this detector.
//  Furthermore, the below/above insensitive thicknesses of the sensor are
//  inverted for modules that are on the back side of the stave.
//====================================================================

#include "DD4hep/DetFactoryHelper.h"
#include "DD4hep/Printout.h"
#include "DDRec/Surface.h"
#include "XML/Utilities.h"
#include "XMLHandlerDB.h"

#include <list>
#include <map>
#include <tuple>
#include <utility>

using namespace std;

using dd4hep::_toString;
using dd4hep::Assembly;
using dd4hep::Box;
using dd4hep::BUILD_ENVELOPE;
using dd4hep::DEBUG;
using dd4hep::Detector;
using dd4hep::DetElement;
using dd4hep::getAttrOrDefault;
using dd4hep::INFO;
using dd4hep::Material;
using dd4hep::PlacedVolume;
using dd4hep::Position;
using dd4hep::Ref_t;
using dd4hep::RotationZYX;
using dd4hep::SensitiveDetector;
using dd4hep::Transform3D;
using dd4hep::Translation3D;
using dd4hep::Tube;
using dd4hep::Volume;
using dd4hep::WARNING;
using dd4hep::rec::SurfaceType;
using dd4hep::rec::Vector3D;
using dd4hep::rec::VolPlane;
using dd4hep::rec::volSurfaceList;

static Ref_t create_detector(Detector& theDetector, xml_h e, SensitiveDetector sens) {
  xml_det_t x_det = e;
  string det_name = x_det.nameStr();
  bool reflect = x_det.reflect(false);
  DetElement sdet(det_name, x_det.id());
  PlacedVolume pv;

  // --- create an envelope volume and position it into the world ---------------------

  Volume envelope = dd4hep::xml::createPlacedEnvelope(theDetector, e, sdet);
  dd4hep::xml::setDetectorTypeFlag(e, sdet);

  if (theDetector.buildType() == BUILD_ENVELOPE)
    return sdet;

  envelope.setVisAttributes(theDetector, x_det.visStr());
  sens.setType("tracker");

  // Struct to support multiple readout or support layers (both using this struct)
  struct componentsStruct {
    string name;
    double z_offset;
    double offset;
    vector<double> thicknesses;
    vector<double> widths;
    vector<double> offsets;
    vector<double> z_offsets;
    vector<Material> materials;
    vector<string> viss;
    vector<bool> notPlaceSurface;
  };

  // Struct to support end-of-stave structures
  struct endOfStaveStruct {
    string name;
    double z_offset;
    double offset;
    double max_length;
    vector<double> thicknesses;
    vector<double> lengths;
    vector<double> offsets;
    vector<double> z_offsets;
    vector<double> dxs; // Distance of end-of-stave structure to stave itself
    vector<double> xs; // Indicating whether end of stave struct should be place on pos x side (if x>0) or on neg x side
                       // (if x<0). Didn't work with using nsides
    vector<Volume> volumes;
    vector<bool> notPlaceSurface;
  };

  // --- Module information struct ---
  struct module_information {
    string name;

    vector<componentsStruct> components_vec;
    vector<endOfStaveStruct> endOfStaves;
    double sensor_offset;
    double sensor_thickness;
    double sensor_z_offset;
    vector<double> sensor_thicknesses;
    vector<double> insensitive_thicknesses_below;
    vector<double> insensitive_thicknesses_above;
    vector<bool> sensor_sensitives;
    vector<bool> sensor_notPlaceSurface; // Only honored for non-sensitive parts (enforced when reading the xml)
    vector<double> sensor_z_offsets;
    vector<double> sensor_xmin;
    vector<double> sensor_xmax;
    vector<double> sensor_ymin;
    vector<double> sensor_ymax;
    string sensor_name;
    vector<string> sensor_names;
    double sensor_width;
    double sensor_length;
    vector<Volume> sensor_volumes;
    Material sensor_material;
    int nSensitivePerModule = 0;
    int nGroupingModules;
  };
  list<module_information> module_information_list;

  // --- Collect module(s) information
  for (xml_coll_t mi(x_det, _U(module)); mi; ++mi) {
    xml_comp_t x_mod = mi;

    module_information m;
    m.name = x_mod.nameStr();

    // Components
    xml_coll_t c_components(x_mod, _U(components));
    for (c_components.reset(); c_components; ++c_components) {
      componentsStruct components;
      components.name = xml_comp_t(c_components).nameStr();
      components.z_offset = xml_comp_t(c_components).z_offset(0);
      components.offset = xml_comp_t(c_components).offset(0);
      xml_coll_t c_component(c_components, _U(component));
      for (c_component.reset(); c_component; ++c_component) {
        xml_comp_t component = c_component;
        double thickness = component.thickness();
        if (thickness == 0.)
          continue; // Skip components with zero thickness
        components.thicknesses.push_back(thickness);
        components.widths.push_back(component.width());
        components.offsets.push_back(component.offset(0));
        components.z_offsets.push_back(component.z_offset(0));
        components.materials.push_back(theDetector.material(component.materialStr()));
        components.viss.push_back(component.visStr());
        components.notPlaceSurface.push_back(getAttrOrDefault(
            component, _Unicode(notPlaceSurface),
            bool(false))); // Don't put a surface for this volume. Only use if volume material is included in sensor
                           // 'other_insensitive_thickness_below'/'other_insensitive_thickness_above'
      }
      m.components_vec.push_back(components);
    }

    // End of stave structures
    xml_coll_t c_endOfStave(x_mod, _U(end_z));
    int iEndOfStave = 0;
    for (c_endOfStave.reset(); c_endOfStave; ++c_endOfStave, ++iEndOfStave) {
      endOfStaveStruct endOfStave;
      endOfStave.z_offset = xml_comp_t(c_endOfStave).z_offset(0);
      endOfStave.offset = xml_comp_t(c_endOfStave).offset(0);
      endOfStave.name = xml_comp_t(c_endOfStave).nameStr();
      vector<double> total_lengths;
      xml_coll_t c_component = xml_coll_t(c_endOfStave, _U(component));
      for (c_component.reset(); c_component; ++c_component) {
        xml_comp_t component = c_component;
        double thickness = component.thickness();
        if (thickness == 0.)
          continue; // Skip components with zero thickness
        endOfStave.thicknesses.push_back(thickness);
        endOfStave.lengths.push_back(component.length());
        endOfStave.offsets.push_back(component.offset(0));
        endOfStave.z_offsets.push_back(component.z_offset(0));
        endOfStave.dxs.push_back(component.dx());
        endOfStave.xs.push_back(component.x());
        total_lengths.push_back(component.length() + component.z_offset(0) + endOfStave.z_offset +
                                component.thickness());

        endOfStave.notPlaceSurface.push_back(getAttrOrDefault(
            component, _Unicode(notPlaceSurface),
            bool(false))); // Don't put a surface for this volume. Only use if volume material is included in sensor
                           // 'other_insensitive_thickness_below'/'other_insensitive_thickness_above'

        Box ele_box = Box(component.width() / 2., component.length() / 2., component.thickness() / 2.);
        Volume ele_vol = Volume(endOfStave.name + _toString(iEndOfStave, "_%d"), ele_box,
                                theDetector.material(component.materialStr()));
        ele_vol.setAttributes(theDetector, x_det.regionStr(), x_det.limitsStr(), component.visStr());

        endOfStave.volumes.push_back(ele_vol);
      }
      endOfStave.max_length = *max_element(
          total_lengths.begin(), total_lengths.end()); // Calculate max. length for stave mother volume size calculation
      m.endOfStaves.push_back(endOfStave);
    }

    // Sensor
    xml_coll_t c_sensor(x_mod, _U(sensor));
    int iSensor = 0;
    m.sensor_offset = xml_comp_t(c_sensor).offset(0);
    m.sensor_material = theDetector.material(xml_comp_t(c_sensor).materialStr());
    m.sensor_thickness = xml_comp_t(c_sensor).thickness();
    m.sensor_z_offset = xml_comp_t(c_sensor).z_offset(0);
    m.sensor_name = xml_comp_t(c_sensor).nameStr("sensor");
    m.nGroupingModules =
        getAttrOrDefault(xml_comp_t(c_sensor), _Unicode(nGroupingModules),
                         int(1)); // Number of modules that are together using the same module id, but different sensor
                                  // ids (to more efficiently use GlobalTrackerReadoutID bits)

    // Try to load sensor components from external include file first
    bool use_include = false;
    dd4hep::xml::Handle_t component_source;
    std::unique_ptr<dd4hep::xml::DocumentHolder> doc;
    try {
      xml_coll_t incl(c_sensor, _U(include));
      if (incl) {
        doc = std::make_unique<dd4hep::xml::DocumentHolder>(
            dd4hep::xml::DocumentHandler().load(incl, incl.attr_value(_U(ref))));
        printout(DEBUG, det_name,
                 "Using sensor description from external file: " + _toString(incl.attr_value(_U(ref))));
        component_source = doc->root();
        use_include = true;
      }
    } catch (...) {
      printout(DEBUG, det_name, "No sensor description from external file found, using inline description instead");
      use_include = false;
    }

    // Either use external include file or inline sensor description
    xml_coll_t c_component =
        use_include ? xml_coll_t(component_source, _U(component)) : xml_coll_t(c_sensor, _U(component));

    for (c_component.reset(); c_component; ++c_component) {
      xml_comp_t component = c_component;
      double sensitive_thickness = getAttrOrDefault(component, _Unicode(thickness),
                                                    m.sensor_thickness); // Take the overall sensor thickness as default

      double insensitive_sensor_below = getAttrOrDefault(component, _Unicode(sensor_insensitive_thickness_below), 0.);
      double insensitive_sensor_above = getAttrOrDefault(component, _Unicode(sensor_insensitive_thickness_above), 0.);

      // Thickness below/above the sensor (not part of sensor) that is insensitive. E.g. stave support structure
      double other_below = getAttrOrDefault(component, _Unicode(other_insensitive_thickness_below), 0.);
      double other_above = getAttrOrDefault(component, _Unicode(other_insensitive_thickness_above), 0.);
      m.nSensitivePerModule += component.isSensitive() ? 1 : 0;

      double z_layer = m.sensor_z_offset + component.z_offset(0); // running z offset within this component

      // 'notPlaceSurface' may only be used for non-sensitive sensor parts: a sensitive volume must
      // carry a surface, otherwise its hits cannot be associated in tracking (DDKalTest)
      bool notPlaceSurface = getAttrOrDefault(component, _Unicode(notPlaceSurface), bool(false));
      if (notPlaceSurface && component.isSensitive()) {
        printout(WARNING, det_name,
                 "notPlaceSurface is not allowed for the sensitive sensor component '" + component.nameStr() +
                     "' - placing the surface anyway");
        notPlaceSurface = false;
      }

      // Lambda function to add the sensitive part of the sensor and the insensitive parts below and above it
      auto addSensorPart = [&](double thickness, bool sensitive, double ins_below, double ins_above,
                               const string& name_suffix) {
        if (thickness == 0.)
          return; // Skip parts with zero thickness
        m.sensor_thicknesses.push_back(thickness);
        m.insensitive_thicknesses_below.push_back(ins_below); // Only non-zero for the sensitive part
        m.insensitive_thicknesses_above.push_back(ins_above); // Only non-zero for the sensitive part
        m.sensor_sensitives.push_back(sensitive);
        m.sensor_notPlaceSurface.push_back(notPlaceSurface);
        m.sensor_xmin.push_back(component.xmin());
        m.sensor_xmax.push_back(component.xmax());
        m.sensor_ymin.push_back(component.ymin());
        m.sensor_ymax.push_back(component.ymax());
        m.sensor_names.push_back(component.nameStr("sensor") + _toString(iSensor, "_%d") + name_suffix);
        m.sensor_z_offsets.push_back(z_layer);
        z_layer += thickness;

        Box ele_box = Box(abs(component.xmax() - component.xmin()) / 2., abs(component.ymax() - component.ymin()) / 2.,
                          thickness / 2.);
        Volume ele_vol = Volume(m.sensor_names.back(), ele_box, m.sensor_material);
        ele_vol.setAttributes(theDetector, x_det.regionStr(), x_det.limitsStr(), component.visStr());
        if (sensitive)
          ele_vol.setSensitiveDetector(sens);
        m.sensor_volumes.push_back(ele_vol);
        iSensor++;
      };

      // Finally add all the sensor parts. The material of the insensitive sensor parts below/above the sensitive part
      // is included in the sensitive sensor part
      addSensorPart(insensitive_sensor_below, false, 0., 0., "_insensitive_below");
      addSensorPart(sensitive_thickness, component.isSensitive(), other_below + insensitive_sensor_below,
                    other_above + insensitive_sensor_above, "");
      addSensorPart(insensitive_sensor_above, false, 0., 0., "_insensitive_above");
    }
    m.sensor_width = *max_element(m.sensor_xmax.begin(), m.sensor_xmax.end()) -
                     *min_element(m.sensor_xmin.begin(), m.sensor_xmin.end());
    m.sensor_length = *max_element(m.sensor_ymax.begin(), m.sensor_ymax.end()) -
                      *min_element(m.sensor_ymin.begin(), m.sensor_ymin.end());
    printout(DEBUG, det_name,
             "Module: " + m.name + ", sensor width: " + to_string(m.sensor_width) +
                 ", sensor length: " + to_string(m.sensor_length));
    module_information_list.push_back(m);
  }

  vector<int> sides = {1};
  if (reflect) {
    sides.push_back(-1);
  }

  double endOfStave_max_length = 0.0;
  for (const auto& m : module_information_list) {
    for (const auto& endOfStave : m.endOfStaves) {
      endOfStave_max_length = std::max(endOfStave_max_length, endOfStave.max_length);
    }
  }

  // Component volumes, shared by all staves built from the same module and with the same length.
  // Key: module name, index in components_vec, index of the volume in the component, stave length
  map<tuple<string, size_t, int, double>, Volume> component_volumes;

  printout(INFO, det_name, "Building of detector ...");
  int nLayers = 0;
  for (auto& side : sides) {
    string side_name = _toString(side, "side%d");

    Assembly side_assembly(side_name);
    pv = envelope.placeVolume(side_assembly);
    pv.addPhysVolID("side", side);

    DetElement sideDE(sdet, side_name, side);
    sideDE.setPlacement(pv);

    for (xml_coll_t li(x_det, _U(layer)); li; ++li) {
      xml_comp_t x_layer(li);

      if (x_layer.attr<bool>(_Unicode(ignore), false))
        continue; // Skip layers marked to be ignored. This can be used for example to easily switch
                  // off layers that are outside the envelopes of the detector
      else
        nLayers++;

      int layer_id = x_layer.id();
      double rmin = x_layer.rmin();
      double rmax = x_layer.rmax();
      double dr = x_layer.dr(0);
      double z = x_layer.z();
      double layer_dz = x_layer.dz(0);
      int nPetals = x_layer.attr<int>(
          _Unicode(nphi), 1); // If no nphi is given for the layer, one does not build petals but instead looks for the
                              // nphi attribute within the stave, creating a ring-like structure
      double phiTot = x_layer.attr<double>(_Unicode(phiTot), 2. * M_PI); // Option to not use full 2*Pi for a layer
      double phi0_layer = x_layer.phi0(0);
      double reflect_rot = x_layer.attr<double>(_Unicode(reflect_rot), 0.0);

      string disk_name = _toString(layer_id, "layer%d");

      // Either use assembly or volume, depending on whether motherVolThickness is given
      PlacedVolume whole_disk_volume_placed;
      Volume whole_disk_volume_v;
      Assembly whole_disk_volume_a;
      double disk_motherVolThickness = getAttrOrDefault(x_layer, _Unicode(motherVolThickness), double(0.0));
      if (disk_motherVolThickness > 0.0) {
        Tube whole_disk_tube = Tube(rmin, rmax, disk_motherVolThickness / 2.);
        whole_disk_volume_v = Volume(disk_name, whole_disk_tube, theDetector.material("Air"));
        whole_disk_volume_v.setVisAttributes(theDetector, x_layer.visStr());
        whole_disk_volume_placed = side_assembly.placeVolume(
            whole_disk_volume_v, Position(0.0, 0.0, (z + disk_motherVolThickness / 2.) * side));
      } else {
        //// Use just assembly to avoid overlap between disk volume and other volumes
        whole_disk_volume_a = Assembly(disk_name);
        whole_disk_volume_placed = side_assembly.placeVolume(whole_disk_volume_a, Position(0.0, 0.0, z * side));
      }

      whole_disk_volume_placed.addPhysVolID("layer", layer_id);

      DetElement diskDE(sideDE, disk_name, layer_id);
      diskDE.setPlacement(whole_disk_volume_placed);

      int iDetElementInsensitive =
          0; // Counter for the number of insensitive DetElements, used to give unique IDs/names

      // Create an insensitive DetElement with a unique name/id, attached to the given placement
      auto makeInsensitiveDE = [&](DetElement& parent, const string& name, const PlacedVolume& placement) {
        DetElement de(parent, name + _toString(iDetElementInsensitive, "_ins%d"), iDetElementInsensitive);
        de.setPlacement(placement);
        iDetElementInsensitive++;
        return de;
      };
      // Push a helper plane surface onto a DetElement's surface list
      auto pushHelperPlane = [](DetElement& de, const Volume& vol, double thickness) {
        volSurfaceList(de)->push_back(VolPlane(vol, SurfaceType::Helper, thickness / 2., thickness / 2.,
                                               Vector3D(1., 0., 0.), Vector3D(0., 1., 0.), Vector3D(0., 0., 1.)));
      };

      int iModule_tot = 0;
      for (int iPetal = 0; iPetal < nPetals; iPetal++) {
        string petal_name = _toString(iPetal, "petal%d");
        Assembly petal_assembly(petal_name);
        if (disk_motherVolThickness > 0.)
          pv = whole_disk_volume_v.placeVolume(petal_assembly, Position(0., 0., -disk_motherVolThickness / 2. * side));
        else
          pv = whole_disk_volume_a.placeVolume(petal_assembly);
        // DetElement for the petal. dd4hep computes a DetElement's world transform from its
        // DetElement parents only, so the DetElement tree must mirror the volume tree: without
        // this petal DetElement, the transforms of everything placed inside the petal would miss
        // the petal placement in the disk.
        DetElement petalDE(diskDE, disk_name + "_" + petal_name, iPetal);
        petalDE.setPlacement(pv);

        int iStave = 0;
        for (xml_coll_t ri(x_layer, _U(stave)); ri; ++ri, ++iStave) { // Loop over all kinds of staves within one layer
          xml_comp_t x_stave = ri;

          int nmodules = x_stave.nmodules();
          double r_stave = x_stave.r();
          double z_offset = x_stave.z_offset(0);
          double stave_dz = x_stave.dz(0);
          double step = x_stave.step(); // Spacing of modules
          string moduleStr = x_stave.moduleStr();
          double phi0_stave = x_stave.phi0(0);
          double stave_offset = x_stave.offset(0);               // Offset of stave in r-phi
          int stave_nphi = x_stave.attr<int>(_Unicode(nphi), 1); // To create a ring-like structure within a layer
          bool stave_ignore = x_stave.attr<bool>(_Unicode(ignore), false);
          if (stave_ignore)
            continue; // Skip staves marked to be ignored. This can be used for example to easily switch
                      // off staves that are outside the envelopes of the detector

          assert(!(stave_nphi > 1 && nPetals > 1)); // nPetals > 1 and stave_nphi > 1 cannot be used simultaneously

          for (int stave_nphi_i = 0; stave_nphi_i < stave_nphi; stave_nphi_i++) {
            double phi = phiTot / nPetals * iPetal + phiTot / stave_nphi * stave_nphi_i + phi0_layer + phi0_stave +
                         (side == -1 ? reflect_rot : 0.0);
            double z_alternate = ((iPetal + stave_nphi_i) % 2 == 0)
                                     ? 0.0
                                     : layer_dz; // Have every second petal (nPetals > 1) or stave (stave_nphi > 1)
                                                 // shifted in z to create a staggered structure in z

            // Use the correct module
            auto m = *find_if(module_information_list.cbegin(), module_information_list.cend(),
                              [&moduleStr](const module_information& module) { return module.name == moduleStr; });

            // Place all components
            RotationZYX rot(phi, 0, 0);
            double stave_length = nmodules * m.sensor_length + (nmodules - 1) * step;
            double r = rmin + m.sensor_width / 2.0 + r_stave + ((iPetal % 2 == 0) ? 0.0 : dr);

            double x_pos = r * cos(phi) - stave_offset * sin(phi);
            double y_pos = r * sin(phi) + stave_offset * cos(phi);
            double z_pos = z_alternate + z_offset;
            if (side == -1) {
              z_pos = -z_pos;
            }
            Position stave_pos = Position(x_pos, y_pos, z_pos);

            string stave_name = petal_name + _toString(iStave, "_stave%d");

            PlacedVolume whole_stave_volume_placed;
            Volume whole_stave_volume_v;
            Assembly whole_stave_volume_a;
            double stave_motherVolThickness = getAttrOrDefault(x_stave, _Unicode(motherVolThickness), double(0.0));
            double stave_motherVolWidth = getAttrOrDefault(x_stave, _Unicode(motherVolWidth), double(0.0));
            bool hasStaveMother = stave_motherVolThickness > 0.0 && stave_motherVolWidth > 0.0;
            if (hasStaveMother) {
              Box whole_stave_box = Box(stave_motherVolWidth / 2., (stave_length + 2. * endOfStave_max_length) / 2.,
                                        stave_motherVolThickness / 2.);
              whole_stave_volume_v = Volume(stave_name, whole_stave_box, theDetector.material("Air"));
              whole_stave_volume_v.setVisAttributes(theDetector, x_stave.visStr(x_det.visStr()));
              whole_stave_volume_placed = petal_assembly.placeVolume(
                  whole_stave_volume_v,
                  Transform3D(rot, stave_pos + Position(0.0, 0.0, stave_motherVolThickness / 2. * side)));
            } else {
              //// Use just assembly to avoid overlap between stave volume and other volumes
              whole_stave_volume_a = Assembly(stave_name);
              whole_stave_volume_placed = petal_assembly.placeVolume(whole_stave_volume_a, Transform3D(rot, stave_pos));
            }
            // DetElement for the stave (child of the petal DetElement), mirroring the volume tree.
            // The phi suffix keeps the name unique when stave_nphi > 1 reuses stave_name.
            DetElement staveDE(petalDE, stave_name + _toString(stave_nphi_i, "_phi%d"), iStave);
            staveDE.setPlacement(whole_stave_volume_placed);
            // Place a volume either in the stave mother volume (if defined) or in the stave assembly
            auto placeInStave = [&](auto&& vol, auto&& t) -> PlacedVolume {
              return hasStaveMother ? whole_stave_volume_v.placeVolume(vol, t)
                                    : whole_stave_volume_a.placeVolume(vol, t);
            };
            // Place components
            for (size_t iComponent = 0; iComponent < m.components_vec.size(); iComponent++) {
              const auto& component = m.components_vec[iComponent];
              Assembly component_assembly(component.name);
              pv = placeInStave(component_assembly, Position(0.0, 0.0, -stave_motherVolThickness / 2. * side));
              // DetElement for the component assembly (child of the stave DetElement), so that the
              // component DetElements below have a DetElement parent whose volume is their mother volume
              DetElement componentAssemblyDE(staveDE, stave_name + "_" + component.name, iStave);
              componentAssemblyDE.setPlacement(pv);

              for (int i = 0; i < int(component.thicknesses.size()); i++) {
                x_pos = component.offset + component.offsets[i];
                y_pos = 0.0;
                z_pos = component.z_offset + component.z_offsets[i] + component.thicknesses[i] / 2.;
                if (side == -1) {
                  z_pos = -z_pos;
                }
                Position pos(x_pos, y_pos, z_pos);

                // Staves can have different lengths: build the volume once per length
                auto [it, inserted] = component_volumes.try_emplace({m.name, iComponent, i, stave_length});
                Volume& ele_vol = it->second;
                if (inserted) {
                  Box ele_box = Box(component.widths[i] / 2., stave_length / 2., component.thicknesses[i] / 2.);
                  ele_vol = Volume(component.name + _toString(i, "_%d"), ele_box, component.materials[i]);
                  ele_vol.setAttributes(theDetector, x_det.regionStr(), x_det.limitsStr(), component.viss[i]);
                }

                pv = component_assembly.placeVolume(ele_vol, pos);

                if (!component.notPlaceSurface[i]) {
                  DetElement componentDE =
                      makeInsensitiveDE(componentAssemblyDE,
                                        disk_name + "_" + stave_name + "_" + component.name + _toString(i, "_%d"), pv);
                  pushHelperPlane(componentDE, ele_vol, component.thicknesses[i]);
                }
              }
              component_assembly->GetShape()->ComputeBBox();
            }

            // Place end of stave structures
            int iEndOfStave = 0;
            for (auto& endOfStave : m.endOfStaves) {
              Assembly endOfStave_assembly(endOfStave.name + _toString(iEndOfStave, "_%d"));
              pv = placeInStave(endOfStave_assembly, Position(0.0, 0.0, -stave_motherVolThickness / 2. * side));
              // DetElement for the end-of-stave assembly (child of the stave DetElement)
              DetElement endOfStaveAssemblyDE(staveDE, stave_name + "_" + endOfStave.name, iStave);
              endOfStaveAssemblyDE.setPlacement(pv);

              for (int i = 0; i < int(endOfStave.thicknesses.size()); i++) {
                x_pos = endOfStave.offset + endOfStave.offsets[i];
                y_pos = endOfStave.xs[i] > 0 ? stave_length / 2. + endOfStave.lengths[i] / 2. + endOfStave.dxs[i]
                                             : -(stave_length / 2. + endOfStave.lengths[i] / 2. + endOfStave.dxs[i]);
                z_pos = endOfStave.z_offset + endOfStave.z_offsets[i] + endOfStave.thicknesses[i] / 2.;

                if (side == -1) {
                  z_pos = -z_pos;
                }
                Position pos(x_pos, y_pos, z_pos);

                pv = endOfStave_assembly.placeVolume(endOfStave.volumes[i], pos);
                iEndOfStave++;

                if (!endOfStave.notPlaceSurface[i]) {
                  DetElement endOfStaveDE =
                      makeInsensitiveDE(endOfStaveAssemblyDE,
                                        disk_name + "_" + stave_name + "_" + endOfStave.name + _toString(i, "_%d"), pv);
                  pushHelperPlane(endOfStaveDE, endOfStave.volumes[i], endOfStave.thicknesses[i]);
                }
              }
              endOfStave_assembly->GetShape()->ComputeBBox();
            }

            // Place sensor
            for (int iModule = 0; iModule < nmodules; iModule++) {
              int iModule_VolID =
                  int(iModule_tot / m.nGroupingModules); // To more efficiently use GlobalTrackerReadoutID bits, use the
                                                         // same module id for every nGroupingModules modules and
                                                         // distinguish them by the sensor id instead
              string module_name = stave_name + "_" + m.sensor_name + _toString(iModule_tot, "_module%d");
              Assembly module_assembly(module_name);

              pv = placeInStave(module_assembly, Position(0.0, 0.0, -stave_motherVolThickness / 2. * side));

              pv.addPhysVolID("module", iModule_VolID);
              DetElement moduleDE(staveDE, module_name, iModule_tot);
              moduleDE.setPlacement(pv);

              int iSensitive = iModule_tot % m.nGroupingModules *
                               m.nSensitivePerModule; // To more efficiently use GlobalTrackerReadoutID bits, use the
                                                      // same module id for every nGroupingModules modules and
                                                      // distinguish them by the sensor id instead
              for (int i = 0; i < int(m.sensor_volumes.size()); i++) {
                double z_alternate_module = (iModule % 2 == 0) ? 0.0 : stave_dz;
                // For staves with sensors on both z faces (stave_dz != 0), odd modules are displaced
                // by stave_dz (z_alternate_module); the stack keeps its orientation
                x_pos = m.sensor_offset;
                y_pos = -stave_length / 2. + m.sensor_length / 2. + iModule * m.sensor_length + iModule * step;
                z_pos = z_alternate_module + m.sensor_z_offsets[i] + m.sensor_thicknesses[i] / 2.;
                if (side == -1) {
                  z_pos = -z_pos;
                }
                Position pos(x_pos, y_pos, z_pos);

                x_pos = m.sensor_xmin[i] + abs(m.sensor_xmax[i] - m.sensor_xmin[i]) / 2.;
                y_pos = m.sensor_ymin[i] + abs(m.sensor_ymax[i] - m.sensor_ymin[i]) / 2.;
                z_pos = 0;
                Position pos_i(x_pos, y_pos, z_pos);

                pv = module_assembly.placeVolume(m.sensor_volumes[i], pos + pos_i);

                double surf_li = m.sensor_thicknesses[i] / 2. + m.insensitive_thicknesses_below[i];
                double surf_lo = m.sensor_thicknesses[i] / 2. + m.insensitive_thicknesses_above[i];
                // The surface normal is always +z. 'above' is towards +z for the modules on the front face of the stave
                // on the +z side, but towards -z for the modules on the back face (the stack keeps its orientation, so
                // e.g. the stave support is below them) and for the -z side (positions are mirrored in z)
                const bool backFace = (iModule % 2 != 0) && stave_dz != 0.;
                if (backFace != (side == -1)) {
                  std::swap(surf_li, surf_lo);
                }
                SurfaceType type = m.sensor_sensitives[i] ? SurfaceType::Sensitive : SurfaceType::Helper;
                VolPlane surf(m.sensor_volumes[i], type, surf_li, surf_lo, Vector3D(1., 0., 0.), Vector3D(0., 1., 0.),
                              Vector3D(0., 0., 1.));

                if (m.sensor_sensitives[i]) { // sensitive: always keep DetElement and register surface on it
                  string sensor_name = module_name + _toString(iSensitive, "_sensor%d");
                  pv.addPhysVolID("sensor", iSensitive);
                  DetElement sensorDE(moduleDE, sensor_name, iSensitive);
                  sensorDE.setPlacement(pv);
                  volSurfaceList(sensorDE)->push_back(surf);
                  iSensitive++;
                } else if (!m.sensor_notPlaceSurface[i] &&
                           std::string(m.sensor_volumes[i].name()).find("above") == std::string::npos &&
                           std::string(m.sensor_volumes[i].name()).find("below") == std::string::npos) {
                  // Don't add surfaces for 'below' or 'above' sensor elements, as they are already accounted for
                  // using other_insensitive_thickness_above/below, and skip parts with notPlaceSurface (only allowed
                  // for non-sensitive parts)
                  DetElement sensorDE = makeInsensitiveDE(moduleDE, module_name + "_" + m.sensor_volumes[i].name(), pv);
                  volSurfaceList(sensorDE)->push_back(surf);
                }
              }
              iModule_tot++;
              module_assembly->GetShape()->ComputeBBox();
            }
            if (!hasStaveMother) {
              whole_stave_volume_a->GetShape()->ComputeBBox();
            }
          }
        }
        petal_assembly->GetShape()->ComputeBBox();
      }
      if (disk_motherVolThickness <= 0.0) {
        whole_disk_volume_a->GetShape()->ComputeBBox();
      }
    }
    side_assembly->GetShape()->ComputeBBox();
  }

  if (nLayers > 0) {
    sdet.setAttributes(theDetector, envelope, x_det.regionStr(), x_det.limitsStr(), x_det.visStr());
    pv.addPhysVolID("system", x_det.id());
  } else {
    printout(WARNING, det_name,
             "No layer found for this detector. Did you ignore all layers using 'ignore' in layer definition?");
  }

  printout(INFO, det_name, "Building of detector successfully completed");

  return sdet;
}

DECLARE_DETELEMENT(VertexEndcap_detailed_o1_v04, create_detector)