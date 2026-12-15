//**************************************************************************
// \file    Grainita_ECAL_Barrel_v02.cpp
// \brief:  Grainita ECAL full detector geometry, with pointing structure
// \author: Fangyi Guo (fangyi.guo@cern.ch) start from DD4HEP tutorial in
//          DRD Calo (https://github.com/DRDCalo/DD4hepTutorials)
// \date:   April 2026
//**************************************************************************

// Includers from DD4hep
#include "DD4hep/Printout.h"
#include "DDRec/DetectorData.h"
#include "DDRec/Vector3D.h"
#include "XML/Utilities.h"
#include "detectorSegmentations/FCCSWGridPhiTheta_k4geo.h"
#include "DDSegmentation/SegmentationParameter.h"
#include <DD4hep/DetFactoryHelper.h>

#include <algorithm>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

using namespace dd4hep;
using dd4hep::rec::LayeredCalorimeterData;

// Build geometry
//
static Ref_t create_detector(Detector& description, xml_h e, SensitiveDetector sens) {
  std::cout << "--> Grainita_ECAL_Barrel_v02::create_detector() start" << std::endl;

  // Get info from the xml file
  //
  sens.setType("calorimeter");
  xml_det_t x_det = e;
  std::string det_name = x_det.nameStr();
  std::cout << "--> Going to create " << det_name << ", with ID: " << x_det.id() << std::endl;

  // Define readout: angular grid of the phi-theta segmentation, for the cell sizes of LayeredCalorimeterData
  const auto* grid =
      dynamic_cast<const DDSegmentation::FCCSWGridPhiTheta_k4geo*>(sens.readout().segmentation().segmentation());
  if (!grid)
    dd4hep::except("Grainita_ECAL_Barrel_v02", "Readout segmentation must derive from FCCSWGridPhiTheta_k4geo");

  // Define material
  Material air(description.material("Air"));
  Material MatCarbonfiber(description.material("CarbonFiber"));
  Material MatCrystal(description.material(x_det.attr<std::string>(_U(material))));

  // Detector global size, read from the <detector> element (no global constants):
  //   <dimensions rmin rmax zhalf nphi nz theta_edges/>   rmin: inner radius, rmax: maximum allowed outer radius,
  //                                           zhalf: inner half length, nphi / nz: phi sectors / z modules
  //   theta_edges: theta of the internal module edges at the crystal front face, increasing (number of modules - 1 values)
  //   nz: number of modules with equal theta steps. Give either theta_edges or nz.
  //   <crystal thickness/> <backspace thickness/> <frame thickness/> <wall thickness/> <tilt angle/>
  xml_dim_t x_dim = x_det.dimensions();
  double innerR = x_dim.rmin();
  double outerR_ref = x_dim.rmax();
  double crystal_thick = xml_comp_t(x_det.child(_Unicode(crystal))).thickness();
  double back_space = xml_comp_t(x_det.child(_Unicode(backspace))).thickness();
  double halfZ = x_dim.zhalf();
  int nSec_phi = x_dim.nphi();
  // Theta division: either the internal module edges (theta_edges) or the number of equal theta steps (nz)
  std::vector<double> theta_edges;
  const bool has_theta_edges = x_dim.hasAttr(_Unicode(theta_edges));
  if (has_theta_edges == x_dim.hasAttr(_Unicode(nz)))
    dd4hep::except("Grainita_ECAL_Barrel_v02", "Give either theta_edges or nz in <dimensions>");
  if (has_theta_edges) {
    std::istringstream iss(x_dim.attr<std::string>(_Unicode(theta_edges)));
    for (std::string tok; iss >> tok;)
      theta_edges.push_back(dd4hep::_toDouble(tok));
  }
  int nModule_z = has_theta_edges ? static_cast<int>(theta_edges.size()) + 1 : x_dim.attr<int>(_Unicode(nz));

  double Cframe_thick = xml_comp_t(x_det.child(_Unicode(frame))).thickness();
  double Cseg_thick = xml_comp_t(x_det.child(_Unicode(wall))).thickness();
  double module_tilt = xml_dim_t(x_det.child(_Unicode(tilt))).angle();

  // auto fiber_r = description.constant<double>("FiberRadius");
  // auto cladding_thick = description.constant<double>("CladdingThickness");
  // auto fiber_pitch = description.constant<double>("FiberPitchSize");

  double dphi_sec = 2 * M_PI / nSec_phi;
  double outerR = (innerR + crystal_thick + back_space + 2 * Cframe_thick) / cos(dphi_sec / 2.);
  std::cout << "  -- Dimension: inner R " << innerR << ", outer R " << outerR << ", inner half Z " << halfZ
            << std::endl;
  std::cout << "     Z segmentation: " << nModule_z << ", Phi segmentation: " << nSec_phi << std::endl;

  /*
  Calculate the shift from phi direction tilt.
   Note: The tilt works on the outer vertex.
   The section of sector in phi-plane is defined with 4 points (in R-theta coordinate):
      Inner: A(Rin, -dphi_sec/2.),  D(Rin, dphi_sec/2.)
      Original outer withouth tilt: (Rout, -dphi_sec/2.), (Rout, dphi_sec/2.)
      Outer with tilt: B(Rout, -dphi_sec/2. + tilt), C(Rout, dphi_sec/2. + tilt)
   BUT this gives non-parallel inner and outer surface. We force the outer surface be parallel with inner surface
   in the plane of x=Rout*cos(dphi_sec/2.).
      (in x-y coordinate)
      B' (Rout*cos(dphi_sec/2.), y_B'), C'(Rout*cos(dphi_sec/2.), y_C')
   where B' and C' are from extending AB and DC to x=Rout*cos(dphi_sec/2.) plane.
   To get y_B' and y_C', we calculated the function of AB and DC.

          \
       \   \ /|C'
        \  // |
         \//  |
        D |   |
          |   |
         A --- B'
  */

  // Slope and intercept of line AB
  double tmp_slope1 = -(outerR * sin(dphi_sec / 2. - module_tilt) - innerR * tan(dphi_sec / 2.)) /
                      (outerR * cos(dphi_sec / 2. - module_tilt) - innerR);
  double tmp_intercept1 = -innerR * tan(dphi_sec / 2) - innerR * tmp_slope1;

  // Slope and intercept of line DC
  double tmp_slope2 = (outerR * sin(dphi_sec / 2 + module_tilt) - innerR * tan(dphi_sec / 2)) /
                      (outerR * cos(dphi_sec / 2 + module_tilt) - innerR);
  double tmp_intercept2 = innerR * tan(dphi_sec / 2) - innerR * tmp_slope2;

  // Calculate the shift regarding to the non-tilt point (Rout, +-dphi_sec/2.).
  double shift_phi_neg =
      fabs(fabs(tmp_slope1 * outerR * cos(dphi_sec / 2.) + tmp_intercept1) - outerR * sin(dphi_sec / 2.));
  double shift_phi_pos =
      fabs(fabs(tmp_slope2 * outerR * cos(dphi_sec / 2.) + tmp_intercept2) - outerR * sin(dphi_sec / 2.));

  std::cout << "-- Consider a tilt angle in phi to avoid pointing cracks. Tilt angle (in deg): "
            << module_tilt * 180. / TMath::Pi() << ", in rad: " << module_tilt << std::endl;
  std::cout << "Input vars: Rin " << innerR << ", Rout " << outerR << ", phi " << dphi_sec / 2. << ", delta "
            << module_tilt << std::endl;
  std::cout << "  Calculate the new boundary lines: " << std::endl;
  std::cout << "    in -y side: k = " << tmp_slope1 << ", b = " << tmp_intercept1 << std::endl;
  std::cout << "    in +y side: k = " << tmp_slope2 << ", b = " << tmp_intercept2 << std::endl;
  std::cout << "  Calculated +y direction shift: " << shift_phi_pos << std::endl;
  std::cout << "  Calculated -y direction shift: " << shift_phi_neg << std::endl;
  // The two barrel end walls at +- z are not tilted (they point to the IP). 
  double halfZ_out = outerR * cos(dphi_sec / 2.) / tan(atan(innerR / halfZ));
  double tilt_rad = atan((outerR * sin(dphi_sec / 2.) + shift_phi_pos) / (outerR * cos(dphi_sec / 2.)));
  std::cout << "  halfZ out = " << outerR * cos(dphi_sec / 2.) << " / tan(" << atan(innerR / halfZ) << ") "
            << std::endl;
  outerR = sqrt(pow(outerR * cos(dphi_sec / 2.), 2) + pow((outerR * sin(dphi_sec / 2.) + shift_phi_pos), 2));
  std::cout << "  Outer radius and halfZ considering this: " << outerR << ", " << halfZ_out << std::endl;

  if (outerR > outerR_ref)
    dd4hep::except("Grainita_ECAL_Barrel_v02",
                   "Calculated outerR (%g) is larger than reference OuterRadius (%g), Exit geometry construction",
                   outerR, outerR_ref);

  // Create the geometry
  DetElement ECAL(det_name, x_det.id());
  dd4hep::xml::setDetectorTypeFlag(e, ECAL);
  Volume worldVol = description.pickMotherVolume(ECAL);

  // Calorimeter dimensions used by reconstruction and extrapolation tools.
  // One physical crystal layer, described as one layer per readout rho bin for the reconstruction.
  auto* caloData = new LayeredCalorimeterData;
  caloData->layoutType = LayeredCalorimeterData::BarrelLayout;
  caloData->inner_symmetry = nSec_phi;
  caloData->outer_symmetry = nSec_phi;
  caloData->inner_phi0 = 0.;
  caloData->outer_phi0 = 0.;
  caloData->gap0 = 2. * Cseg_thick;
  caloData->gap1 = 2. * Cseg_thick;
  caloData->gap2 = 0.;
  caloData->extent[0] = innerR;
  caloData->extent[1] = outerR;
  caloData->extent[2] = 0.;
  caloData->extent[3] = halfZ; // half length of the inner (front) surface
  caloData->extent[4] = 0.;
  caloData->extent[5] = 0.;

  // One layer per readout rho bin, so that cellID rho = i <-> layers[i].
  // Rho bin edges are depths from the front cylinder (offset_R) along the IP ray; they are used here as radial depths,
  // i.e. exact at theta = 90 deg, and clipped to the crystal. The inner frame belongs to the first layer, the back
  // space and outer frame to the last. Without rho bins one layer covers the whole crystal.
  // DDRec convention: distance is the innermost face of the layer and distance + inner_thickness the centre of its
  // sensitive part.
  const auto* seg = sens.readout().segmentation().segmentation();
  const double rho_offset =
      dynamic_cast<const DDSegmentation::TypedSegmentationParameter<double>*>(seg->parameter("offset_R"))->typedValue();
  if (std::fabs(rho_offset - innerR) > 1e-6 * dd4hep::mm)
    dd4hep::except("Grainita_ECAL_Barrel_v02", "Readout offset_R (%g) must equal the inner radius (%g)", rho_offset,
                   innerR);
  std::vector<double> rho_edges =
      dynamic_cast<const DDSegmentation::TypedSegmentationParameter<std::vector<double>>*>(seg->parameter("rho_bins"))
          ->typedValue();
  if (rho_edges.size() < 2)
    rho_edges = {Cframe_thick, Cframe_thick + crystal_thick};
  for (auto& edge : rho_edges)
    edge = std::clamp(edge, Cframe_thick, Cframe_thick + crystal_thick);

  const double total_thick = Cframe_thick + crystal_thick + back_space + Cframe_thick;
  const std::size_t nLayers = rho_edges.size() - 1;
  for (std::size_t i = 0; i < nLayers; ++i) {
    const bool first = (i == 0), last = (i + 1 == nLayers);
    const double sens_thick = rho_edges[i + 1] - rho_edges[i];
    if (sens_thick <= 0.)
      dd4hep::except("Grainita_ECAL_Barrel_v02", "Rho bin %zu does not overlap with the crystal", i);
    const double layer_front = first ? 0. : rho_edges[i];
    const double layer_back = last ? total_thick : rho_edges[i + 1];
    const double sens_centre = 0.5 * (rho_edges[i] + rho_edges[i + 1]);

    LayeredCalorimeterData::Layer layer;
    layer.distance = innerR + layer_front;
    layer.absorberThickness = 0.;
    layer.inner_thickness = sens_centre - layer_front;
    layer.outer_thickness = layer_back - sens_centre;
    layer.sensitive_thickness = sens_thick;
    // Cell sizes (length) at the sensitive centre, theta = 90 deg: cellSize0 along theta, cellSize1 along phi.
    // Away from 90 deg the theta size grows as 1 / sin(theta), since the segmentation is angular.
    layer.cellSize0 = (innerR + sens_centre) * grid->gridSizeTheta();
    layer.cellSize1 = (innerR + sens_centre) * grid->gridSizePhi();
    layer.inner_nRadiationLengths =
        sens_thick / 2. / MatCrystal.radLength() + (first ? Cframe_thick / MatCarbonfiber.radLength() : 0.);
    layer.outer_nRadiationLengths =
        sens_thick / 2. / MatCrystal.radLength() +
        (last ? back_space / air.radLength() + Cframe_thick / MatCarbonfiber.radLength() : 0.);
    layer.inner_nInteractionLengths =
        sens_thick / 2. / MatCrystal.intLength() + (first ? Cframe_thick / MatCarbonfiber.intLength() : 0.);
    layer.outer_nInteractionLengths =
        sens_thick / 2. / MatCrystal.intLength() +
        (last ? back_space / air.intLength() + Cframe_thick / MatCarbonfiber.intLength() : 0.);
    caloData->layers.push_back(layer);
    std::cout << "  -- LayeredCalorimeterData layer " << i << ": distance " << layer.distance << ", sensitive centre "
              << innerR + sens_centre << ", sensitive thickness " << sens_thick << ", X0 in/out "
              << layer.inner_nRadiationLengths << "/" << layer.outer_nRadiationLengths << std::endl;
  }

  // Assembly instead of an envelope tube, so that the endcaps can extend into the barrel radial range
  // beyond the (conical) barrel ends without overlapping an air envelope.
  Assembly EcalBarrelVol("EcalBarrel");
  // EcalBarrelVol.setVisAttributes(description, "CaloVis");

  // ====== Carbon fiber frame as supporting, at inner and outer of barrel. ====== //
  PolyhedraRegular innerFrame(nSec_phi, -dphi_sec / 2., innerR, innerR + Cframe_thick, 2 * halfZ);
  Volume innerFrame_vol("InnerCarbonFrame", innerFrame, MatCarbonfiber);

  PolyhedraRegular outerFrame(nSec_phi, tilt_rad, outerR * cos(dphi_sec / 2.) - Cframe_thick,
                              outerR * cos(dphi_sec / 2.), 2 * halfZ_out);
  Volume outerFrame_vol("outerCarbonFrame", outerFrame, MatCarbonfiber);

  innerFrame_vol.setVisAttributes(description, "CarbonFrameVis");
  outerFrame_vol.setVisAttributes(description, "CarbonFrameVis");
  EcalBarrelVol.placeVolume(innerFrame_vol);
  EcalBarrelVol.placeVolume(outerFrame_vol);

  // ======== Define a sector (backspace is included in sector)======== //
  double innerR_sector = innerR + Cframe_thick;
  double outerR_sector = (innerR_sector + crystal_thick + back_space) / cos(dphi_sec / 2.);

  // Sector end faces follow the untilted end walls (pointing to the IP).
  halfZ_out = outerR_sector * cos(dphi_sec / 2.) / tan(atan(innerR_sector / halfZ));
  std::cout << "  halfZ out = " << outerR_sector * cos(dphi_sec / 2.) << " / tan(" << atan(innerR_sector / halfZ)
            << ") = " << halfZ_out << std::endl;

  // Sector inner and outer width
  double inner_width_neg = fabs(tmp_slope1 * innerR_sector + tmp_intercept1);
  double inner_width_pos = fabs(tmp_slope2 * innerR_sector + tmp_intercept2);
  double outer_width_neg = fabs(tmp_slope1 * outerR_sector * cos(dphi_sec / 2.) + tmp_intercept1);
  double outer_width_pos = fabs(tmp_slope2 * outerR_sector * cos(dphi_sec / 2.) + tmp_intercept2);

  std::cout << std::endl;
  std::cout << "  Calculate the new boundary lines in Sector: " << std::endl;
  std::cout << "    in -y side: k = " << tmp_slope1 << ", b = " << tmp_intercept1 << std::endl;
  std::cout << "    in +y side: k = " << tmp_slope2 << ", b = " << tmp_intercept2 << std::endl;
  std::cout << "  Calculated +y direction shift: " << shift_phi_pos << std::endl;
  std::cout << "  Calculated -y direction shift: " << shift_phi_neg << std::endl;

  double vertices_sector[16] = {
      halfZ,      inner_width_pos,  halfZ,      -inner_width_neg,
      -halfZ,     -inner_width_neg, -halfZ,     inner_width_pos,

      halfZ_out,  outer_width_pos,  halfZ_out,  -outer_width_neg,
      -halfZ_out, -outer_width_neg, -halfZ_out, outer_width_pos,
  };

  EightPointSolid Sector("Sector", (crystal_thick + back_space) / 2., vertices_sector);
  Volume Sector_vol("sector_vol", Sector, air);
  Sector_vol.setVisAttributes(description, "CaloVis");

  /// ------ Define module along Z axis ------  ///
  if (has_theta_edges) {
    // The two end edges follow from the detector dimensions
    theta_edges.insert(theta_edges.begin(), atan(innerR_sector / halfZ));
    theta_edges.push_back(M_PI - atan(innerR_sector / halfZ));
    for (int i = 0; i < nModule_z; i++)
      if (theta_edges[i + 1] <= theta_edges[i])
        dd4hep::except("Grainita_ECAL_Barrel_v02", "theta_edges must be increasing, between %g and %g deg",
                       theta_edges.front() / dd4hep::deg, theta_edges.back() / dd4hep::deg);
  } else {
    // Equal theta steps
    const double theta_min = atan(innerR_sector / halfZ);
    const double theta_module = (M_PI - theta_min - theta_min) / nModule_z;
    for (int i = 0; i <= nModule_z; i++)
      theta_edges.push_back(theta_min + i * theta_module);
  }
  for (int iz = 0; iz < nModule_z; iz++) {

    double theta_min_module = theta_edges[iz];
    double theta_max_module = theta_edges[iz + 1];
    // Internal walls are tilted towards larger |cos(theta)|; the two barrel end walls are not tilted.
    double tilt_min = (iz == 0) ? 0. : (theta_min_module < M_PI / 2. ? -module_tilt : module_tilt);
    double tilt_max = (iz == nModule_z - 1) ? 0. : (theta_max_module < M_PI / 2. ? -module_tilt : module_tilt);
    double tilt_min_local = atan((outerR_sector * cos(dphi_sec / 2.) - innerR_sector) /
                                 (outerR_sector * cos(dphi_sec / 2.) / tan(theta_min_module + tilt_min) -
                                  innerR_sector / tan(theta_min_module)));
    double tilt_max_local = atan((outerR_sector * cos(dphi_sec / 2.) - innerR_sector) /
                                 (outerR_sector * cos(dphi_sec / 2.) / tan(theta_max_module + tilt_max) -
                                  innerR_sector / tan(theta_max_module)));

    //std::cout << "Module #" << iz << " Geometry parameters: " << std::endl;
    //std::cout << "Sector outerR - innerR = " << (outerR_sector * cos(dphi_sec / 2.) - innerR_sector);
    //std::cout << ", width (min) = "
    //          << fabs(outerR_sector * cos(dphi_sec / 2.) / tan(theta_min_module + tilt_min) -
    //                  innerR_sector / tan(theta_min_module));
    //std::cout << ", width (max) = "
    //          << fabs(outerR_sector * cos(dphi_sec / 2.) / tan(theta_max_module + tilt_max) -
    //                  innerR_sector / tan(theta_max_module))
    //          << std::endl;

    // Module height: every ray from the IP crossing the module front face has a path length
    // >= crystal thickness, so h = thick*sin(theta), with theta the module boundary closest to 90 deg
    // (IP-ray angle, not the local wall angle, which differs when module_tilt != 0).
    // Exception in the most central module: h = thick.
    double height_module = (theta_max_module < M_PI / 2.) ? crystal_thick * fabs(sin(theta_max_module))
                                                          : crystal_thick * fabs(sin(theta_min_module));
    if ((theta_max_module - M_PI / 2.) * (theta_min_module - M_PI / 2.) < 0)
      height_module = crystal_thick;

    // Module width:
    double outer_width_module_neg = fabs(tmp_slope1 * (innerR_sector + height_module) + tmp_intercept1);
    double outer_width_module_pos = fabs(tmp_slope2 * (innerR_sector + height_module) + tmp_intercept2);

    //std::cout << "  Theta range: " << theta_min_module << ", " << theta_max_module << ", tilt angle " << tilt_min
    //          << ", " << tilt_max << ", local tilt angle " << tilt_min_local << ", " << tilt_max_local << std::endl;
    //std::cout << "  height: " << height_module << ", inner width " << inner_width_neg << ", " << inner_width_pos;
    //std::cout << ", outer width " << outer_width_module_neg << ", " << outer_width_module_pos << std::endl;

    double vertices_frame[16] = {
        innerR_sector / tan(theta_min_module),
        inner_width_pos,
        innerR_sector / tan(theta_min_module),
        -inner_width_neg,
        innerR_sector / tan(theta_max_module),
        -inner_width_neg,
        innerR_sector / tan(theta_max_module),
        inner_width_pos,

        innerR_sector / tan(theta_min_module) + height_module / tan(tilt_min_local),
        outer_width_module_pos,
        innerR_sector / tan(theta_min_module) + height_module / tan(tilt_min_local),
        -outer_width_module_neg,
        innerR_sector / tan(theta_max_module) + height_module / tan(tilt_max_local),
        -outer_width_module_neg,
        innerR_sector / tan(theta_max_module) + height_module / tan(tilt_max_local),
        outer_width_module_pos,
    };

    //std::cout << "  Inner surface vertices: " << std::endl;
    //for (int i = 0; i < 8; i += 2)
    //  std::cout << "    [" << vertices_frame[i] << ", " << vertices_frame[i + 1] << "], " << std::endl;
    //std::cout << "  Outer surface vertices: " << std::endl;
    //for (int i = 8; i < 16; i += 2)
    //  std::cout << "    [" << vertices_frame[i] << ", " << vertices_frame[i + 1] << "], " << std::endl;

    double vertices_crystal[16] = {
        innerR_sector / tan(theta_min_module) - Cseg_thick,
        inner_width_pos - Cseg_thick,
        innerR_sector / tan(theta_min_module) - Cseg_thick,
        -inner_width_neg + Cseg_thick,
        innerR_sector / tan(theta_max_module) + Cseg_thick,
        -inner_width_neg + Cseg_thick,
        innerR_sector / tan(theta_max_module) + Cseg_thick,
        inner_width_pos - Cseg_thick,

        innerR_sector / tan(theta_min_module) + height_module / tan(tilt_min_local) - Cseg_thick,
        outer_width_module_pos - Cseg_thick,
        innerR_sector / tan(theta_min_module) + height_module / tan(tilt_min_local) - Cseg_thick,
        -outer_width_module_neg + Cseg_thick,
        innerR_sector / tan(theta_max_module) + height_module / tan(tilt_max_local) + Cseg_thick,
        -outer_width_module_neg + Cseg_thick,
        innerR_sector / tan(theta_max_module) + height_module / tan(tilt_max_local) + Cseg_thick,
        outer_width_module_pos - Cseg_thick,
    };

    EightPointSolid ModuleFrame(Form("Module_%d", iz), height_module / 2., vertices_frame);
    Volume ModuleFrame_vol(Form("module_vol%d", iz), ModuleFrame, MatCarbonfiber);
    ModuleFrame_vol.setVisAttributes(description, "CarbonFrameVis");

    EightPointSolid ModuleCrystal(Form("ModuleCrystal_%d", iz), height_module / 2., vertices_crystal);
    Volume ModuleCrystal_vol(Form("moduleCrystal_vol%d", iz), ModuleCrystal, MatCrystal);
    ModuleCrystal_vol.setVisAttributes(description, "SensitiveVis");
    ModuleCrystal_vol.setSensitiveDetector(sens);

    PlacedVolume pv = ModuleFrame_vol.placeVolume(ModuleCrystal_vol);
    pv.addPhysVolID("stave", iz);

    Transform3D tr(Translation3D(0, 0, -(crystal_thick + back_space - height_module) / 2.));
    Sector_vol.placeVolume(ModuleFrame_vol, tr);
  }

  //========  Loop to place sectors  ========  //
  for (int isec_phi = 0; isec_phi < nSec_phi; isec_phi++) {
    double phi = isec_phi * dphi_sec;
    Transform3D tr(RotationY(M_PI / 2.0), Translation3D(innerR_sector + (crystal_thick + back_space) / 2., 0., 0.));
    PlacedVolume pv = EcalBarrelVol.placeVolume(Sector_vol, RotationZ(phi) * tr);
    pv.addPhysVolID("sector", isec_phi);
  }

  // Finalize geometry
  PlacedVolume EcalBarrel_plv = worldVol.placeVolume(EcalBarrelVol);
  EcalBarrel_plv.addPhysVolID("system", x_det.id());
  ECAL.setPlacement(EcalBarrel_plv);
  ECAL.addExtension<LayeredCalorimeterData>(caloData);

  std::cout << "--> Grainita_ECAL_Barrel_v02::create_detector() end" << std::endl;
  return ECAL;
}

DECLARE_DETELEMENT(Grainita_ECAL_Barrel_v02, create_detector)

//**************************************************************************
