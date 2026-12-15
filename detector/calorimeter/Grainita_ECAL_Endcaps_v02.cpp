//**************************************************************************
// \file    Grainita_ECAL_Endcaps_v02.cpp
// \brief:  Grainita ECAL endcaps geometry (development version).
//          Each endcap is a crystal layer divided into theta rings (modules along theta,
//          barrel-like construction with optional tilt); each ring is divided into its own
//          number of phi modules. Carbon fiber plates cover the front and back faces.
// \author: Fangyi Guo (fangyi.guo@cern.ch) start from Grainita_ECAL_Barrel_v02.cpp
// \date:   Nov. 2026
//**************************************************************************

// Includers from DD4hep
#include "DD4hep/Printout.h"
#include "DDRec/DetectorData.h"
#include "XML/Utilities.h"
#include "detectorSegmentations/FCCSWGridPhiTheta_k4geo.h"
#include "DDSegmentation/SegmentationParameter.h"
#include <DD4hep/DetFactoryHelper.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

using namespace dd4hep;
using dd4hep::rec::LayeredCalorimeterData;

// Build geometry
//
static Ref_t create_detector(Detector& description, xml_h e, SensitiveDetector sens) {
  // A module side edge in the sector mid-plane for tilt in theta direction.
  struct Edge {
    double x0;
    double slope;
    double at(double dz) const { return x0 + slope * dz; }
    double cosAngle() const { return 1. / std::sqrt(1. + slope * slope); }
    // Parallel edge whose face is displaced by the normal distance d (towards +x for d > 0)
    Edge shifted(double d) const { return Edge{x0 + d / cosAngle(), slope}; }
  };

  // A module side wall for tilt in phi direction: the plane y = k * x + b + s * dz,
  // with dz the depth from the module front face.
  struct PhiWall {
    double k;
    double b;
    double s;
    double y(double x, double dz) const { return k * x + b + s * dz; }
    // Parallel plane displaced by the normal distance d (towards +y for d > 0)
    PhiWall shifted(double d) const { return PhiWall{k, b + d * std::sqrt(1. + k * k + s * s), s}; }
  };

  // Phi division of one theta ring
  struct RingPhi {
    int n;
    double dphi;
    PhiWall lo, hi;     // module side walls (outer faces of the walls)
    PhiWall lo_c, hi_c; // crystal side faces
  };

  std::cout << "--> Grainita_ECAL_Endcaps_v02::create_detector() start" << std::endl;

  // Get info from the xml file
  //
  // All geometry parameters are read from the <detector> element (no global constants):
  //   <dimensions zmin ntheta nphi nphi_rings theta_edges/>
  //     nphi: phi modules of every ring; nphi_rings (optional, overrides nphi): one value per ring,
  //     innermost first, e.g. "18 18 36 36 72 72".
  //     theta_edges: theta of the internal ring edges at the crystal front face, increasing (number of rings - 1 values)
  //     ntheta: number of rings with equal theta steps. Give either theta_edges or ntheta.
  //   <tilt angle/>   (optional, no tilt if absent)
  //   <crystal material thickness vis> <front rmin rmax/> <back rmin/> </crystal>
  //     front rmax: outer radius at zmin, defines the IP-pointing outer cone theta_out = atan(rmax / zmin)
  //   <backspace thickness/>   (optional, no back space if absent)
  //   <wall material thickness vis/>
  //   <plate material thickness vis/>
  xml_det_t x_det = e;
  std::string det_name = x_det.nameStr();
  int det_id = x_det.id();
  std::cout << "--> Going to create " << det_name << ", with ID: " << det_id << std::endl;

  xml_dim_t x_dim = x_det.dimensions();
  xml_comp_t x_crystal = x_det.child(_Unicode(crystal));
  xml_comp_t x_front = x_crystal.child(_Unicode(front));
  xml_comp_t x_back = x_crystal.child(_Unicode(back));
  xml_comp_t x_wall = x_det.child(_Unicode(wall));
  xml_comp_t x_plate = x_det.child(_Unicode(plate));

  // Define material
  Material air(description.material("Air"));
  Material MatCrystal(description.material(x_crystal.materialStr()));
  Material MatWall(description.material(x_wall.materialStr()));
  Material MatCarbonfiber(description.material(x_plate.materialStr()));

  // Detector global size. All radii are measured to the flat face (TGeoPgon convention).
  double zmin = x_dim.zmin();
  // Theta division: either the internal module edges (theta_edges) or the number of equal theta steps (ntheta)
  std::vector<double> theta_edges;
  const bool has_theta_edges = x_dim.hasAttr(_Unicode(theta_edges));
  if (has_theta_edges == x_dim.hasAttr(_Unicode(ntheta)))
    dd4hep::except("Grainita_ECAL_Endcaps_v02", "Give either theta_edges or ntheta in <dimensions>");
  if (has_theta_edges) {
    std::istringstream iss(x_dim.attr<std::string>(_Unicode(theta_edges)));
    for (std::string tok; iss >> tok;)
      theta_edges.push_back(dd4hep::_toDouble(tok));
  }
  int nModule_theta = has_theta_edges ? static_cast<int>(theta_edges.size()) + 1 : x_dim.attr<int>(_Unicode(ntheta));
  double crystal_thick = x_crystal.thickness();
  double innerR_front = x_front.rmin();
  double outerR_front = x_front.rmax();
  double innerR_back = x_back.rmin();
  double Cseg_thick = x_wall.thickness();
  double Cframe_thick = x_plate.thickness();
  double module_tilt = x_det.hasChild(_Unicode(tilt)) ? xml_dim_t(x_det.child(_Unicode(tilt))).angle() : 0.;
  // Space behind the modules inside the sector, as the barrel BackSpace
  double back_space =
      x_det.hasChild(_Unicode(backspace)) ? xml_comp_t(x_det.child(_Unicode(backspace))).thickness() : 0.;
  if (back_space < 0)
    dd4hep::except("Grainita_ECAL_Endcaps_v02", "BackSpace (%g) must be >= 0", back_space);
  if (nModule_theta < 1)
    dd4hep::except("Grainita_ECAL_Endcaps_v02", "ntheta (%d) must be >= 1", nModule_theta);

  // Number of phi modules per theta ring
  std::vector<int> nphi_ring;
  if (x_dim.hasAttr(_Unicode(nphi_rings))) {
    std::istringstream iss(x_dim.attr<std::string>(_Unicode(nphi_rings)));
    for (std::string tok; iss >> tok;)
      nphi_ring.push_back(dd4hep::_toInt(tok));
    if (static_cast<int>(nphi_ring.size()) != nModule_theta)
      dd4hep::except("Grainita_ECAL_Endcaps_v02", "nphi_rings has %d values, expected ntheta = %d",
                     static_cast<int>(nphi_ring.size()), nModule_theta);
  } else {
    nphi_ring.assign(nModule_theta, x_dim.attr<int>(_U(nphi)));
  }
  for (int it = 0; it < nModule_theta; it++) {
    if (nphi_ring[it] < 3)
      dd4hep::except("Grainita_ECAL_Endcaps_v02", "Ring %d: nphi (%d) must be >= 3", it, nphi_ring[it]);
  }

  // |z| positions along the stack: front plate | sector (crystal layer + back space) | back plate
  // The "back" radii are those of the sector back face, adjacent to the back plate.
  double sector_depth = crystal_thick + back_space;
  double z_crystal_front = zmin + Cframe_thick;
  double z_sector_back = z_crystal_front + sector_depth;
  double zmax = z_sector_back + Cframe_thick;

  // Outer boundary: IP-pointing cone through the outer radius given at zmin (front face of the front plate).
  // Outer radii (flat faces) of the stack faces follow from it.
  double theta_out = atan(outerR_front / zmin);
  double outerR_sector_front = z_crystal_front * tan(theta_out);
  double outerR_sector_back = z_sector_back * tan(theta_out);

  if (innerR_front >= outerR_front || innerR_back >= outerR_sector_back)
    dd4hep::except("Grainita_ECAL_Endcaps_v02", "Inner radius must be smaller than outer radius (front %g/%g, back %g/%g)",
                   innerR_front, outerR_front, innerR_back, outerR_sector_back);

  std::cout << "  -- Dimension: |z| " << zmin << " - " << zmax << ", sector |z| " << z_crystal_front << " - "
            << z_sector_back << " (crystal " << crystal_thick << " + back space " << back_space << ")" << std::endl;
  std::cout << "     outer cone theta_out = " << theta_out << " rad; outer R at zmin " << outerR_front
            << ", sector front " << outerR_sector_front << ", sector back " << outerR_sector_back << std::endl;
  std::cout << "     inner R front " << innerR_front << ", back " << innerR_back << ", theta rings " << nModule_theta
            << ", phi modules per ring:";
  for (int n : nphi_ring)
    std::cout << " " << n;
  std::cout << std::endl;
  std::cout << "     tilt angle (deg): " << module_tilt * 180. / M_PI << std::endl;

  // ======== Phi tilt: as the barrel, with the depth along z instead of R ======== //
  // Module local frame, x along the module mid-line, for dphi = 2pi / n:
  //   front vertices are kept on the regular polygon, y = +-x * tan(dphi/2);
  //   back vertices are displaced by +z_sector_back * tan(tilt) in y (tilt seen from the IP).
  // The displacement is the same for every x, so the walls are planes shared with the neighbour modules.
  double phi_slope = z_sector_back * tan(module_tilt) / sector_depth;
  auto make_ring_phi = [&](int n) {
    double dphi = 2 * M_PI / n;
    PhiWall lo{-tan(dphi / 2.), 0., phi_slope}; // -y side
    PhiWall hi{tan(dphi / 2.), 0., phi_slope};  // +y side
    // Crystal side faces: displaced inwards by the normal wall thickness
    return RingPhi{n, dphi, lo, hi, lo.shifted(Cseg_thick), hi.shifted(-Cseg_thick)};
  };
  std::vector<RingPhi> ring_phi;
  for (int n : nphi_ring)
    ring_phi.push_back(make_ring_phi(n));
  std::cout << "  -- Phi walls: displacement front to back of the sector " << phi_slope * sector_depth
            << ", wall angle to z (deg) " << atan(phi_slope) * 180. / M_PI << std::endl;

  // ======== Theta division ======== //
  // Edges of the rings at the crystal front face.
  if (has_theta_edges) {
    // The two end edges follow from the detector dimensions
    theta_edges.insert(theta_edges.begin(), atan(innerR_front / z_crystal_front));
    theta_edges.push_back(theta_out);
    for (int i = 0; i < nModule_theta; i++)
      if (theta_edges[i + 1] <= theta_edges[i])
        dd4hep::except("Grainita_ECAL_Endcaps_v02", "theta_edges must be increasing, between %g and %g deg",
                       theta_edges.front() / dd4hep::deg, theta_edges.back() / dd4hep::deg);
  } else {
    // Equal theta steps
    const double theta_min = std::min(atan(innerR_front / z_crystal_front), atan(innerR_back / z_sector_back));
    const double theta_module = (theta_out - theta_min) / nModule_theta;
    for (int i = 0; i <= nModule_theta; i++)
      theta_edges.push_back(theta_min + i * theta_module);
  }

  // Inner boundary follows the given radii; outer boundary is the IP-pointing cone theta_out (not tilted).
  // Internal theta walls: front end on the IP ray theta_i at the sector front face, back end on the
  // IP ray (theta_i - tilt) at the sector back face (as the barrel), i.e. tilted towards larger |cos(theta)|.
  Edge inner_edge{innerR_front, (innerR_back - innerR_front) / sector_depth};
  Edge outer_edge{outerR_sector_front, tan(theta_out)};
  auto wall_at_theta = [&](double theta) {
    double xw_front = z_crystal_front * tan(theta);
    double xw_back = z_sector_back * tan(theta - module_tilt);
    return Edge{xw_front, (xw_back - xw_front) / sector_depth};
  };

  auto theta_wall = [&](int i) { return wall_at_theta(theta_edges[i]); };
  // Inner face of ring i. If the previous ring has a different phi division, the face is moved outwards to the
  // corner radius of that ring (convex in depth, hence below the straight edge): no overlap, with an air gap.
  auto ring_inner_edge = [&](int i) {
    Edge w = theta_wall(i);
    if (nphi_ring[i - 1] == nphi_ring[i])
      return w;
    const PhiWall& side_wall = phi_slope >= 0. ? ring_phi[i - 1].hi : ring_phi[i - 1].lo;
    auto corner = [&](double dz) { return std::hypot(w.at(dz), side_wall.y(w.at(dz), dz)); };
    return Edge{corner(0.), (corner(crystal_thick) - corner(0.)) / crystal_thick};
  };

  // Create the geometry
  DetElement ECAL(det_name, det_id);
  dd4hep::xml::setDetectorTypeFlag(e, ECAL);
  Volume worldVol = description.pickMotherVolume(ECAL);

  // Calorimeter dimensions used by reconstruction and extrapolation tools, as the barrel.
  // One physical crystal layer, described as one layer per readout rho bin for the reconstruction.
  // extent: inner (front) surface of the endcap, |z| = zmin (front face of the front plate).
  // Symmetry: inner boundary follows the innermost ring polygon, outer boundary the outermost ring (as the plates).
  auto* caloData = new LayeredCalorimeterData;
  caloData->layoutType = LayeredCalorimeterData::EndcapLayout;
  caloData->inner_symmetry = nphi_ring.front();
  caloData->outer_symmetry = nphi_ring.back();
  caloData->inner_phi0 = 0.; // flat faces centred at phi = 0 (ring polygons start at -dphi / 2)
  caloData->outer_phi0 = 0.;
  caloData->gap0 = 2. * Cseg_thick; // between phi modules
  caloData->gap1 = 2. * Cseg_thick; // between theta rings
  caloData->gap2 = 0.;
  caloData->extent[0] = innerR_front; // inner radius at the inner surface
  caloData->extent[1] = outerR_front; // outer radius at the inner surface (outer cone at zmin)
  caloData->extent[2] = zmin;         // inner surface
  caloData->extent[3] = zmax;         // back face of the back plate
  caloData->extent[4] = 0.;
  caloData->extent[5] = 0.;

  // One layer per readout rho bin, so that cellID rho = i <-> layers[i].
  // Rho bin edges are depths from the front plane |z| = offset_Z along the IP ray; they are used here as depths in |z|,
  // i.e. exact at theta -> 0, and clipped to the crystal. The front plate belongs to the first layer, the back space
  // and back plate to the last. Without readout (sensitivity is optional) or rho bins one layer covers the whole
  // crystal and, without readout, the cell sizes stay 0.
  // DDRec convention: distance is the innermost face of the layer (|z|) and distance + inner_thickness the centre of
  // its sensitive part.
  double dTheta = 0., dPhi = 0.;
  std::vector<double> rho_edges;
  if (sens.isValid()) {
    const auto* seg = sens.readout().segmentation().segmentation();
    const auto* grid = dynamic_cast<const DDSegmentation::FCCSWGridPhiTheta_k4geo*>(seg);
    if (!grid)
      dd4hep::except("Grainita_ECAL_Endcaps_v02", "Readout segmentation must derive from FCCSWGridPhiTheta_k4geo");
    dTheta = grid->gridSizeTheta();
    dPhi = grid->gridSizePhi();
    const double rho_offset =
        dynamic_cast<const DDSegmentation::TypedSegmentationParameter<double>*>(seg->parameter("offset_Z"))->typedValue();
    if (std::fabs(rho_offset - zmin) > 1e-6 * dd4hep::mm)
      dd4hep::except("Grainita_ECAL_Endcaps_v02", "Readout offset_Z (%g) must equal zmin (%g)", rho_offset, zmin);
    rho_edges =
        dynamic_cast<const DDSegmentation::TypedSegmentationParameter<std::vector<double>>*>(seg->parameter("rho_bins"))
            ->typedValue();
  }
  if (rho_edges.size() < 2)
    rho_edges = {Cframe_thick, Cframe_thick + crystal_thick};
  for (auto& edge : rho_edges)
    edge = std::clamp(edge, Cframe_thick, Cframe_thick + crystal_thick);

  const double total_thick = zmax - zmin; // front plate + crystal + back space + back plate
  const std::size_t nLayers = rho_edges.size() - 1;
  for (std::size_t i = 0; i < nLayers; ++i) {
    const bool first = (i == 0), last = (i + 1 == nLayers);
    const double sens_thick = rho_edges[i + 1] - rho_edges[i];
    if (sens_thick <= 0.)
      dd4hep::except("Grainita_ECAL_Endcaps_v02", "Rho bin %zu does not overlap with the crystal", i);
    const double layer_front = first ? 0. : rho_edges[i];
    const double layer_back = last ? total_thick : rho_edges[i + 1];
    const double sens_centre = 0.5 * (rho_edges[i] + rho_edges[i + 1]);

    LayeredCalorimeterData::Layer layer;
    layer.distance = zmin + layer_front;
    layer.absorberThickness = 0.;
    layer.inner_thickness = sens_centre - layer_front;
    layer.outer_thickness = layer_back - sens_centre;
    layer.sensitive_thickness = sens_thick;
    // Cell sizes (length) at the sensitive centre, theta -> 0: cellSize0 = |z| * dTheta (radial),
    // cellSize1 = |z| * 2 pi / phi_bins (phi); both grow as 1 / cos(theta) away from the axis.
    layer.cellSize0 = (zmin + sens_centre) * dTheta;
    layer.cellSize1 = (zmin + sens_centre) * dPhi;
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
              << zmin + sens_centre << ", sensitive thickness " << sens_thick << ", X0 in/out "
              << layer.inner_nRadiationLengths << "/" << layer.outer_nRadiationLengths << std::endl;
  }

  Assembly EcalEndcapsVol("EcalEndcaps");

  // ====== Carbon fiber plates on the front and back faces, shared by both endcaps ====== //
  // Plate outer radii: the outer cone at the plate face closer to the IP, so the plates stay inside the cone.
  // Inner hole follows the innermost ring polygon, outer boundary the outermost ring polygon.
  auto make_plate = [&](const std::string& name, double rmin, double rmax) -> Solid {
    const RingPhi& r_in = ring_phi.front();
    const RingPhi& r_out = ring_phi.back();
    if (r_in.n == r_out.n)
      return PolyhedraRegular(r_in.n, -r_in.dphi / 2., rmin, rmax, Cframe_thick);
    PolyhedraRegular outer(r_out.n, -r_out.dphi / 2., 0., rmax, Cframe_thick);
    PolyhedraRegular hole(r_in.n, -r_in.dphi / 2., 0., rmin, Cframe_thick + 2 * mm);
    return SubtractionSolid(name, outer, hole);
  };
  Solid frontPlate = make_plate("EcalEndcapFrontCarbonPlate", innerR_front, outerR_front);
  Volume frontPlate_vol("EcalEndcapFrontCarbonPlate", frontPlate, MatCarbonfiber);
  frontPlate_vol.setVisAttributes(description, x_plate.visStr());

  Solid backPlate = make_plate("EcalEndcapBackCarbonPlate", innerR_back, outerR_sector_back);
  Volume backPlate_vol("EcalEndcapBackCarbonPlate", backPlate, MatCarbonfiber);
  backPlate_vol.setVisAttributes(description, x_plate.visStr());

  // Sensitivity is optional: it is only set when the compact file provides a readout.
  if (sens.isValid())
    sens.setType("calorimeter");

  // Fill an EightPointSolid vertex array from the module edges.
  // Local frame: x along the module mid-line, y transverse, z along the global z axis.
  // The face closer to the IP is at local -dz on the +z side and at local +dz on the -z side.
  // The phi side faces are the planes lo and hi; h is the module length.
  auto fill_vertices = [&](double* v, int side, double x_lo_front, double x_hi_front, double x_lo_back,
                           double x_hi_back, double h, const PhiWall& lo, const PhiWall& hi) {
    auto face = [&](double* f, double x_lo, double x_hi, double dz) {
      double tmp[8] = {x_hi, hi.y(x_hi, dz), x_hi, lo.y(x_hi, dz), x_lo, lo.y(x_lo, dz), x_lo, hi.y(x_lo, dz)};
      std::copy(tmp, tmp + 8, f);
    };
    face(side > 0 ? v : v + 8, x_lo_front, x_hi_front, 0.);
    face(side > 0 ? v + 8 : v, x_lo_back, x_hi_back, h);
  };

  // Print the vertices of an EightPointSolid in the module local frame (mm), IP-side face first.
  auto print_vertices = [&](const std::string& label, const double* v, int side, double z_front, double z_back) {
    std::cout << "  " << label << " vertices [x, y] (mm), R (mm), phi (deg):" << std::endl;
    for (int iface = 0; iface < 2; iface++) {
      const double* f = ((side > 0) == (iface == 0)) ? v : v + 8;
      std::cout << "    " << (iface == 0 ? "front" : "back") << " face, |z| = " << (iface == 0 ? z_front : z_back) / mm
                << std::endl;
      for (int i = 0; i < 8; i += 2)
        std::cout << "      [" << f[i] / mm << ", " << f[i + 1] / mm << "], R = " << std::hypot(f[i], f[i + 1]) / mm
                  << ", phi = " << atan2(f[i + 1], f[i]) * 180. / M_PI << std::endl;
    }
  };
  (void)print_vertices;

  //========  Build and place the two endcaps (side = +1 for +z, -1 for -z)  ========  //
  for (int side : {+1, -1}) {
    std::string side_name = (side > 0) ? "pos" : "neg";
    Assembly endcap_vol("EcalEndcap_" + side_name);

    // ------ Theta rings ------ //
    for (int it = 0; it < nModule_theta; it++) {
      const RingPhi& rp = ring_phi[it];
      Edge lo = (it == 0) ? inner_edge : ring_inner_edge(it);
      Edge hi = (it == nModule_theta - 1) ? outer_edge : theta_wall(it + 1);

      // Module length along z:
      //  - innermost ring (inner face parallel to the z axis): the crystal thickness;
      //  - other rings: every ray from the IP crossing the module has a crystal path >= crystal thickness
      //    (as the barrel). The smallest IP angle in the module is at the back end of its lower edge,
      //    hence h = thick * cos(atan(x_lo(h) / (z_front + h))), solved by fixed-point iteration.
      double height_module = crystal_thick;
      if (it > 0) {
        for (int iter = 0; iter < 100; iter++) {
          double h_new = crystal_thick * cos(atan(lo.at(height_module) / (z_crystal_front + height_module)));
          bool converged = std::fabs(h_new - height_module) < 1e-12 * crystal_thick;
          height_module = h_new;
          if (converged)
            break;
        }
      }

      double x_lo_front = lo.at(0.), x_hi_front = hi.at(0.);
      double x_lo_back = lo.at(height_module), x_hi_back = hi.at(height_module);

      if (side > 0) {
        std::cout << "Ring #" << it << ": nphi " << rp.n << ", theta " << theta_edges[it] << " - "
                  << theta_edges[it + 1] << ", height " << height_module << ", x front " << x_lo_front
                  << " - " << x_hi_front << ", x back " << x_lo_back << " - " << x_hi_back << std::endl;
      }

      // Crystal: all four side faces displaced inwards by the normal wall thickness Cseg_thick.
      // Front and back faces are not covered by the wall (carbon plate in front, as the barrel).
      Edge lo_c = lo.shifted(Cseg_thick);
      Edge hi_c = hi.shifted(-Cseg_thick);
      double xc_lo_front = lo_c.at(0.), xc_hi_front = hi_c.at(0.);
      double xc_lo_back = lo_c.at(height_module), xc_hi_back = hi_c.at(height_module);

      // Crystal must keep a positive size after the wall inset.
      if (xc_hi_front <= xc_lo_front || xc_hi_back <= xc_lo_back ||
          rp.hi_c.y(xc_lo_front, 0.) <= rp.lo_c.y(xc_lo_front, 0.) ||
          rp.hi_c.y(xc_lo_back, height_module) <= rp.lo_c.y(xc_lo_back, height_module))
        dd4hep::except("Grainita_ECAL_Endcaps_v02",
                       "Ring %d has no room for the crystal: x front %g - %g, x back %g - %g, wall %g", it, x_lo_front,
                       x_hi_front, x_lo_back, x_hi_back, Cseg_thick);

      double vertices_frame[16], vertices_crystal[16];
      fill_vertices(vertices_frame, side, x_lo_front, x_hi_front, x_lo_back, x_hi_back, height_module, rp.lo, rp.hi);
      fill_vertices(vertices_crystal, side, xc_lo_front, xc_hi_front, xc_lo_back, xc_hi_back, height_module, rp.lo_c,
                    rp.hi_c);

      std::string module_name = "EcalEndcapModule_" + side_name + "_" + std::to_string(it);
      std::string crystal_name = "EcalEndcapCrystal_" + side_name + "_" + std::to_string(it);
      EightPointSolid ModuleFrame(module_name, height_module / 2., vertices_frame);
      Volume ModuleFrame_vol(module_name, ModuleFrame, MatWall);
      ModuleFrame_vol.setVisAttributes(description, x_wall.visStr());

      EightPointSolid ModuleCrystal(crystal_name, height_module / 2., vertices_crystal);
      Volume ModuleCrystal_vol(crystal_name, ModuleCrystal, MatCrystal);
      ModuleCrystal_vol.setVisAttributes(description, x_crystal.visStr());
      if (sens.isValid())
        ModuleCrystal_vol.setSensitiveDetector(sens);

      PlacedVolume pv = ModuleFrame_vol.placeVolume(ModuleCrystal_vol);
      pv.addPhysVolID("stave", it);

      // Module front face on the sector front face, |z| = z_crystal_front.
      for (int isec_phi = 0; isec_phi < rp.n; isec_phi++) {
        double phi = isec_phi * rp.dphi;
        Transform3D tr(RotationZ(phi), Translation3D(0., 0., side * (z_crystal_front + height_module / 2.)));
        PlacedVolume module_pv = endcap_vol.placeVolume(ModuleFrame_vol, tr);
        module_pv.addPhysVolID("sector", isec_phi);
      }
    }

    // ------ Place plates in this endcap ------ //
    endcap_vol.placeVolume(frontPlate_vol, Position(0., 0., side * (zmin + Cframe_thick / 2.)));
    endcap_vol.placeVolume(backPlate_vol, Position(0., 0., side * (z_sector_back + Cframe_thick / 2.)));

    PlacedVolume endcap_pv = EcalEndcapsVol.placeVolume(endcap_vol);
    endcap_pv.addPhysVolID("side", side);
    DetElement endcap_det(ECAL, "EcalEndcap_" + side_name, side);
    endcap_det.setPlacement(endcap_pv);
  }

  // Finalize geometry
  PlacedVolume EcalEndcaps_plv = worldVol.placeVolume(EcalEndcapsVol);
  EcalEndcaps_plv.addPhysVolID("system", det_id);
  ECAL.setPlacement(EcalEndcaps_plv);
  ECAL.addExtension<LayeredCalorimeterData>(caloData);

  std::cout << "--> Grainita_ECAL_Endcaps_v02::create_detector() end" << std::endl;
  return ECAL;
}

DECLARE_DETELEMENT(Grainita_ECAL_Endcaps_v02, create_detector)

//**************************************************************************
