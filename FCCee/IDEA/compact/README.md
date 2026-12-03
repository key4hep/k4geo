IDEA
====

IDEA_o1_v01
------------

IDEA version picked from the latest version in FCCDetectors repo

IDEA_o1_v02
------------

Based on o1_v01 but with a detailed description of the vertex detector, drift chamber, a place holder solenoid and the endplate absorber. Missing: SiWrapper, calorimeter.

IDEA_o1_v03
------------

Based on o1_v02 but replacing the drift chamber (o1, v01) for the lightweight implementation based on twisted tubes (o1,
v02). NB: production threshold and step limit physics have to be tuned for the drift chamber.

July 2024: Added a detailed version of the muon system.

The monolithic fiber dual-readout calorimeter (o1, v01) is added to the directory, but commented in the main file IDEA_o1_v03.xml for the sake of speed. Please remove the comments to include this calorimeter in the full IDEA detector. 

August 2024: Added an updated vertex detector (also with the ultra-light inner vertex option) and a more light-weight 
implementation of the silicon wrapper.

September 2024: Added detailed version of the pre-shower, based on muon system builder.

Febraury 2025: Added surface plugins for both muon-system and preshower, with adopting the detElement hierarchy.

March 2025: The SiPM & optical filter part of the fiber DRC SD action are now moved to the k4RecCalorimeter (now part of the SiPM simulation)

July 2025: Added the fiber DRC neighborhood finding algorithm with configure size definition for topological clustering in downstream.

IDEA_o1_v04
------------

Based on o1_v03, but updated vertex detector and silicon wrapper:

April 2026: Added feature to have part of the vertex barrel sensors insensitive in thickness (relevant if epi-layer is not same size as sensor thickness). This is especially relevant for the ultra-light curved vertex variant, which only has 10 µm active thickness (TPSCo 65 nm process).
In the curved vertex detector variant, the curved sensors can be approximated by trapezoids such that Conformal tracking (from CLD) could be used to evaluate the performance. Furthermore, the fraction of area that is sensitive is increased by about 2.5% by removing the insensitive volumes corresponding to 'auxiliary pads' (see ALICE ITS3 TDR).
The silicon wrapper is completely revamped. It has a more efficient volume hierarchy and thus enabling to use a detailed sensor description (each sensor is 4x4 cm^2 in size). There are two barrel layers and two disks per side which together make sure that in almost the complete detector coverage one gets at least one hit.
The total area of sensors is reduced compared to the o1_v03 version. Also added a standalone DectDimensions_IDEA_o1_v04.xml file as description of Silicon Wrapper needed to be updated. Added feature to ignore layers in VertexEndcap_detailed_o1_v03. This enables a dynamic scaling of the radii of the SiliconWrapper_o1_v02.xml model, making all global parameters of the silicon wrapper (almost) freely changable.)

August 2026: The IDEA vertex detector is refactored, such that the individual pieces (Vertex_kapton_on_beampipe_o1_v01.xml, VertexInnerBarrel_o1_v04.xml, VertexInnerBarrel_support_tube_o1_v01.xml, VertexOuterBarrel_o1_v04.xml, VertexDisks_o1_v04.xml) can from now on be easily reused and combined. The ultra-light inner vertex option is now in a separate xml file (VertexInnerBarrelUltraLight_o1_v04.xml) and can be selected in the overall vertex xml file (VertexComplete_o1_v04.xml). Similarly, the FCC-SEED vertex detector can be used. 

December 2026: Fixing https://github.com/key4hep/k4geo/issues/686, so DDKalTest should correctly estimate the material budget of insensitive volumes in the vertex detector and silicon wrapper. In the silicon wrapper, this mat. estimation is simplified, potentially overestimating the material effect.

IDEA_o2_v01
------------

Second option of IDEA detector. The inner part up to the drift-chamber is identical to IDEA_o1, the dual-readout calorimeter uses the INFN capillary-tubes technology and replaces the monolithic calorimeter description. Between the drift-chamber and the dual-readout calorimeter a dual-readout crystal electromagnetic calorimeter is placed, consequentially the preshower is removed. The muon system is identical to IDEA_o1.

October 2024: first implementation using the dual-readout capillary-tubes endcap geometry.

December 2024: Added the dual-readout capillary-tubes barrel calorimeter.

April 2025: Added the dual-readout segmented crystal ECAL

February 2026: Added the neighborhood finding algorithm for the crystal dual-readout calorimeter.
April 2026: Switch to vertex detector and silicon wrapper from IDEA_o1_v04.

July 2026: Added reconstruction metadata to the dual-readout barrel and endcap tubes calorimeters: `LayeredCalorimeterData` extensions provide their r-z extents, while the XML `DetType` flags are applied to their `DetElement`s. This allows downstream reconstruction to retrieve their inner radius / z directly from the geometry.

August 2026: Update of vertex detector, as in IDEA_o1_v04.

December 2026: Fixing https://github.com/key4hep/k4geo/issues/686, so DDKalTest should correctly estimate the material budget of insensitive volumes in the vertex detector and silicon wrapper. In the silicon wrapper, this mat. estimation is simplified, potentially overestimating the material effect.
