# ALFA detector 

## ALFA\_o1\_v00 
First version of integrated ALFA geometry, including: 
- Barrel Outer Tracker: OuterTrackerBarrel\_o1\_v00, comprised of the middle (2) and outer (2) layers of the ALFA tracker, corresponding to the BAR354\_EC353\_VTX108 version.
Modules consist of 8 sensors, 21 modules along z, 2 modules along rphi.
Engineering design discussed at [FCC Week 2026](https://indico.cern.ch/event/1552126/contributions/7128854/).
DD4hep implementation summarized in [FullSim working meeting](https://indico.cern.ch/event/1739738/contributions/7323024/attachments/3366638/6041256/ALFA_in_k4geo_PR669_20261020.pdf).
- Barrel Grainita ECAL: Grainita\_ECAL\_Barrel\_v02, composed with 72(phi) * 15(theta) quasi-pointing modules. 
Each module is fullfilled with averaged material: 79% ZnWO4 + 21% heavy liquid + fibers. 
No real fiber volume in the geometry. 
Inactive material include: carbon-fiber front and backword supporting, carbon-fiber module frame. 
Readout is achieved with DD4hep::Segmentation FCCSWGridRhoPhiEtaPitch\_k4geo, granularity 7 mm * 7 mm in transverse at the front face (perpendicular to the ray from the IP) and 2 in longitudinal. 
Details can be found in [this report](https://indico.cern.ch/event/1683237/#4-simulation-and-performance-s).
DD4hep implementation summarized in [FullSim working meeting](https://indico.cern.ch/event/1739738/contributions/7323024/attachments/3366638/6041308/FCCFullSim_PR669_20261021.pdf). 
Note: segmentation is not matched with the quasi-pointing module geometry. 
- Endcap Grainita ECAL: Grainita\_ECAL\_Endcaps\_o1\_v02, with 6 theta rings * 18/36/72 phi modules, placed inside of barrel. A 10 cm gap between barrel and andcap is left for inner-detector services.
Details can be found in [this report](indico)





