// Adapted from CEPCSW tdr25.8.0, Detector/DetIdentifier/include/DetIdentifier/CEPCDetectorData.h
//==========================================================================
// Copyright (C) Organisation europeenne pour la Recherche nucleaire (CERN).
// All rights reserved. For licensing terms see $DD4hepINSTALL/LICENSE.
// Original ECAL metadata by Weizheng Song, 20 November 2024.
//==========================================================================
#ifndef K4GEO_AGORA_CALORIMETER_DATA_H
#define K4GEO_AGORA_CALORIMETER_DATA_H

#include "DDRec/DetectorData.h"
#include <vector>

namespace agora {
struct ECALModuleInfoStruct {
  int moduleNumber = 0;
  int staveNumber = 0;
  int partNumber = 0;
  struct LayerInfo {
    int dlayerNumber = -1;
    int slayerNumber = -1;
    int barNumber = -1;
  };
  std::vector<LayerInfo> LayerInfos;
};
using ECALModuleInfoData = dd4hep::rec::StructExtension<ECALModuleInfoStruct>;

struct ECALSystemInfoStruct {
  int systemNumber = 0;
  std::vector<ECALModuleInfoStruct> ModuleInfos;
};
using ECALSystemInfoData = dd4hep::rec::StructExtension<ECALSystemInfoStruct>;
} // namespace agora
#endif
