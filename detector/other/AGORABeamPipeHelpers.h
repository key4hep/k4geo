// Adapted from CEPCSW tdr25.8.0, Detector/DetCRD/src/Other/OtherDetectorHelpers.h

#ifndef AGORA_BEAM_PIPE_HELPERS_H
#define AGORA_BEAM_PIPE_HELPERS_H 1

#include <iostream>
#include <map>
#include <stdexcept>
#include <string>

namespace agora {
typedef enum {
  kCenter = 0,
  kCenterSide = 1,
  kWaist = 2,
  kFatWaist = 3,
  kCrotch = 4,
  kCrotchAsymUp = 5,
  kCrotchAsymDn = 6,
  kLegs = 7,
  kFlareLegUp = 8,
  kFlareLegDn = 9,
  kRunway = 10
} ECrossType;

inline ECrossType getCrossType(std::string const& type) {
  std::map<std::string, agora::ECrossType> CrossTypes;
  CrossTypes["Center"] = agora::kCenter;
  CrossTypes["CenterSide"] = agora::kCenterSide;
  CrossTypes["Waist"] = agora::kWaist;
  CrossTypes["FatWaist"] = agora::kFatWaist;
  CrossTypes["Crotch"] = agora::kCrotch;
  CrossTypes["CrotchAsymUp"] = agora::kCrotchAsymUp;
  CrossTypes["CrotchAsymDn"] = agora::kCrotchAsymDn;
  CrossTypes["Legs"] = agora::kLegs;
  CrossTypes["FlareLegUp"] = agora::kFlareLegUp;
  CrossTypes["FlareLegDn"] = agora::kFlareLegDn;
  CrossTypes["Runway"] = agora::kRunway;

  std::map<std::string, agora::ECrossType>::const_iterator it = CrossTypes.find(type);
  if (it == CrossTypes.end()) {
    std::string ms = "Unknown Crossing Type for this geometry " + type;
    throw std::runtime_error(ms.c_str());
  }
  return it->second;
}
} // namespace agora
#endif // AGORA_BEAM_PIPE_HELPERS_H
