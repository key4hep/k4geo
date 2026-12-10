################################################################################
# Package: detectorCommon
################################################################################

file(GLOB sources src/*.cpp)
add_dd4hep_plugin(detectorCommon SHARED ${sources})
add_library(k4geo::detectorCommon ALIAS detectorCommon)
if(TARGET CLHEP::CLHEP)
  set(K4GEO_CLHEP_TARGET CLHEP::CLHEP)
else()
  set(K4GEO_CLHEP_TARGET Geant4::G4clhep)
endif()
target_link_libraries(detectorCommon DD4hep::DDCore ${K4GEO_CLHEP_TARGET} detectorSegmentations)
target_include_directories(detectorCommon
    PUBLIC
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)

file(GLOB headers include/detectorCommon/*.h)
set_target_properties(detectorCommon PROPERTIES PUBLIC_HEADER "${headers}")

install(TARGETS detectorCommon
  EXPORT ${PROJECT_NAME}Targets
  RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}" COMPONENT bin
  LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}" COMPONENT shlib
  PUBLIC_HEADER DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/detectorCommon" COMPONENT dev)
