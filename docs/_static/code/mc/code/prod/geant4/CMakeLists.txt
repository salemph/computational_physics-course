# Geant4 application "nsrc": Problem A (Cf-252 + PE + Pb) and Problem B (Godiva)
# UNTESTED in the authoring environment.  Requires Geant4 >= 11.0 built with
# GEANT4_INSTALL_DATA=ON (G4NDL neutron data) .
#   mkdir build && cd build && cmake .. && make -j
#   ./nsrc runA.mac      ./nsrc runB.mac
cmake_minimum_required(VERSION 3.16)
project(nsrc CXX)
find_package(Geant4 REQUIRED)
include(${Geant4_USE_FILE})
file(GLOB sources ${PROJECT_SOURCE_DIR}/src/*.cc)
file(GLOB headers ${PROJECT_SOURCE_DIR}/include/*.hh)
include_directories(${PROJECT_SOURCE_DIR}/include)
add_executable(nsrc nsrc.cc ${sources} ${headers})
target_link_libraries(nsrc ${Geant4_LIBRARIES})
foreach(m runA.mac runB.mac)
  configure_file(${PROJECT_SOURCE_DIR}/${m} ${PROJECT_BINARY_DIR}/${m} COPYONLY)
endforeach()
