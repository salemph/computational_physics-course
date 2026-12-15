# Geant4 translation of the SCALE study detector.inp (Jezebel -> air detector sphere).
# Build:  cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --parallel
cmake_minimum_required(VERSION 3.16)
project(JezebelDetector LANGUAGES CXX)

find_package(Geant4 11.0 REQUIRED)   # QGSP_BIC_HP needs the G4NDL data set at run time

add_executable(jezebel src/main.cc)
target_compile_features(jezebel PRIVATE cxx_std_17)
target_include_directories(jezebel PRIVATE ${Geant4_INCLUDE_DIRS})
target_compile_definitions(jezebel PRIVATE ${Geant4_DEFINITIONS})
target_link_libraries(jezebel PRIVATE ${Geant4_LIBRARIES})
