# Am-Be source in a lead capsule with He-3 / NaI(Tl)-equivalent detectors.
# Build:  cmake -S . -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build --parallel
# Use the SAME compiler and C++ standard library as the Geant4 installation
# (on macOS: Apple Clang / libc++ for a Homebrew or source build of Geant4).
cmake_minimum_required(VERSION 3.16)
project(AmBeLeadCapsule LANGUAGES CXX)

find_package(Geant4 11.0 REQUIRED)   # QGSP_BIC_HP needs the G4NDL data set at run time

add_executable(neutron_capsule
    src/main.cc
    src/PhaseSpaceWriter.cc
    src/PhaseSpacePrimaryGenerator.cc
)
target_include_directories(neutron_capsule PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_compile_features(neutron_capsule PRIVATE cxx_std_17)
# Geant4's own compile definitions and include paths come with the imported targets.
target_include_directories(neutron_capsule PRIVATE ${Geant4_INCLUDE_DIRS})
target_compile_definitions(neutron_capsule PRIVATE ${Geant4_DEFINITIONS})
target_link_libraries(neutron_capsule PRIVATE ${Geant4_LIBRARIES})
