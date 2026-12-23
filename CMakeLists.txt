cmake_minimum_required(VERSION 3.16)

project(Hexcentric LANGUAGES C CXX)  # C needed by VTK's MPI dependency

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

option(HEXCENTRIC_BUILD_TESTS "Build the test suite (needs GoogleTest)" ON)
option(HEXCENTRIC_SMOOTH_INTERFACES "Smooth the interfaces between primary regions" ON)
option(HEXCENTRIC_SKIP_FAILED_CUTS
  "Skip a tried cut whose build fails as invalid; OFF: stop and write the failed state in fail/" ON)

# Dependencies
find_package(Eigen3 REQUIRED NO_MODULE)
# Workaround: Arch's VTK asks for FastFloat 8 but 9 is installed (header-only,
# compatible). Finding it first provides the FastFloat::fast_float target.
find_package(FastFloat QUIET)

find_package(VTK REQUIRED COMPONENTS
  CommonCore
  CommonDataModel
  RenderingCore
  RenderingOpenGL2
  InteractionStyle
  IOLegacy
  IOXML
)

# Everything but main(), shared by the application and the tests.
add_library(hexcentric_core STATIC
  src/VtuGrid.cpp
  src/MeshExporter.cpp
  src/VoxelExporter.cpp
  src/RegionExporter.cpp
  src/VoxelMeshLoader.cpp
  src/MeshRegionBoundaries.cpp
  src/VoxelMeshCutter.cpp
  src/PrimaryRegions.cpp
  src/Export.cpp
  src/Cubifier.cpp
  src/CutFinder.cpp
  src/CutPlanner.cpp
)
target_include_directories(hexcentric_core PUBLIC src)
if(NOT HEXCENTRIC_SMOOTH_INTERFACES)
  target_compile_definitions(hexcentric_core PRIVATE HEXCENTRIC_NO_SMOOTHING)
endif()
target_link_libraries(hexcentric_core PUBLIC
  Eigen3::Eigen
  ${VTK_LIBRARIES}
)

add_executable(hexcentric src/main.cpp)
target_link_libraries(hexcentric PRIVATE hexcentric_core)
if(NOT HEXCENTRIC_SKIP_FAILED_CUTS)
  target_compile_definitions(hexcentric PRIVATE HEXCENTRIC_STOP_ON_FAILED_CUT)
endif()

# Registers VTK's object factories (e.g. the OpenGL backend) in each target.
vtk_module_autoinit(
  TARGETS hexcentric_core hexcentric
  MODULES ${VTK_LIBRARIES}
)

if(HEXCENTRIC_BUILD_TESTS)
  enable_testing()
  add_subdirectory(tests)
endif()
