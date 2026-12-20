find_package(GTest REQUIRED)
include(GoogleTest)

# Directory scanned by the mesh tests: every .vtk / .vtu file in it is tested.
set(HEXCENTRIC_MESH_DIR "${PROJECT_SOURCE_DIR}/meshes" CACHE PATH
    "Directory of tetrahedral meshes for the mesh tests")

# --- Unit tests: small synthetic inputs, label "unit" ------------------------
add_executable(hexcentric_unit_tests
  unit/VoxelMeshTest.cpp
  unit/FlooderTest.cpp
  unit/ShortestPathTest.cpp
  unit/QuadMeshTest.cpp
  unit/MeshRegionTest.cpp
  unit/VoxelMeshCutterTest.cpp
  unit/PrimaryRegionsTest.cpp
  unit/LoaderTest.cpp
  unit/ExportTest.cpp
  unit/CubifierTest.cpp
  unit/CutPlannerTest.cpp
)
target_include_directories(hexcentric_unit_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(hexcentric_unit_tests PRIVATE hexcentric_core GTest::gtest_main)

# --- Mesh tests: the whole pipeline on every mesh, label "mesh" ----------------
add_executable(hexcentric_mesh_tests mesh/MeshTest.cpp)
target_include_directories(hexcentric_mesh_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_link_libraries(hexcentric_mesh_tests PRIVATE hexcentric_core GTest::gtest_main)
target_compile_definitions(hexcentric_mesh_tests PRIVATE
  HEXCENTRIC_MESH_DIR="${HEXCENTRIC_MESH_DIR}")

vtk_module_autoinit(
  TARGETS hexcentric_unit_tests hexcentric_mesh_tests
  MODULES ${VTK_LIBRARIES}
)

# Each GoogleTest case becomes its own CTest test. Mesh tests are discovered
# when CTest runs, so meshes added to the directory are picked up without
# rebuilding. TIMEOUT keeps every test fast.
gtest_discover_tests(hexcentric_unit_tests
  PROPERTIES LABELS unit TIMEOUT 10
)
gtest_discover_tests(hexcentric_mesh_tests
  DISCOVERY_MODE PRE_TEST
  PROPERTIES LABELS mesh TIMEOUT 30
)

# --- Endpoints -------------------------------------------------------------------
#   cmake --build build --target unit_tests   unit tests only
#   cmake --build build --target all_tests    unit tests + every mesh
add_custom_target(unit_tests
  COMMAND ${CMAKE_CTEST_COMMAND} --output-on-failure -L unit
  DEPENDS hexcentric_unit_tests
  WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
  USES_TERMINAL
  COMMENT "Running unit tests"
)
add_custom_target(all_tests
  COMMAND ${CMAKE_CTEST_COMMAND} --output-on-failure
  DEPENDS hexcentric_unit_tests hexcentric_mesh_tests
  WORKING_DIRECTORY ${CMAKE_BINARY_DIR}
  USES_TERMINAL
  COMMENT "Running unit and mesh tests"
)
