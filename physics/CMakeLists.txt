# yf23_physics: the validated CPU library (double precision, SI units).
# One source file per module piece; tests are classified [E]/[A]/[C]/[P]/[R]/[S]/[G]/[I].
if(MSVC)
    add_compile_options(/fp:precise)   # no fast-math: keep the order of floating-point operations
endif()

find_package(nlohmann_json CONFIG REQUIRED)
find_package(Eigen3 CONFIG REQUIRED)
find_path(TINYGLTF_INCLUDE_DIR tiny_gltf.h REQUIRED)   # header-only, no CMake config in vcpkg

add_library(yf23_physics STATIC
    src/aero/gasdynamics.cpp
    src/aero/panel.cpp
    src/aero/supersonic2d.cpp
    src/aero/supersonic_wing.cpp
    src/aero/vlm.cpp
    src/atmo/ussa1976.cpp
    src/core/elliptic.cpp
    src/data/specs.cpp
    src/flight/rigid_body.cpp
    src/geometry/mesh.cpp
    src/geometry/planform.cpp
    src/geometry/yf23_wing.cpp
)
target_include_directories(yf23_physics PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
)
target_include_directories(yf23_physics PRIVATE ${TINYGLTF_INCLUDE_DIR})
target_compile_features(yf23_physics PUBLIC cxx_std_20)
target_link_libraries(yf23_physics PUBLIC Eigen3::Eigen PRIVATE nlohmann_json::nlohmann_json)

if(YF23_BUILD_TESTS)
    find_package(Catch2 3 CONFIG REQUIRED)
    add_executable(yf23_physics_tests
        tests/test_atmosphere.cpp
        tests/test_compressible.cpp
        tests/test_mesh_frames.cpp
        tests/test_numerics.cpp
        tests/test_panel.cpp
        tests/test_planform.cpp
        tests/test_rigid_body.cpp
        tests/test_specs.cpp
        tests/test_supersonic_wing.cpp
        tests/test_vlm.cpp
    )
    target_link_libraries(yf23_physics_tests PRIVATE yf23_physics Catch2::Catch2WithMain)
    target_compile_definitions(yf23_physics_tests PRIVATE
        YF23_DATA_DIR="${PROJECT_SOURCE_DIR}/data"
        YF23_TEST_DATA_DIR="${CMAKE_CURRENT_SOURCE_DIR}/tests/data")
    include(Catch)
    catch_discover_tests(yf23_physics_tests)
endif()
