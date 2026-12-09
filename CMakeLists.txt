# YF-23 Flight & Signature Research Simulator — root build
# C++20 / CMake 3.25+ / Ninja / vcpkg manifest mode (same stack as the Sgr A* project).
cmake_minimum_required(VERSION 3.25)

project(yf23_research_sim
    VERSION 0.0.1
    DESCRIPTION "Aerodynamics, flight dynamics and radar signature of the YF-23, from the equations up"
    LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(YF23_BUILD_TESTS   "Build Catch2 unit tests"            ON)
option(YF23_BUILD_BENCH   "Build Google Benchmark benchmarks"  OFF)
option(YF23_BUILD_SCIENCE "Build science studies"              OFF)
option(YF23_BUILD_ENGINE  "Build Vulkan engine"                OFF)

if(MSVC)
    # No fast-math: integrators and solvers must not be reordered.
    add_compile_options(/W4 /permissive- /EHsc /utf-8 /Zc:__cplusplus)
else()
    add_compile_options(-Wall -Wextra -Wpedantic)
endif()

if(YF23_BUILD_TESTS)
    enable_testing()
endif()

# Each folder joins the build once it has a CMakeLists.txt (we add them as we go).
foreach(dir physics science engine validation)
    if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/${dir}/CMakeLists.txt)
        add_subdirectory(${dir})
    endif()
endforeach()
