cmake_minimum_required(VERSION 3.14...3.24)
project(solver LANGUAGES CXX)

find_package(yaml-cpp 0.8 QUIET)
if(NOT yaml-cpp_FOUND)
    include(FetchContent)
    set(YAML_CPP_BUILD_TESTS OFF CACHE BOOL "")
    set(YAML_CPP_BUILD_TOOLS OFF CACHE BOOL "")
    FetchContent_Declare(yaml-cpp
        URL https://codeload.github.com/jbeder/yaml-cpp/tar.gz/refs/tags/0.8.0
        URL_HASH SHA256=fbe74bbdcee21d656715688706da3c8becfd946d92cd44705cc6098bb23b3a16
    )
    FetchContent_MakeAvailable(yaml-cpp)
endif()

add_library(solver_core STATIC
    src/mpz_solver/mpz_solver.cpp
    src/data_manager/config.cpp
    src/data_manager/data_manager.cpp
    src/grid/grid.cpp
    src/grid/grid_2d.cpp
    src/grid/lagrange_grid.cpp
    src/solvers/solver.cpp
    src/solvers/solver_2d.cpp
    src/solvers/maccormack.cpp
    src/solvers/maccormack_2d.cpp
    src/solvers/eulerian.cpp
    src/solvers/lagrange.cpp
    src/solvers/cross.cpp
    src/viscosity/viscosity.cpp
    src/solvers/godunov.cpp
    src/solvers/rk3.cpp
    src/state/state.cpp
    src/reconstruction/semenov.cpp
    src/reconstruction/eno.cpp
    src/reconstruction/weno.cpp
    src/solvers/kolgan.cpp
    src/solvers/gkr.cpp
    src/solvers/linear.cpp
    src/schemes/linear_schemes.cpp
    src/riemann_solver/hll.cpp
    src/riemann_solver/roe.cpp
    src/riemann_solver/osher.cpp
    src/physics/physics.cpp
    src/riemann_solver/waves.cpp
    src/riemann_solver/riemann_solver.cpp
    src/physics/profiles.cpp
    src/diagnostics/diagnostics.cpp
)
target_compile_features(solver_core PUBLIC cxx_std_17)
target_include_directories(solver_core PUBLIC include)
target_link_libraries(solver_core PUBLIC yaml-cpp::yaml-cpp)

add_executable(solver src/main.cpp)
target_link_libraries(solver PRIVATE solver_core)

file(GLOB scripts CONFIGURE_DEPENDS scripts/*.cpp tests/*.cpp)
foreach(script IN LISTS scripts)
    get_filename_component(name "${script}" NAME_WE)
    add_executable(run_${name} EXCLUDE_FROM_ALL "${script}")
    target_link_libraries(run_${name} PRIVATE solver_core)
endforeach()

include(CTest)
if(BUILD_TESTING)
    find_package(Python3 REQUIRED COMPONENTS Interpreter)
    add_test(NAME check_solver COMMAND "${Python3_EXECUTABLE}" tests/check_solver.py $<TARGET_FILE:solver>)
    set_tests_properties(check_solver PROPERTIES WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}")
endif()
