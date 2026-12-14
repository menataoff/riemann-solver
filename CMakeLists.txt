cmake_minimum_required(VERSION 3.16)
project(Prac15 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_library(prac15_config src/config.cpp src/output.cpp)
target_include_directories(prac15_config PUBLIC include)

add_library(prac15_toro src/toro_cases.cpp)
target_include_directories(prac15_toro PUBLIC include)

add_library(prac15_export src/export_case.cpp src/profile_export.cpp src/xt_export.cpp src/pu_export.cpp src/grid_case.cpp)
target_include_directories(prac15_export PUBLIC include)
target_link_libraries(prac15_export PUBLIC prac15_config prac15_grid)

add_library(prac15_riemann
    src/wave_function.cpp
    src/pressure_solver.cpp
    src/star_state.cpp
    src/wave_speeds.cpp
    src/sample_solution.cpp
    src/face_flux.cpp
    src/vacuum.cpp
    src/exact_riemann_solver.cpp
    src/exact_flux_solver.cpp
    src/solver_factory.cpp
)
target_include_directories(prac15_riemann PUBLIC include)

add_library(prac15_grid src/euler.cpp src/grid_scheme.cpp src/grid_physics.cpp src/finite_volume.cpp
    src/cross_scheme.cpp src/density_error.cpp)
target_include_directories(prac15_grid PUBLIC include)
target_link_libraries(prac15_grid PUBLIC prac15_riemann)

add_library(prac15_artifacts src/artifact_metrics.cpp)
target_include_directories(prac15_artifacts PUBLIC include)
target_link_libraries(prac15_artifacts PUBLIC prac15_grid)

add_executable(prac15 main.cpp)
target_link_libraries(prac15 PRIVATE prac15_export)

enable_testing()
add_executable(toro_tests tests/toro_tests.cpp)
target_link_libraries(toro_tests PRIVATE prac15_toro prac15_config prac15_riemann)
add_test(NAME toro_tests COMMAND toro_tests WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

add_executable(grid_tests tests/grid_tests.cpp)
target_link_libraries(grid_tests PRIVATE prac15_grid prac15_config prac15_toro)
add_test(NAME grid_tests COMMAND grid_tests WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
add_test(NAME grid_yaml COMMAND prac15 ${CMAKE_CURRENT_SOURCE_DIR}/examples/hw15a_sod.yaml)
set_tests_properties(grid_yaml PROPERTIES PASS_REGULAR_EXPRESSION "replacements=0")
add_test(NAME grid_yaml_viscous COMMAND prac15 ${CMAKE_CURRENT_SOURCE_DIR}/examples/viscous_boundaries.yaml)
set_tests_properties(grid_yaml_viscous PROPERTIES
    PASS_REGULAR_EXPRESSION "boundary_left=dirichlet boundary_right=robin viscosity=artificial")
add_test(NAME grid_yaml_cross COMMAND prac15 ${CMAKE_CURRENT_SOURCE_DIR}/examples/cross_sod.yaml)
set_tests_properties(grid_yaml_cross PROPERTIES
    PASS_REGULAR_EXPRESSION "boundary_left=dirichlet boundary_right=robin viscosity=artificial.*mesh=lagrangian")

add_executable(export_toro tools/export_toro.cpp)
target_link_libraries(export_toro PRIVATE prac15_toro prac15_export)

add_executable(export_part2 tools/export_part2.cpp)
target_link_libraries(export_part2 PRIVATE prac15_toro prac15_export)

add_executable(export_part3 tools/export_part3.cpp)
target_link_libraries(export_part3 PRIVATE prac15_toro prac15_config prac15_grid)

add_executable(export_part4 tools/export_part4.cpp)
target_link_libraries(export_part4 PRIVATE prac15_toro prac15_config prac15_grid)

add_executable(export_part5 tools/export_part5.cpp)
target_link_libraries(export_part5 PRIVATE prac15_config prac15_grid)

add_executable(export_part6 tools/export_part6.cpp)
target_link_libraries(export_part6 PRIVATE prac15_config prac15_toro prac15_artifacts)

add_executable(export_case tools/export_case.cpp)
target_link_libraries(export_case PRIVATE prac15_export)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(prac15_config PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(prac15_riemann PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(prac15_grid PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(prac15_artifacts PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(grid_tests PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(prac15_toro PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(prac15_export PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(prac15 PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(toro_tests PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(export_toro PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(export_part2 PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(export_part3 PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(export_part4 PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(export_part5 PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(export_part6 PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(export_case PRIVATE -Wall -Wextra -Wpedantic)
endif()
