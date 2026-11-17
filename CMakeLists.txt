cmake_minimum_required(VERSION 3.16)
project(riemann-solver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_library(riemann_config src/config.cpp src/output.cpp)
target_include_directories(riemann_config PUBLIC include)

add_library(riemann_toro src/toro_cases.cpp)
target_include_directories(riemann_toro PUBLIC include)

add_library(riemann_export src/export_case.cpp src/profile_export.cpp src/xt_export.cpp src/pu_export.cpp)
target_include_directories(riemann_export PUBLIC include)
target_link_libraries(riemann_export PUBLIC riemann_config riemann_core)

add_library(riemann_core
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
target_include_directories(riemann_core PUBLIC include)

add_executable(riemann-solver main.cpp)
target_link_libraries(riemann-solver PRIVATE riemann_config riemann_core)

enable_testing()
add_executable(toro_tests tests/toro_tests.cpp)
target_link_libraries(toro_tests PRIVATE riemann_toro riemann_config riemann_core)
add_test(NAME toro_tests COMMAND toro_tests WORKING_DIRECTORY ${CMAKE_SOURCE_DIR})

add_executable(export_toro tools/export_toro.cpp)
target_link_libraries(export_toro PRIVATE riemann_toro riemann_export)

add_executable(export_case tools/export_case.cpp)
target_link_libraries(export_case PRIVATE riemann_export)

if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(riemann_config PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(riemann_core PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(riemann_toro PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(riemann_export PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(riemann-solver PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(toro_tests PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(export_toro PRIVATE -Wall -Wextra -Wpedantic)
    target_compile_options(export_case PRIVATE -Wall -Wextra -Wpedantic)
endif()
