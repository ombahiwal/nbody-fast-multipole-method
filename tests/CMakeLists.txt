project(ParallelNBodySimulationTests LANGUAGES C CXX)

cmake_minimum_required(VERSION 3.16.3)
# Enable testing
enable_testing()

# Lightweight GoogleTest-compatible harness (offline friendly)
add_library(gtest INTERFACE)
target_include_directories(gtest INTERFACE
    ${CMAKE_SOURCE_DIR}/third_party/gtestlite/include)

add_library(gtest_main STATIC
    ${CMAKE_SOURCE_DIR}/third_party/gtestlite/src/gtest_main.cpp)
target_link_libraries(gtest_main PUBLIC gtest)
target_compile_features(gtest_main PUBLIC cxx_std_17)

add_compile_definitions(TEST_PROJECT_ROOT="${CMAKE_SOURCE_DIR}")

# Include directories for the code under test
include_directories(${CMAKE_SOURCE_DIR})
include_directories(${CMAKE_SOURCE_DIR}/include) 
# Define tests for the project
add_executable(test_parse_time test_parse_time.cpp) 
target_link_libraries(test_parse_time PRIVATE gtest gtest_main) 
add_test(NAME test_parse_time COMMAND test_parse_time) 

add_executable(test_io test_io.cpp ../src/io.cpp)
target_link_libraries(test_io PRIVATE solar_system_lib gtest gtest_main)
add_test(NAME test_io COMMAND test_io)

add_executable(test_integration test_integration.cpp ../src/integration.cpp)
target_link_libraries(test_integration PRIVATE solar_system_lib gtest gtest_main)
add_test(NAME test_integration COMMAND test_integration)

add_executable(test_octree test_octree.cpp ../src/octree.cpp)
target_link_libraries(test_octree PRIVATE solar_system_lib gtest gtest_main)
add_test(NAME test_octree COMMAND test_octree)

add_executable(test_barnes_hut test_barnes_hut.cpp ../src/barnes_hut.cpp ../src/octree.cpp)
target_link_libraries(test_barnes_hut PRIVATE solar_system_lib gtest gtest_main)
add_test(NAME test_barnes_hut COMMAND test_barnes_hut)

add_executable(test_fmm test_fmm.cpp)
target_link_libraries(test_fmm PRIVATE solar_system_lib gtest gtest_main)
add_test(NAME test_fmm COMMAND test_fmm)


add_executable(test_parallel_omp test_parallel_omp.cpp ../src/barnes_hut.cpp ../src/octree.cpp)
target_link_libraries(test_parallel_omp PRIVATE solar_system_lib gtest gtest_main)
add_test(NAME test_parallel_omp COMMAND test_parallel_omp)


add_executable(test_kepler_conversion test_kepler_conversion.cpp ../src/kepler_to_cartesian.cpp)
target_link_libraries(test_kepler_conversion PRIVATE solar_system_lib gtest gtest_main)
add_test(NAME test_kepler_conversion COMMAND test_kepler_conversion)

add_executable(test_csv_conversion test_csv_conversion.cpp ../src/kepler_to_cartesian.cpp)
target_link_libraries(test_csv_conversion PRIVATE solar_system_lib gtest gtest_main)
add_test(NAME test_csv_conversion COMMAND test_csv_conversion)

add_executable(test_parallel_mpi test_parallel_mpi.cpp ../src/kepler_to_cartesian.cpp ../src/barnes_hut.cpp)
target_link_libraries(test_parallel_mpi PRIVATE solar_system_lib gtest gtest_main)
add_test(NAME test_parallel_mpi COMMAND test_parallel_mpi)

add_executable(test_global_energies test_global_energies.cpp ../src/kepler_to_cartesian.cpp)
target_link_libraries(test_global_energies PRIVATE solar_system_lib gtest gtest_main)
add_test(NAME test_global_energies COMMAND test_global_energies)


add_executable(test_acc_sym test_acc_sym.cpp ../src/kepler_to_cartesian.cpp)
target_link_libraries(test_acc_sym PRIVATE solar_system_lib gtest gtest_main)
add_test(NAME test_acc_sym COMMAND test_acc_sym)

add_executable(test_octree_pool test_octree_pool.cpp ../src/octree_pool.cpp ../src/octree.cpp)
target_link_libraries(test_octree_pool PRIVATE solar_system_lib gtest gtest_main)
add_test(NAME test_octree_pool COMMAND test_octree_pool)

add_executable(test_reference_positions test_reference_positions.cpp)
target_link_libraries(test_reference_positions PRIVATE solar_system_lib gtest gtest_main)
add_test(NAME test_reference_positions COMMAND test_reference_positions)



if(ENABLE_COVERAGE)
    include(CodeCoverage.cmake)
    # Append coverage compiler flags
    APPEND_COVERAGE_COMPILER_FLAGS()

    if (LCOV_PATH AND GENHTML_PATH)
        setup_target_for_coverage_lcov(
            NAME coverage
            EXECUTABLE ctest --output-on-failure
            DEPENDENCIES
                test_parse_time
                test_io
                test_integration
                test_octree
                test_barnes_hut
                test_fmm
                test_parallel_omp
                test_parallel_mpi
                test_kepler_conversion
                test_csv_conversion
                test_acc_sym
                test_global_energies
                test_octree_pool
                test_reference_positions
            LCOV_ARGS "--ignore-errors" "inconsistent" "--ignore-errors" "empty" "--ignore-errors" "unused"
            GENHTML_ARGS "--ignore-errors" "inconsistent" "--ignore-errors" "corrupt" "--ignore-errors" "category"
            EXCLUDE
              "${CMAKE_SOURCE_DIR}/build/*"
              "/usr/*"
              "${CMAKE_SOURCE_DIR}/test/*"
              "${CMAKE_SOURCE_DIR}/include/*"
            MINIMUM 80
        )
    else()
        message(WARNING "lcov/genhtml not found - coverage target disabled.")
    endif()
endif()
