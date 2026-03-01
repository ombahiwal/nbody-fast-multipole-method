cmake_minimum_required(VERSION 3.16.3)

project(ParallelNBodySimulation
        VERSION 1.0
        LANGUAGES CXX)

option(ENABLE_COVERAGE "Enable code coverage flags" OFF)

# Set default build type to Release
set(default_build_type "Release")
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    message(STATUS "Setting build type to '${default_build_type}' as none was specified.")
    set(CMAKE_BUILD_TYPE "${default_build_type}" CACHE STRING "Choose the type of build." FORCE)
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS "Debug" "Release" "MinSizeRel" "RelWithDebInfo")
endif()

# Define the library
set(LIBRARY_SOURCES 
    src/octree.cpp
    src/octree_pool.cpp
    src/barnes_hut.cpp
    src/fmm.cpp
    src/integration.cpp
    src/io.cpp
    src/kepler_to_cartesian.cpp
    src/tinyxml2.cpp
)

set(LIBRARY_NAME solar_system_lib)
add_library(${LIBRARY_NAME} STATIC ${LIBRARY_SOURCES})

# Set compiler flags
target_compile_features(${LIBRARY_NAME} PUBLIC cxx_std_17)
target_include_directories(${LIBRARY_NAME} PUBLIC include)
target_compile_options(${LIBRARY_NAME} PUBLIC
        $<$<CXX_COMPILER_ID:GNU,Clang>:-Wall -Wextra -Wpedantic -Werror>
        $<$<CXX_COMPILER_ID:MSVC>:/W4 /WX>
)

# Add safe optimization flags for Release builds
if(CMAKE_BUILD_TYPE STREQUAL "Release")
    target_compile_options(${LIBRARY_NAME} PRIVATE
        $<$<CXX_COMPILER_ID:GNU,Clang>:
            -O3                    # Maximum optimization
            -march=native          # Optimize for current CPU architecture
        >
    )
    message(STATUS "Release build: Added optimization flags (-O3 -march=native)")
endif()

target_compile_definitions(${LIBRARY_NAME} PUBLIC _USE_MATH_DEFINES)

# Check for optional and necessary dependencies
if(APPLE)
    # set(CMAKE_C_COMPILER "/usr/local/bin/gcc")
    # set(CMAKE_CXX_COMPILER "/usr/local/bin/g++")

    # OpenMP configuration
    set(OpenMP_C_FLAGS "-Xpreprocessor -fopenmp -I/opt/homebrew/Cellar/libomp/20.1.4/include/")
    set(OpenMP_CXX_FLAGS "-Xpreprocessor -fopenmp -I/opt/homebrew/Cellar/libomp/20.1.4/include/")
    set(OpenMP_C_LIB_NAMES "omp")
    set(OpenMP_omp_LIBRARY "/opt/homebrew/Cellar/libomp/20.1.4/lib/libomp.dylib")

    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
    set(CMAKE_EXE_LINKER_FLAGS "${CMAKE_EXE_LINKER_FLAGS} -L/opt/homebrew/Cellar/libomp/20.1.4/lib -lomp")
endif()

find_package(OpenMP REQUIRED)
target_link_libraries(${LIBRARY_NAME} PUBLIC OpenMP::OpenMP_CXX)

find_package(MPI REQUIRED)
target_link_libraries(${LIBRARY_NAME} PUBLIC MPI::MPI_CXX)

# Create the executable
add_executable(simulate src/main.cpp)
target_link_libraries(simulate PRIVATE ${LIBRARY_NAME})

# Apply safe optimization flags to executable
if(CMAKE_BUILD_TYPE STREQUAL "Release")
    target_compile_options(simulate PRIVATE
        $<$<CXX_COMPILER_ID:GNU,Clang>:
            -O3 -march=native
        >
    )
endif()

# Create orbital converter utility
add_executable(orbital_converter src/orbital_converter.cpp)
target_link_libraries(orbital_converter PRIVATE ${LIBRARY_NAME})

# Validation utility: compare direct O(N^2) vs FMM on small random systems
add_executable(validate_fmm tools/validate_fmm.cpp)
target_link_libraries(validate_fmm PRIVATE ${LIBRARY_NAME})

# Benchmark utility: compare forced rebuild vs reusable-tree uniform FMM timesteps
add_executable(fmm_reuse_bench tools/fmm_reuse_bench.cpp)
target_link_libraries(fmm_reuse_bench PRIVATE ${LIBRARY_NAME})

# Add tests
option(WITH_TESTS "Build the tests." ON)
if(WITH_TESTS)
    message(STATUS "Enable tests!")
    enable_testing()
    add_subdirectory(tests)
endif()

# Optional Doxygen documentation target.
find_package(Doxygen)
if(DOXYGEN_FOUND)
    add_custom_target(doxygen
        COMMAND ${DOXYGEN_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/Doxyfile
        WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}
        COMMENT "Generating API documentation with Doxygen"
        VERBATIM
    )
else()
    message(STATUS "Doxygen not found. Documentation target disabled.")
endif()
