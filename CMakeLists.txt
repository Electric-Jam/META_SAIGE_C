cmake_minimum_required(VERSION 3.12)
project(MetaSAIGE_CPP VERSION 1.0.0)

# Set C++17 standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Set build type if not specified
if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

# Add compiler flags
set(CMAKE_CXX_FLAGS "-Wall -Wextra")
set(CMAKE_CXX_FLAGS_DEBUG "-g")
set(CMAKE_CXX_FLAGS_RELEASE "-O3")

# Try to find system libraries first, then conda
find_package(PkgConfig QUIET)

# Find Eigen3
find_path(EIGEN3_INCLUDE_DIR
    NAMES Eigen/Dense
    PATHS
        ${CMAKE_PREFIX_PATH}/include/eigen3
        ${CMAKE_PREFIX_PATH}/include
        $ENV{CONDA_PREFIX}/include/eigen3
        $ENV{CONDA_PREFIX}/include
        /usr/include/eigen3
        /usr/local/include/eigen3
        /opt/local/include/eigen3
)

if(EIGEN3_INCLUDE_DIR)
    message(STATUS "Found Eigen3: ${EIGEN3_INCLUDE_DIR}")
else()
    message(FATAL_ERROR "Eigen3 not found. Please install Eigen3 development headers.")
endif()

# Find R and Rcpp
find_program(R_EXECUTABLE NAMES R PATHS /home/parkej95/anaconda3/envs/R/bin)
if(R_EXECUTABLE)
    message(STATUS "Found R: ${R_EXECUTABLE}")
    execute_process(
        COMMAND ${R_EXECUTABLE} --slave --vanilla -e "cat(R.home('include'))"
        OUTPUT_VARIABLE R_INCLUDE_DIR
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
    execute_process(
        COMMAND ${R_EXECUTABLE} --slave --vanilla -e "cat(Rcpp:::CxxFlags())"
        OUTPUT_VARIABLE RCPP_CXXFLAGS
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
    execute_process(
        COMMAND ${R_EXECUTABLE} --slave --vanilla -e "cat(Rcpp:::LdFlags())"
        OUTPUT_VARIABLE RCPP_LDFLAGS
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
    message(STATUS "R include dir: ${R_INCLUDE_DIR}")
    message(STATUS "Rcpp CxxFlags: ${RCPP_CXXFLAGS}")
    message(STATUS "Rcpp LdFlags: ${RCPP_LDFLAGS}")
else()
    message(FATAL_ERROR "R not found. Please install R.")
endif()

# Find Boost
find_package(Boost COMPONENTS system filesystem program_options QUIET)
if(NOT Boost_FOUND)
    # Try to find boost manually
    find_path(Boost_INCLUDE_DIRS
        NAMES boost/version.hpp
        PATHS
            ${CMAKE_PREFIX_PATH}/include
            /usr/include
            /usr/local/include
            /opt/local/include
    )

    find_library(Boost_SYSTEM_LIBRARY
        NAMES boost_system libboost_system
        PATHS
            ${CMAKE_PREFIX_PATH}/lib
            /usr/lib
            /usr/local/lib
            /opt/local/lib
    )

    find_library(Boost_FILESYSTEM_LIBRARY
        NAMES boost_filesystem libboost_filesystem
        PATHS
            ${CMAKE_PREFIX_PATH}/lib
            /usr/lib
            /usr/local/lib
            /opt/local/lib
    )

    find_library(Boost_PROGRAM_OPTIONS_LIBRARY
        NAMES boost_program_options libboost_program_options
        PATHS
            ${CMAKE_PREFIX_PATH}/lib
            /usr/lib
            /usr/local/lib
            /opt/local/lib
    )

    if(Boost_INCLUDE_DIRS AND Boost_SYSTEM_LIBRARY AND Boost_FILESYSTEM_LIBRARY AND Boost_PROGRAM_OPTIONS_LIBRARY)
        set(Boost_LIBRARIES ${Boost_SYSTEM_LIBRARY} ${Boost_FILESYSTEM_LIBRARY} ${Boost_PROGRAM_OPTIONS_LIBRARY})
        message(STATUS "Found Boost manually: ${Boost_INCLUDE_DIRS}")
    else()
        message(WARNING "Boost not found. Building without Boost support.")
        set(Boost_INCLUDE_DIRS "")
        set(Boost_LIBRARIES "")
    endif()
endif()

# Include directories
include_directories(include)
include_directories(${EIGEN3_INCLUDE_DIR})
if(R_INCLUDE_DIR)
    include_directories(${R_INCLUDE_DIR})
    # Add Rcpp include directory
    execute_process(
        COMMAND ${R_EXECUTABLE} --slave --vanilla -e "cat(system.file('include', package='Rcpp'))"
        OUTPUT_VARIABLE RCPP_INCLUDE_DIR
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
    include_directories(${RCPP_INCLUDE_DIR})
endif()
if(Boost_INCLUDE_DIRS)
    include_directories(${Boost_INCLUDE_DIRS})
endif()

# Source files
set(SOURCES
    src/data_loader.cpp
    src/meta_analysis.cpp
    src/r_interface.cpp
    src/statistical_tests_rapi.cpp
    src/io_utils.cpp
    src/matrix_utils.cpp
)

# Header files
set(HEADERS
    include/data_loader.h
    include/meta_analysis.h
    include/statistical_tests.h
    include/r_interface.h
    include/io_utils.h
    include/matrix_utils.h
    include/common.h
)

# Get R libraries
if(R_EXECUTABLE)
    execute_process(
        COMMAND ${R_EXECUTABLE} --slave --vanilla -e "cat(R.home('lib'))"
        OUTPUT_VARIABLE R_LIB_DIR
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
    find_library(R_LIBRARY NAMES R PATHS ${R_LIB_DIR})
    message(STATUS "R library: ${R_LIBRARY}")
endif()

# Create library
add_library(metasaige_lib ${SOURCES} ${HEADERS})
if(Boost_LIBRARIES)
    target_link_libraries(metasaige_lib ${Boost_LIBRARIES})
endif()
if(R_LIBRARY)
    target_link_libraries(metasaige_lib ${R_LIBRARY})
endif()

# Main executable
add_executable(metasaige src/main.cpp)
target_link_libraries(metasaige metasaige_lib)
if(Boost_LIBRARIES)
    target_link_libraries(metasaige ${Boost_LIBRARIES})
endif()
if(R_LIBRARY)
    target_link_libraries(metasaige ${R_LIBRARY})
endif()

# Test executable (optional)
add_executable(test_metasaige test/test_main.cpp)
target_link_libraries(test_metasaige metasaige_lib)
if(Boost_LIBRARIES)
    target_link_libraries(test_metasaige ${Boost_LIBRARIES})
endif()

# Install targets
install(TARGETS metasaige DESTINATION bin)