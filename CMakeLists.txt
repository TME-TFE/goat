# Description
#------------
# Main CMakeLists file for building goat. Here, only some main general
# options are specified, e.g. compiler options etc (depending on the build),
# all dependencies etc are specified through cmakelists.txt files per 
# directory. External libraries are added as external projects in order
# to expose the required .mod files and enable automatic recompilation 
# if their sources should change. 

# Note: it is assumed that this cmake file is ran in single configuration
# mode. Configurations may differ of course, but multi-config builds
# are not supported (mainly due to lack of support for .mod files of
# fortran modules, which would result in rebuilds all the time)

# Preliminaries
#--------------
cmake_minimum_required(VERSION 3.23)

# Check if goat is compiled in standalone mode or as a submodule
set(GOAT_IS_TOP_LEVEL OFF)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    set(GOAT_IS_TOP_LEVEL ON)
    project(goat LANGUAGES C Fortran)
endif()

if(GOAT_IS_TOP_LEVEL AND NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Debug CACHE STRING "Build type" FORCE)
endif()

if(GOAT_IS_TOP_LEVEL)
    set(CMAKE_Fortran_STANDARD 2008)
    set(CMAKE_Fortran_STANDARD_REQUIRED ON)
    set(CMAKE_C_STANDARD 11)
    set(CMAKE_C_STANDARD_REQUIRED ON)
endif()

enable_language(C Fortran)

# Check if a SOLPS environment was loaded first, if so: throw warning
if(DEFINED ENV{SOLPSTOP})
    message(STATUS  
        "SOLPSTOP is defined which implies that setup.csh of SOLPS is sourced. This may lead to unexpected behavior - please use a clean terminal")
endif()

# Options for compiling parallel builds
option(GOAT_ENABLE_OPENMP "Enable OpenMP support" ON)

# Use goat-specific compilation options
option(GOAT_ENABLE_PROJECT_OPTIONS "Apply GOAT-specific compiler options" ON)

# Include cmake helper functions
#-------------------------------
include(cmake/SetupFortranTarget.cmake)

# Include BLAS/LAPACK 
#--------------------
# Check also if they are provided by a parent CMakeLists.txt file 
if(NOT TARGET BLAS::BLAS)
    find_package(BLAS REQUIRED)
endif()

if(NOT TARGET LAPACK::LAPACK)
    find_package(LAPACK REQUIRED)
endif()

# A parent can pass its SuiteSparse target(s) here. Otherwise, reuse a
# conventional SuiteSparse target if available, then fall back to library
# and header discovery for standalone builds.
set(GOAT_SUITESPARSE_TARGETS
    ""
    CACHE STRING
    "Parent-provided CMake target(s) for SuiteSparse")


# Preserve a parent-provided goat::suitesparse target rather than defining
# an alias with the same name.
set(_goat_suitesparse_preexisting FALSE)
if(TARGET goat::suitesparse)
    set(_goat_suitesparse_preexisting TRUE)
endif()

add_library(goat_suitesparse INTERFACE)
if(NOT _goat_suitesparse_preexisting)
    add_library(goat::suitesparse ALIAS goat_suitesparse)
endif()

# Check which suitesparse to use
set(_goat_suitesparse_resolved FALSE)

if(GOAT_SUITESPARSE_TARGETS) # explicit targets provided by the parent
    # Validate explicit target names early so a misspelled parent target
    # produces a clear configure-time error.
    foreach(_target IN LISTS GOAT_SUITESPARSE_TARGETS)
        if(NOT TARGET ${_target})
            message(FATAL_ERROR
                "GOAT_SUITESPARSE_TARGETS contains '${_target}', but that CMake target does not exist")
        endif()
    endforeach()
    target_link_libraries(goat_suitesparse INTERFACE
        ${GOAT_SUITESPARSE_TARGETS})
    set(_goat_suitesparse_resolved TRUE)
elseif(_goat_suitesparse_preexisting) # A pre-existing goat::suitesparse target exists from the parent
    target_link_libraries(goat_suitesparse INTERFACE
        goat::suitesparse)
    set(_goat_suitesparse_resolved TRUE)
endif()

# Discover the complete set required by GOAT: UMFPACK, CXSparse, their
# supporting SuiteSparse libraries, and the SuiteSparse headers.
if(NOT _goat_suitesparse_resolved)
    find_library(UMFPACK_LIB umfpack REQUIRED)
    find_library(AMD_LIB amd REQUIRED)
    find_library(CHOLMOD_LIB cholmod REQUIRED)
    find_library(COLAMD_LIB colamd REQUIRED)
    find_library(SUITESPARSECONFIG_LIB suitesparseconfig REQUIRED)
    find_library(CXSPARSE_LIB cxsparse REQUIRED)

    find_path(SUITESPARSE_INCLUDE_DIR
        NAMES cs.h
        PATH_SUFFIXES suitesparse
        REQUIRED)

    target_include_directories(goat_suitesparse INTERFACE
        ${SUITESPARSE_INCLUDE_DIR})
    target_link_libraries(goat_suitesparse INTERFACE
        ${UMFPACK_LIB}
        ${CHOLMOD_LIB}
        ${AMD_LIB}
        ${COLAMD_LIB}
        ${SUITESPARSECONFIG_LIB}
        ${CXSPARSE_LIB})
endif()

# Include openmp library
#-----------------------
# General openmp target library to link with if code uses openmp - will 
# be empty if no openmp is enabled, so openmp directives are ignored
add_library(goat_openmp INTERFACE) # empty if no openmp is present
add_library(goat::openmp ALIAS goat_openmp)
if(GOAT_ENABLE_OPENMP)
    message(STATUS "OpenMP enabled, compiling goat with OpenMP")
    if(NOT TARGET OpenMP::OpenMP_Fortran OR NOT TARGET OpenMP::OpenMP_C)
        find_package(OpenMP REQUIRED COMPONENTS C Fortran)
    endif()
    target_link_libraries(goat_openmp INTERFACE 
        OpenMP::OpenMP_Fortran
        OpenMP::OpenMP_C)
else()
    message(STATUS "OpenMP disabled, compiling goat without OpenMP")
endif() 
    



# Program dependencies
#---------------------
# tcsh shell 
if(GOAT_IS_TOP_LEVEL)
    find_program(TCSH_EXECUTABLE tcsh REQUIRED
        DOC "tcsh required for legacy submodule environment setup")
endif()

# Common target options
#----------------------
add_library(goat_compile_options INTERFACE)
add_library(goat::compile_options ALIAS goat_compile_options)

if(GOAT_ENABLE_PROJECT_OPTIONS)
    target_compile_options(goat_compile_options INTERFACE
        $<$<COMPILE_LANG_AND_ID:Fortran,GNU>:-Wall;-Wextra;-fdiagnostics-color=always;-Wno-unused-dummy-argument;-Wno-maybe-uninitialized;-Wno-compare-reals;-Wno-uninitialized>
        $<$<AND:$<COMPILE_LANGUAGE:Fortran>,$<CONFIG:Debug>>:-O0;-g;-fcheck=all;-fbacktrace>
        $<$<AND:$<COMPILE_LANGUAGE:Fortran>,$<CONFIG:Release>>:-O3;-g>
        $<$<COMPILE_LANG_AND_ID:C,GNU>:-Wall;-Wextra;-fdiagnostics-color=always>
    )
endif()

# Include source
#---------------
# Add subdirectory
add_subdirectory(src)
add_subdirectory(Runfiles)
