# CMake build of goat, in place of the Makefile and config.mk:
#
#   cmake -S . -B builds/cmake [-DCMAKE_BUILD_TYPE=Debug]
#   cmake --build builds/cmake -j 2
#   cmake --install builds/cmake --prefix <install directory>
#   ctest --test-dir builds/cmake    (runs the COMPASS example)
#
# builds goat.exe and shapeopt.exe (goat_debug.exe, ... for the Debug build
# type), and with GOAT_BUILD_TESTS tests.exe and testc.exe, installs them in
# bin, and the scripts, input file stencils and examples in share/goat. CMake
# resolves the Fortran module dependencies, so the sources need no particular
# order.
#
# SuiteSparse (UMFPACK and CXSparse) is found through its CMake packages
# (SuiteSparse >= 7, add its prefix to CMAKE_PREFIX_PATH), or else in
# include/suitesparse and the library path, as installed by Linux
# distributions. BLAS/LAPACK is chosen with BLA_VENDOR, e.g. OpenBLAS.

cmake_minimum_required(VERSION 3.18)
project(goat
  DESCRIPTION "Grid Generation, Optimization and Adaptation Toolbox"
  HOMEPAGE_URL "https://github.com/LeCAD-PEG/goat"
  LANGUAGES C Fortran)

# A build in the source directory would overwrite the Makefile
if(PROJECT_SOURCE_DIR STREQUAL PROJECT_BINARY_DIR)
  message(FATAL_ERROR "Build goat in a separate directory, e.g. "
    "cmake -S . -B builds/cmake. Remove CMakeCache.txt and CMakeFiles first.")
endif()

include(GNUInstallDirs)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING
    "Release, or Debug for goat_debug.exe, ..." FORCE)
endif()

option(GOAT_BUILD_SHAPEOPT "Build shapeopt.exe" ON)
option(GOAT_BUILD_TESTS "Build the developer tests tests.exe and testc.exe" OFF)
option(GOAT_WITH_MUMPS "Use the MUMPS sparse solver, which needs MPI" OFF)
option(GOAT_WITH_SOLPS "Compile with -DSOLPS and link shapeopt.exe to the \
SOLPS-ITER B2.5 library in GOAT_B25LIBPATH" OFF)

# Installed executables find the libraries they were linked with
if(NOT DEFINED CMAKE_INSTALL_RPATH_USE_LINK_PATH)
  set(CMAKE_INSTALL_RPATH_USE_LINK_PATH ON)
endif()

# Dependencies
#=============
find_package(OpenMP REQUIRED COMPONENTS Fortran)
find_package(LAPACK REQUIRED)

set(GOAT_SUITESPARSE_LIBRARIES "")
foreach(package UMFPACK CXSparse)
  find_package(${package} CONFIG QUIET)
  if(TARGET SuiteSparse::${package})
    list(APPEND GOAT_SUITESPARSE_LIBRARIES SuiteSparse::${package})
  elseif(TARGET SuiteSparse::${package}_static)
    list(APPEND GOAT_SUITESPARSE_LIBRARIES SuiteSparse::${package}_static)
  endif()
endforeach()
list(LENGTH GOAT_SUITESPARSE_LIBRARIES found)
if(found EQUAL 2)
  message(STATUS "SuiteSparse packages: ${UMFPACK_DIR} ${CXSparse_DIR}")
else()
  find_path(SUITESPARSE_INCLUDE_DIR cs.h PATH_SUFFIXES suitesparse REQUIRED)
  find_library(UMFPACK_LIBRARY umfpack REQUIRED)
  find_library(CXSPARSE_LIBRARY cxsparse REQUIRED)
  message(STATUS "SuiteSparse: ${SUITESPARSE_INCLUDE_DIR} "
    "${UMFPACK_LIBRARY} ${CXSPARSE_LIBRARY}")
  add_library(goat_suitesparse INTERFACE)
  target_include_directories(goat_suitesparse
    INTERFACE ${SUITESPARSE_INCLUDE_DIR})
  target_link_libraries(goat_suitesparse
    INTERFACE ${UMFPACK_LIBRARY} ${CXSPARSE_LIBRARY})
  set(GOAT_SUITESPARSE_LIBRARIES goat_suitesparse)
endif()

if(GOAT_WITH_MUMPS)
  find_package(MPI REQUIRED COMPONENTS C Fortran)
  find_path(MUMPS_INCLUDE_DIR dmumps_struc.h PATH_SUFFIXES mumps REQUIRED)
  find_library(DMUMPS_LIBRARY dmumps REQUIRED)
  find_library(MUMPS_COMMON_LIBRARY mumps_common REQUIRED)
  set(GOAT_MUMPS_EXTRA_LIBRARIES "" CACHE STRING
    "Libraries MUMPS was built with, e.g. -lpord;-lmetis;-lscalapack")
  add_library(goat_mumps INTERFACE)
  target_include_directories(goat_mumps INTERFACE ${MUMPS_INCLUDE_DIR})
  target_link_libraries(goat_mumps INTERFACE
    ${DMUMPS_LIBRARY} ${MUMPS_COMMON_LIBRARY} ${GOAT_MUMPS_EXTRA_LIBRARIES}
    MPI::MPI_Fortran MPI::MPI_C)
  add_compile_definitions(MUMPS)
endif()

if(GOAT_WITH_SOLPS)
  set(GOAT_B25LIBPATH "" CACHE PATH "SOLPS-ITER B2.5 build directory with \
libb2.a, e.g. $SOLPSTOP/modules/B2.5/builds/standalone.$HOST_NAME.gfortran")
  if(NOT EXISTS "${GOAT_B25LIBPATH}/libb2.a")
    message(FATAL_ERROR "GOAT_WITH_SOLPS needs GOAT_B25LIBPATH with libb2.a")
  endif()
  find_library(NETCDF_LIBRARY netcdf REQUIRED)
  set(GOAT_SOLPS_EXTRA_LIBRARIES "$ENV{LD_NETCDF}" CACHE STRING
    "Further libraries of B2.5, e.g. $LD_NETCDF of SOLPS-ITER")
  separate_arguments(solps_extra_libraries UNIX_COMMAND
    "${GOAT_SOLPS_EXTRA_LIBRARIES}")
  add_compile_definitions(SOLPS)
endif()

# Compiler flags of config.mk, besides -O3 (Release) and -g (Debug)
#==================================================================
add_compile_options(
  "$<$<AND:$<CONFIG:Debug>,$<COMPILE_LANG_AND_ID:Fortran,GNU>>:-O0;-Wall;-Wno-unused-dummy-argument;-Wno-maybe-uninitialized;-Wno-uninitialized;-fcheck=all>"
  "$<$<AND:$<CONFIG:Debug>,$<COMPILE_LANG_AND_ID:C,GNU>>:-O0;-Wall>")

# All modules in one directory, searched by every target
set(CMAKE_Fortran_MODULE_DIRECTORY ${PROJECT_BINARY_DIR}/modules)

# Sources, as the wildcards of config.mk
#=======================================
file(GLOB clayer_sources CONFIGURE_DEPENDS src/Clayer/*.c)
file(GLOB core_sources CONFIGURE_DEPENDS
  src/Clayer/*.F90
  src/Constants/*.F90
  src/General/*.F90
  src/Auxiliary/*.F90
  src/Auxiliary/*/*.F90
  src/Numerics/*.F90
  src/Optimization/*.F90
  src/Modules/*.F90
  src/Modules/*.F
  src/Modules/Goat/*.F90
  src/Modules/GD/*.F90
  src/Modules/GA/*.F90
  src/Modules/GG/*.F90
  src/Drivers/Goat/*.F90)
file(GLOB shapeopt_sources CONFIGURE_DEPENDS
  src/Modules/ShapeOpt/*.F90
  src/Drivers/ShapeOpt/*.F90)
if(NOT GOAT_WITH_SOLPS)
  # The SOLPS cost function uses the B2.5 modules
  list(FILTER shapeopt_sources EXCLUDE REGEX "/sosmod_[^/]*\\.F90$")
endif()

# Libraries
#==========
add_library(goat_clayer STATIC ${clayer_sources})
target_include_directories(goat_clayer PUBLIC src/Clayer/Include)
target_link_libraries(goat_clayer PUBLIC ${GOAT_SUITESPARSE_LIBRARIES})

add_library(goat_core STATIC ${core_sources})
target_link_libraries(goat_core
  PUBLIC goat_clayer LAPACK::LAPACK OpenMP::OpenMP_Fortran)
if(GOAT_WITH_MUMPS)
  target_link_libraries(goat_core PUBLIC goat_mumps)
endif()

# Executables
#============
function(goat_executable name source)
  add_executable(${name} ${source})
  set_target_properties(${name} PROPERTIES SUFFIX ".exe" DEBUG_POSTFIX "_debug")
  install(TARGETS ${name} RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
endfunction()

goat_executable(goat Runfiles/Goat.F90)
target_link_libraries(goat PRIVATE goat_core)

if(GOAT_BUILD_SHAPEOPT)
  add_library(goat_shapeopt STATIC ${shapeopt_sources})
  target_link_libraries(goat_shapeopt PUBLIC goat_core)

  goat_executable(shapeopt Runfiles/ShapeOptimization.F90)
  target_link_libraries(shapeopt PRIVATE goat_shapeopt)
  if(GOAT_WITH_SOLPS)
    target_include_directories(goat_shapeopt PRIVATE ${GOAT_B25LIBPATH})
    foreach(object adStack b2mod_cdf smax smin)
      target_sources(shapeopt PRIVATE ${GOAT_B25LIBPATH}/${object}.o)
    endforeach()
    target_link_libraries(shapeopt PRIVATE ${GOAT_B25LIBPATH}/libb2.a
      ${NETCDF_LIBRARY} ${solps_extra_libraries})
  endif()
endif()

if(GOAT_BUILD_TESTS)
  goat_executable(tests Runfiles/Tests.F90)
  target_link_libraries(tests PRIVATE goat_core)

  goat_executable(testc Runfiles/Testc.c)
  target_link_libraries(testc PRIVATE goat_clayer)
endif()

# Scripts, input file stencils and examples, at ${GOATTOP} as in setup.csh,
# without executables and the output of runs in the source directory
#==========================================================================
foreach(directory scripts InputfilesStencils Examples)
  if(IS_DIRECTORY ${PROJECT_SOURCE_DIR}/${directory})
    install(DIRECTORY ${directory}
      DESTINATION ${CMAKE_INSTALL_DATADIR}/goat
      USE_SOURCE_PERMISSIONS
      PATTERN __pycache__ EXCLUDE
      PATTERN *.exe EXCLUDE
      PATTERN output EXCLUDE)
  endif()
endforeach()

# Examples run by ctest, e.g. ctest --test-dir builds/cmake -R COMPASS
#=====================================================================
# Each example is copied to Examples/<name> in the build directory and run
# there by goat.exe, with OMP_STACKSIZE of SETUP/openmp. goat stops without
# an error code on errors, so the test passes when it reports none.
enable_testing()
set(GOAT_EXAMPLE_TESTS COMPASS_16151_1150ms CACHE STRING
  "Examples run by ctest, a list of directory names in Examples")
foreach(example ${GOAT_EXAMPLE_TESTS})
  if(NOT IS_DIRECTORY ${PROJECT_SOURCE_DIR}/Examples/${example})
    message(FATAL_ERROR "GOAT_EXAMPLE_TESTS: no Examples/${example}")
  endif()
  add_test(NAME ${example}_copy
    COMMAND ${CMAKE_COMMAND} -E copy_directory
      ${PROJECT_SOURCE_DIR}/Examples/${example}
      ${PROJECT_BINARY_DIR}/Examples/${example})
  add_test(NAME ${example} COMMAND goat
    WORKING_DIRECTORY ${PROJECT_BINARY_DIR}/Examples/${example})
  set_tests_properties(${example}_copy PROPERTIES FIXTURES_SETUP ${example})
  set_tests_properties(${example} PROPERTIES
    FIXTURES_REQUIRED ${example}
    ENVIRONMENT OMP_STACKSIZE=512M
    PASS_REGULAR_EXPRESSION "Errorhandler: no recorded errors"
    TIMEOUT 3600)
endforeach()
