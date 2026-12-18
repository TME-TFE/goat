# C routines
add_library(clayer_c STATIC
    ConstructMyCSparse.c ConvertMyCSparseToCS.c SpMM.c SpMMBasic.c SpMMV.c)

# Set the standard for the C layer
target_compile_features(clayer_c PUBLIC c_std_11)

# Add the headers
target_include_directories(clayer_c PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/Include)

# Link to SuiteSparse and common compile options
target_link_libraries(clayer_c PRIVATE
    goat_suitesparse
    goat_compile_options
)

# Fortran interface
add_library(clayer STATIC Clayer.F90 CSparseF.F90 CUtilities.F90)

setup_fortran_target(clayer)

target_link_libraries(clayer PUBLIC clayer_c)