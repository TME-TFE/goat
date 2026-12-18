# Goat program
#-------------
# Add main program as target
add_executable(goat
    Goat.F90)

setup_fortran_target(goat)

# Link
target_link_libraries(goat PRIVATE 
    goatmod_userinput 
    mod_global_environment 
    mod_plotter 
    goat_drivers)

# Link to additional external libraries
target_link_libraries(goat PRIVATE 
    goat_suitesparse
    BLAS::BLAS
    LAPACK::LAPACK
    goat_openmp)

# Installation
install(TARGETS goat
    RUNTIME DESTINATION .)
