# Add separate libraries/subdirectories
add_subdirectory("core")
add_subdirectory("flow")
add_subdirectory("ib")
add_subdirectory("plugins")
add_subdirectory("scalar")

add_library(mgletlib STATIC
    runinfo_mod.F90
    timeloop_mod.F90
)
set_source_files_properties(timeloop_mod.F90 PROPERTIES COMPILE_FLAGS
    $<$<STREQUAL:"${CMAKE_Fortran_COMPILER_ID}","GNU">:-fall-intrinsics>
)
target_link_libraries(mgletlib
    PUBLIC core
    PUBLIC flow
    PUBLIC ib
    PUBLIC plugins
    PUBLIC scalar
    PRIVATE HDF5::HDF5
    PRIVATE MPI::MPI_Fortran
    PRIVATE $<$<BOOL:${MGLET_OFFLOAD}>:mglet_openmp>
)

# Executable
add_executable(mglet
    mglet.F90
)
target_link_libraries(mglet
    PUBLIC mgletlib
    PRIVATE HDF5::HDF5
    PRIVATE MPI::MPI_Fortran
    PRIVATE $<$<BOOL:${MGLET_OFFLOAD}>:mglet_openmp>
)

# When using the NAG Fortran compiler, use the CXX linker (usually GCC),
# otherwise link with Fortran compiler
if (CMAKE_Fortran_COMPILER_ID STREQUAL "NAG")
    set_property(TARGET mglet PROPERTY LINKER_LANGUAGE CXX)
else ()
    set_property(TARGET mglet PROPERTY LINKER_LANGUAGE Fortran)
endif()
