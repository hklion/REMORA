# Unit tests: plain executables that return nonzero on failure, no framework.
# Each gets the "unit" ctest label, so `ctest -L unit` runs them alone and
# `ctest -LE unit` skips them.
set(remora_unit_test_exe_name remora_unit_tests)

add_executable(${remora_unit_test_exe_name}
  ${CMAKE_CURRENT_SOURCE_DIR}/REMORA_DateClock_test.cpp
)

# The lat-lon forcing arithmetic, in every build: the header it tests needs no NetCDF.
set(remora_latlon_test_exe_name remora_latlon_regrid_tests)
add_executable(${remora_latlon_test_exe_name}
  ${CMAKE_CURRENT_SOURCE_DIR}/REMORA_LatLonRegrid_test.cpp
)

# The boundary-strip refinement arithmetic, in every build, for the same reason.
set(remora_boundary_interp_test_exe_name remora_boundary_interp_tests)
add_executable(${remora_boundary_interp_test_exe_name}
  ${CMAKE_CURRENT_SOURCE_DIR}/REMORA_BoundaryInterp_test.cpp
)

# The coarse-to-fine interpolation of grid coordinates, in every build, for the same reason.
set(remora_staggered_bilinear_test_exe_name remora_staggered_bilinear_tests)
add_executable(${remora_staggered_bilinear_test_exe_name}
  ${CMAKE_CURRENT_SOURCE_DIR}/REMORA_StaggeredBilinear_test.cpp
)

add_executable(remora_tide_math_tests REMORA_TideMath_test.cpp)

# The KPP vertical mixing formulas, in every build, for the same reason.
set(remora_kpp_test_exe_name remora_kpp_tests)
add_executable(${remora_kpp_test_exe_name}
  ${CMAKE_CURRENT_SOURCE_DIR}/REMORA_KPP_test.cpp
)

# The Jerlov shortwave absorption profile, in every build, for the same reason.
set(remora_shortwave_test_exe_name remora_shortwave_tests)
add_executable(${remora_shortwave_test_exe_name}
  ${CMAKE_CURRENT_SOURCE_DIR}/REMORA_Shortwave_test.cpp
)

foreach (exe ${remora_unit_test_exe_name} ${remora_latlon_test_exe_name}
             ${remora_boundary_interp_test_exe_name} ${remora_staggered_bilinear_test_exe_name}
             remora_tide_math_tests ${remora_kpp_test_exe_name}
             ${remora_shortwave_test_exe_name})
  target_include_directories(${exe} PRIVATE
    ${PROJECT_SOURCE_DIR}/Source
    ${PROJECT_SOURCE_DIR}/Source/Utils
    ${PROJECT_SOURCE_DIR}/Source/IO
  )

  # AMReX supplies the inline and GPU qualifiers and the defines that go with
  # them.
  target_link_libraries(${exe} PRIVATE ${REMORA_AMREX_TARGET})

  # AMREX_GPU_HOST_DEVICE expands to __host__ __device__ in a GPU build, so this
  # has to go through the device compiler, as Source/ does.
  if (REMORA_ENABLE_CUDA)
    setup_target_for_cuda_compilation(${exe})
  endif ()
endforeach ()

add_test(NAME DateClock COMMAND ${remora_unit_test_exe_name})
set_tests_properties(DateClock PROPERTIES
  TIMEOUT 60
  LABELS "unit"
)

add_test(NAME LatLonRegrid COMMAND ${remora_latlon_test_exe_name})
set_tests_properties(LatLonRegrid PROPERTIES
  TIMEOUT 60
  LABELS "unit"
)

# The NetCDF readers against every file format the linked PnetCDF can create,
# NetCDF-4 included when PnetCDF has its NetCDF-4 driver. Two ranks, because the
# per-rank reader is collective and is tested with a rank that has nothing to read.
if (REMORA_ENABLE_PNETCDF)
  set(remora_ncformats_test_exe_name remora_ncformats_tests)
  add_executable(${remora_ncformats_test_exe_name}
    ${CMAKE_CURRENT_SOURCE_DIR}/REMORA_NCFormats_test.cpp
    ${PROJECT_SOURCE_DIR}/Source/IO/REMORA_NCInterface.cpp
    ${PROJECT_SOURCE_DIR}/Source/IO/REMORA_NCFile.cpp
  )
  target_include_directories(${remora_ncformats_test_exe_name} PRIVATE
    ${PROJECT_SOURCE_DIR}/Source/Utils
    ${PROJECT_SOURCE_DIR}/Source/IO
    ${PNETCDF_INCLUDE_DIRS}
  )
  target_compile_definitions(${remora_ncformats_test_exe_name} PRIVATE REMORA_USE_NETCDF)
  target_link_libraries(${remora_ncformats_test_exe_name} PRIVATE
    ${REMORA_AMREX_TARGET} ${PNETCDF_LINK_LIBRARIES})
  if (REMORA_ENABLE_CUDA)
    setup_target_for_cuda_compilation(${remora_ncformats_test_exe_name})
  endif ()

  set(remora_ncformats_fixture
      ${PROJECT_SOURCE_DIR}/Tests/test_files/NCFormats/nc_format_test_deflate.nc)
  if (REMORA_ENABLE_MPI)
    add_test(NAME NCFormats
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
              $<TARGET_FILE:${remora_ncformats_test_exe_name}> ${remora_ncformats_fixture})
  else ()
    add_test(NAME NCFormats
      COMMAND ${remora_ncformats_test_exe_name} ${remora_ncformats_fixture})
  endif ()
  # Also labelled regression so the PnetCDF CI, which runs -L regression, runs it:
  # nothing else there exercises the per-rank collective reads.
  set_tests_properties(NCFormats PROPERTIES
    TIMEOUT 60
    LABELS "regression;unit"
    WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
  )
endif ()

add_test(NAME BoundaryInterp COMMAND ${remora_boundary_interp_test_exe_name})
set_tests_properties(BoundaryInterp PROPERTIES
  TIMEOUT 60
  LABELS "unit"
)

add_test(NAME StaggeredBilinear COMMAND ${remora_staggered_bilinear_test_exe_name})
set_tests_properties(StaggeredBilinear PROPERTIES
  TIMEOUT 60
  LABELS "unit"
)

add_test(NAME KPP COMMAND ${remora_kpp_test_exe_name})
set_tests_properties(KPP PROPERTIES
  TIMEOUT 60
  LABELS "unit"
)

add_test(NAME Shortwave COMMAND ${remora_shortwave_test_exe_name})
set_tests_properties(Shortwave PROPERTIES
  TIMEOUT 60
  LABELS "unit"
)

add_test(NAME TideMath COMMAND remora_tide_math_tests)
set_tests_properties(TideMath PROPERTIES TIMEOUT 60 LABELS "unit")

if (REMORA_ENABLE_PNETCDF)
  add_executable(remora_tidal_boundary_tests
    REMORA_TidalBoundary_test.cpp
    ${PROJECT_SOURCE_DIR}/Source/IO/REMORA_NCTimeSeriesBoundary.cpp
    ${PROJECT_SOURCE_DIR}/Source/IO/REMORA_NCFile.cpp
    ${PROJECT_SOURCE_DIR}/Source/IO/REMORA_NCInterface.cpp)
  get_target_property(remora_tidal_include_dirs remora_srclib INCLUDE_DIRECTORIES)
  target_include_directories(remora_tidal_boundary_tests PRIVATE ${remora_tidal_include_dirs})
  target_compile_definitions(remora_tidal_boundary_tests PRIVATE REMORA_USE_NETCDF)
  target_link_libraries(remora_tidal_boundary_tests PRIVATE
    ${REMORA_AMREX_TARGET} ${PNETCDF_LINK_LIBRARIES})
  if (REMORA_ENABLE_CUDA)
    setup_target_for_cuda_compilation(remora_tidal_boundary_tests)
  endif ()
  add_test(NAME TidalBoundaryReader COMMAND
    ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
    $<TARGET_FILE:remora_tidal_boundary_tests> ${MPIEXEC_POSTFLAGS}
    data_dir=${PROJECT_SOURCE_DIR}/Tests/test_files/TidalBoundary)
  set_tests_properties(TidalBoundaryReader PROPERTIES TIMEOUT 60 PROCESSORS 2 LABELS "unit")
endif ()

# Build the native biology interface independently of the optional Fortran oracle.
add_executable(remora_biology_tests
  REMORA_Biology_test.cpp
  ${PROJECT_SOURCE_DIR}/Source/Biology/REMORA_Biology.cpp
  ${PROJECT_SOURCE_DIR}/Source/Biology/REMORA_FennelBiology.cpp
  ${PROJECT_SOURCE_DIR}/Source/Biology/REMORA_ECBBiology.cpp
)
get_target_property(remora_biology_include_dirs remora_srclib INCLUDE_DIRECTORIES)
target_include_directories(remora_biology_tests PRIVATE ${remora_biology_include_dirs})
target_link_libraries(remora_biology_tests PRIVATE ${REMORA_AMREX_TARGET})
# The parity diagnostics are header-only printf inside the Fennel kernel, so
# compile the test TU the way remora_srclib is compiled. The Fortran bridge
# stays out: it would pull the whole ROMS kernel into the link.
if (REMORA_ENABLE_BIOLOGY_DIAG)
  target_compile_definitions(remora_biology_tests
    PRIVATE REMORA_USE_BIOLOGY_DIAG)
endif ()
if (REMORA_ENABLE_CUDA)
  setup_target_for_cuda_compilation(remora_biology_tests)
endif ()
add_test(NAME BiologyInterface COMMAND remora_biology_tests)
set_tests_properties(BiologyInterface PROPERTIES TIMEOUT 60 LABELS "unit")

add_executable(remora_gls_math_tests REMORA_GLS_test.cpp)
target_include_directories(remora_gls_math_tests PRIVATE ${PROJECT_SOURCE_DIR}/Source/Utils)
target_link_libraries(remora_gls_math_tests PRIVATE ${REMORA_AMREX_TARGET})
if (REMORA_ENABLE_CUDA)
  setup_target_for_cuda_compilation(remora_gls_math_tests)
endif ()
add_test(NAME GLS_math COMMAND remora_gls_math_tests)
set_tests_properties(GLS_math PROPERTIES TIMEOUT 60 LABELS "unit;regression")

# The Debug CI job (ctest -L debug) runs every unit test: each takes well under a second, and
# Debug adds the array bounds checks and AMREX_ASSERT. (Tests/CTestList.cmake labels the
# regression tests in the debug list; a test can only be labelled in the directory that adds it.)
get_property(remora_unit_tests DIRECTORY PROPERTY TESTS)
foreach (test ${remora_unit_tests})
  set_property(TEST ${test} APPEND PROPERTY LABELS debug)
endforeach ()
