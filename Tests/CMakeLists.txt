if(WIN32)
    set(FCOMPARE_EXE ${CMAKE_BINARY_DIR}/Submodules/AMReX/Tools/Plotfile/*/amrex_fcompare.exe CACHE INTERNAL "Path to fcompare executable for regression tests")
    set(FEXTREMA_EXE ${CMAKE_BINARY_DIR}/Submodules/AMReX/Tools/Plotfile/*/amrex_fextrema.exe CACHE INTERNAL "Path to fextrema executable for regression tests")
else()
    set(FCOMPARE_EXE ${CMAKE_BINARY_DIR}/Submodules/AMReX/Tools/Plotfile/amrex_fcompare CACHE INTERNAL "Path to fcompare executable for regression tests")
    set(FEXTREMA_EXE ${CMAKE_BINARY_DIR}/Submodules/AMReX/Tools/Plotfile/amrex_fextrema CACHE INTERNAL "Path to fextrema executable for regression tests")
endif()
if(NOT REMORA_ENABLE_FCOMPARE)
    message(WARNING "REMORA_ENABLE_FCOMPARE is off, so amrex_fcompare and amrex_fextrema are not built: "
                    "the tests that compare plotfiles or check their extrema will fail. "
                    "Configure with -DREMORA_ENABLE_FCOMPARE=ON to run them.")
endif()
# Compares a run with dropped boxes (remora.drop_dry_boxes) against a full-layout run, which
# amrex_fcompare cannot do: their BoxArrays cover different cells.
add_executable(remora_subset_compare ${CMAKE_CURRENT_SOURCE_DIR}/tools/remora_subset_compare.cpp)
target_link_libraries(remora_subset_compare PRIVATE ${REMORA_AMREX_TARGET})
if (REMORA_ENABLE_CUDA)
  setup_target_for_cuda_compilation(remora_subset_compare)
endif ()
# Multi-config generators (MSVC) put the executable in a per-configuration subdirectory; the
# tests run it through sh, which expands the glob, as for FCOMPARE_EXE above
if(WIN32)
    set(SUBSET_COMPARE_EXE ${CMAKE_CURRENT_BINARY_DIR}/*/remora_subset_compare.exe)
else()
    set(SUBSET_COMPARE_EXE ${CMAKE_CURRENT_BINARY_DIR}/remora_subset_compare${CMAKE_EXECUTABLE_SUFFIX})
endif()

# The model test supplies its own entry point and uses the standalone problem setup.
add_executable(remora_gls_regrid tools/remora_gls_regrid.cpp
  ${PROJECT_SOURCE_DIR}/Exec/REMORA_Prob.cpp)
target_include_directories(remora_gls_regrid PRIVATE ${PROJECT_SOURCE_DIR}/Exec)
target_link_libraries(remora_gls_regrid PRIVATE remora_api)
if (REMORA_ENABLE_CUDA)
  setup_target_for_cuda_compilation(remora_gls_regrid)
endif ()
set_target_properties(remora_gls_regrid PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/Exec)

add_executable(remora_gls_correction tools/remora_gls_correction.cpp
  ${PROJECT_SOURCE_DIR}/Exec/REMORA_Prob.cpp)
target_include_directories(remora_gls_correction PRIVATE ${PROJECT_SOURCE_DIR}/Exec)
target_link_libraries(remora_gls_correction PRIVATE remora_api)
if (REMORA_ENABLE_CUDA)
  setup_target_for_cuda_compilation(remora_gls_correction)
endif ()
set_target_properties(remora_gls_correction PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/Exec)

include(${CMAKE_CURRENT_SOURCE_DIR}/CTestList.cmake)

add_subdirectory(Unit)
