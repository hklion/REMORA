
# Have CMake discover the number of cores on the node
include(ProcessorCount)
ProcessorCount(PROCESSES)

set(FCOMPARE_GOLD_FILES_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/REMORA_Gold_Files)

#=============================================================================
# Functions for adding tests / Categories of tests
#=============================================================================
function(resolve_test_exe TEST_DIR TEST_EXE OUT_VAR)
    if(WIN32)
        # Multi-config generators place binaries in a config subdir.
        set(${OUT_VAR} "${CMAKE_BINARY_DIR}/Exec/${TEST_DIR}/*/${TEST_EXE}.exe" PARENT_SCOPE)
    else()
        set(_exe_in_subdir "${CMAKE_BINARY_DIR}/Exec/${TEST_DIR}/${TEST_EXE}${CMAKE_EXECUTABLE_SUFFIX}")
        set(_exe_in_root  "${CMAKE_BINARY_DIR}/Exec/${TEST_EXE}${CMAKE_EXECUTABLE_SUFFIX}")
        if(EXISTS "${_exe_in_subdir}")
            set(${OUT_VAR} "${_exe_in_subdir}" PARENT_SCOPE)
        elseif(EXISTS "${_exe_in_root}")
            set(${OUT_VAR} "${_exe_in_root}" PARENT_SCOPE)
        else()
            # Fall back to the subdirectory path so the error message names an expected location.
            set(${OUT_VAR} "${_exe_in_subdir}" PARENT_SCOPE)
        endif()
    endif()
endfunction()

# Copies the test's inputs into its run directory and sets the MPI launch and default run-time
# options. The inputs come from test_files/<TEST_NAME>, or from test_files/<INPUT_NAME> when
# that is given, so several tests can share one case.
macro(setup_test)
    if(${ARGC} GREATER 0)
        set(CURRENT_TEST_SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/test_files/${ARGV0})
    else()
        set(CURRENT_TEST_SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/test_files/${TEST_NAME})
    endif()
    set(CURRENT_TEST_BINARY_DIR ${CMAKE_CURRENT_BINARY_DIR}/test_files/${TEST_NAME})
    set(PLOT_GOLD ${FCOMPARE_GOLD_FILES_DIRECTORY}/${TEST_NAME})

    file(MAKE_DIRECTORY ${CURRENT_TEST_BINARY_DIR})
    file(GLOB TEST_FILES "${CURRENT_TEST_SOURCE_DIR}/*")
    file(COPY ${TEST_FILES} DESTINATION "${CURRENT_TEST_BINARY_DIR}/")

    if(REMORA_ENABLE_MPI)
        set(NP 2)
        set(MPI_COMMANDS "${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${NP} ${MPIEXEC_PREFLAGS}")
    else()
        set(NP 1)
        unset(MPI_COMMANDS)
    endif()

    # Set some default runtime options for all tests in this category
    # Validate the land/sea masks everywhere in the suite; it is off by default at run time.
    # Fill every new array with NaN, as a Debug build does, so a Release run that reads a value
    # nobody set also shows NaN in its output instead of whatever the memory held.
    set(RUNTIME_OPTIONS "remora.check_mask_consistency=true fab.do_initval=1")

endmacro(setup_test)

# Standard regression test
function(add_test_r TEST_NAME TEST_EXE PLTFILE)

    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(FCOMPARE_TOLERANCE "-r 1e-11 --abs_tol 1.0e-11")
    set(FCOMPARE_FLAGS "-a ${FCOMPARE_TOLERANCE}")
    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} > ${TEST_NAME}.log && ${FCOMPARE_EXE} ${FCOMPARE_FLAGS} ${PLOT_GOLD} ${CURRENT_TEST_BINARY_DIR}/${PLTFILE}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_r)

function(add_test_r_hitol TEST_NAME TEST_EXE PLTFILE)
    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(FCOMPARE_TOLERANCE "-r 1e-5 --abs_tol 1.0e-5")
    set(FCOMPARE_FLAGS "-a ${FCOMPARE_TOLERANCE}")
    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} > ${TEST_NAME}.log && ${FCOMPARE_EXE} ${FCOMPARE_FLAGS} ${PLOT_GOLD} ${CURRENT_TEST_BINARY_DIR}/${PLTFILE}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_r_hitol)

# Regression test comparing against ANOTHER test's gold file. Use when a run is expected to
# reproduce an existing baseline exactly -- e.g. a high-resolution-bathymetry lane over a
# problem whose bathymetry is constant, where the average-down must be a no-op. Costs no new
# gold data, which is the point.
function(add_test_r_gold TEST_NAME TEST_EXE PLTFILE GOLD_NAME)

    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(FCOMPARE_TOLERANCE "-r 1e-11 --abs_tol 1.0e-11")
    set(FCOMPARE_FLAGS "-a ${FCOMPARE_TOLERANCE}")
    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} > ${TEST_NAME}.log && ${FCOMPARE_EXE} ${FCOMPARE_FLAGS} ${FCOMPARE_GOLD_FILES_DIRECTORY}/${GOLD_NAME} ${CURRENT_TEST_BINARY_DIR}/${PLTFILE}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_r_gold)

# Regression test that must agree with its OWN gold and DISAGREE with another one. Use for a
# feature whose whole point is to change the answer: a lane that silently stops doing anything
# (a misspelled parameter, a dropped branch) still matches its own gold, and only the
# disagreement clause catches it. Both clauses are needed -- fcompare aborts outright on a
# level-count mismatch, so a bare disagreement test would pass for the wrong reason.
function(add_test_r_differ TEST_NAME TEST_EXE PLTFILE OTHER_GOLD)

    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(FCOMPARE_TOLERANCE "-r 1e-11 --abs_tol 1.0e-11")
    set(FCOMPARE_FLAGS "-a ${FCOMPARE_TOLERANCE}")
    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} > ${TEST_NAME}.log && ${FCOMPARE_EXE} ${FCOMPARE_FLAGS} ${PLOT_GOLD} ${CURRENT_TEST_BINARY_DIR}/${PLTFILE} && ! ${FCOMPARE_EXE} ${FCOMPARE_FLAGS} ${FCOMPARE_GOLD_FILES_DIRECTORY}/${OTHER_GOLD} ${CURRENT_TEST_BINARY_DIR}/${PLTFILE}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_r_differ)

# Two inputs describing the SAME configuration by different routes must agree. Neither run is a
# baseline, so a translation layer -- per-side against per-variable boundary specification -- is
# covered without a gold file blessed by the code under test, and neither route can drift alone.
# OTHER_INPUT.i sits beside TEST_NAME.i and must use a different plotfile prefix.
#
# Agreement alone cannot catch a value that both routes read wrongly in the SAME way: two runs
# that each ignore an input agree perfectly. Extra arguments, "<tol> <var> <min> <max> ...", add
# a check_extrema.sh assertion on TEST_NAME's plotfile, to pin the magnitude of something that
# must not go degenerate. Pick <tol> loose enough to read as an order-of-magnitude claim rather
# than a blessed digit string.
function(add_test_equiv TEST_NAME OTHER_INPUT TEST_EXE PLTFILE OTHER_PLTFILE)

    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(FCOMPARE_TOLERANCE "-r 1e-11 --abs_tol 1.0e-11")
    set(FCOMPARE_FLAGS "-a ${FCOMPARE_TOLERANCE}")
    set(EXTREMA_CLAUSE "")
    if(NOT "${ARGN}" STREQUAL "")
        string(REPLACE ";" " " EXTREMA_ARGS "${ARGN}")
        set(EXTREMA_CLAUSE " && ${CMAKE_CURRENT_SOURCE_DIR}/check_extrema.sh ${FEXTREMA_EXE} ${CURRENT_TEST_BINARY_DIR}/${PLTFILE} ${EXTREMA_ARGS}")
    endif()
    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} > ${TEST_NAME}.log 2>&1 && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${OTHER_INPUT}.i ${RUNTIME_OPTIONS} > ${OTHER_INPUT}.log 2>&1 && ${FCOMPARE_EXE} ${FCOMPARE_FLAGS} ${CURRENT_TEST_BINARY_DIR}/${OTHER_PLTFILE} ${CURRENT_TEST_BINARY_DIR}/${PLTFILE}${EXTREMA_CLAUSE}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log;${CURRENT_TEST_BINARY_DIR}/${OTHER_INPUT}.log"
    )
endfunction(add_test_equiv)

# Test that a misconfigured input aborts, and aborts for the stated reason. The run must exit
# nonzero AND the log must carry the message, so a successful run, a different abort, and a
# segfault all fail. Deliberately not WILL_FAIL (which any nonzero exit satisfies) and not
# PASS_REGULAR_EXPRESSION (the model's stdout is redirected into the log, away from CTest).
# ABORT_SUBSTRING must be plain text. Note there is no ";" in the command: CMake would treat it
# as a list separator and hand sh -c two arguments, silently dropping everything after it.
function(add_test_abort TEST_NAME TEST_EXE ABORT_SUBSTRING)

    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    # amrex.signal_handling=0: on an abort, AMReX's handler writes a backtrace, running
    # addr2line on each frame, which takes several seconds a test and checks nothing here.
    set(test_command sh -c "! ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} amrex.signal_handling=0 > ${TEST_NAME}.log 2>&1 && grep -q -- \"${ABORT_SUBSTRING}\" ${TEST_NAME}.log")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_abort)

# Run the same input twice under different runtime options and require the two plotfiles to
# agree. For an invariant between two code paths -- neither run is a baseline, so this needs
# no gold data and cannot go stale against one. An optional last argument is the absolute
# tolerance, for two runs that should only be close.
function(add_test_r_selfcompare TEST_NAME TEST_EXE PLTFILE OPTIONS_A OPTIONS_B)

    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(ABS_TOL 1.0e-11)
    if(ARGC GREATER 5)
        set(ABS_TOL ${ARGV5})
    endif()
    set(FCOMPARE_TOLERANCE "-r 1e-11 --abs_tol ${ABS_TOL}")
    set(FCOMPARE_FLAGS "-a ${FCOMPARE_TOLERANCE}")
    set(test_command sh -c "mkdir -p runA runB && cd runA && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${OPTIONS_A} > ../${TEST_NAME}.log 2>&1 && cd ../runB && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${OPTIONS_B} >> ../${TEST_NAME}.log 2>&1 && cd .. && ${FCOMPARE_EXE} ${FCOMPARE_FLAGS} runA/${PLTFILE} runB/${PLTFILE}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_r_selfcompare)

# Run the same input twice under different runtime options and require the two plotfiles to
# DIFFER. For an option whose point is to change the answer, without a gold file: an option
# that silently does nothing makes the runs agree. Both plotfiles must exist, so a failed run
# cannot pass by leaving fcompare nothing to compare. fcompare must exist too: a missing
# executable also returns nonzero, which would otherwise count as a difference.
#
# Optional trailing arguments check run B as well, so a feature's own property and the check
# that it is engaged share the run: "EXTREMA <tol> <var> <min> <max> ..." (check_extrema.sh
# on run B's PLTFILE, as add_test_extrema), or "CONSERVATION <column> <bound> <below|above>
# ..." (check_conservation.sh on run B's integrated-quantity log, as add_test_conservation).
function(add_test_r_selfdiffer TEST_NAME TEST_EXE PLTFILE OPTIONS_A OPTIONS_B)

    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(B_CHECK "")
    set(B_OPTS "")
    if(ARGC GREATER 5)
        set(extra ${ARGN})
        list(POP_FRONT extra kind)
        string(REPLACE ";" " " extra "${extra}")
        if(kind STREQUAL "EXTREMA")
            set(B_CHECK " && ${CMAKE_CURRENT_SOURCE_DIR}/check_extrema.sh ${FEXTREMA_EXE} runB/${PLTFILE} ${extra}")
        elseif(kind STREQUAL "CONSERVATION")
            # As add_test_conservation; the log is opened for append, so remove a stale one
            set(B_OPTS "remora.v=1 remora.sum_interval=1 remora.sum_precision=12 remora.data_log=cons.log")
            set(B_CHECK " && ${CMAKE_CURRENT_SOURCE_DIR}/check_conservation.sh runB/cons.log ${extra}")
        else()
            message(FATAL_ERROR "add_test_r_selfdiffer(${TEST_NAME}): unknown check ${kind}")
        endif()
    endif()

    set(FCOMPARE_TOLERANCE "-r 1e-11 --abs_tol 1.0e-11")
    set(FCOMPARE_FLAGS "-a ${FCOMPARE_TOLERANCE}")
    set(test_command sh -c "mkdir -p runA runB && rm -f runB/cons.log && cd runA && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${OPTIONS_A} > ../${TEST_NAME}.log 2>&1 && cd ../runB && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${B_OPTS} ${OPTIONS_B} >> ../${TEST_NAME}.log 2>&1 && cd .. && test -d runA/${PLTFILE} && test -d runB/${PLTFILE} && test -x ${FCOMPARE_EXE} && ! ${FCOMPARE_EXE} ${FCOMPARE_FLAGS} runA/${PLTFILE} runB/${PLTFILE}${B_CHECK}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_r_selfdiffer)

# Run an input to the end with a checkpoint partway, restart a second run from CHKFILE, and
# require the two final plotfiles to agree: a restart must continue the run it was saved from.
# Needs no gold data.
function(add_test_restart TEST_NAME TEST_EXE PLTFILE CHKFILE)

    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(FCOMPARE_TOLERANCE "-r 1e-11 --abs_tol 1.0e-11")
    set(FCOMPARE_FLAGS "-a ${FCOMPARE_TOLERANCE}")
    set(test_command sh -c "mkdir -p runA runB && cd runA && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} > ../${TEST_NAME}.log 2>&1 && cd ../runB && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} remora.restart=../runA/${CHKFILE} remora.check_int=-1 >> ../${TEST_NAME}.log 2>&1 && cd .. && ${FCOMPARE_EXE} ${FCOMPARE_FLAGS} runA/${PLTFILE} runB/${PLTFILE}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_restart)

# As add_test_restart, but bitwise: every value of the restarted run's plotfile must have the
# same bit pattern as the continuous run's (remora_subset_compare at zero tolerance).
function(add_test_restart_exact TEST_NAME TEST_EXE PLTFILE CHKFILE)

    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(test_command sh -c "mkdir -p runA runB && cd runA && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} > ../${TEST_NAME}.log 2>&1 && cd ../runB && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} remora.restart=../runA/${CHKFILE} remora.check_int=-1 >> ../${TEST_NAME}.log 2>&1 && cd .. && ${SUBSET_COMPARE_EXE} runB/${PLTFILE} runA/${PLTFILE}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_restart_exact)

# Run one input under two sets of options whose layouts may differ -- box-to-rank assignment,
# or level-0 boxes left out by remora.drop_dry_boxes -- and require the second run to match the
# first bitwise on every cell of the second run's boxes, which amrex_fcompare cannot do when
# the BoxArrays differ. PLTFILE is compared, and CHKFILE too (every MultiFab in it) unless it
# is "none". INPUT_NAME picks the input file, so several tests can share one case. An extra
# argument is plain text the second run's output must contain, to show the options took effect.
# Write test_files/<TEST_NAME>/<TEST_NAME>.i in the build tree as BASE_NAME's input
# followed by test_files/<TEST_NAME>/<TEST_NAME>_additions.i, so a variant of a case does
# not copy the case itself. ParmParse reads the last occurrence of a setting, so the
# additions override the base. Call it before the add_test_* function that runs the test.
function(compose_test_input TEST_NAME BASE_NAME)
    compose_test_input_from_file(${TEST_NAME}
        ${CMAKE_CURRENT_SOURCE_DIR}/test_files/${BASE_NAME}/${BASE_NAME}.i ${ARGN})
endfunction(compose_test_input)

# As compose_test_input, with the base input given as a file path, e.g. an input in Exec/.
# The additions file may be left out, to run the base input as it is. An optional final
# argument names the test_files directory of the additions, so several tests can share one.
function(compose_test_input_from_file TEST_NAME base_file)
    set(add_name ${TEST_NAME})
    if(ARGC GREATER 2)
        set(add_name ${ARGV2})
    endif()
    set(add_file ${CMAKE_CURRENT_SOURCE_DIR}/test_files/${add_name}/${add_name}_additions.i)
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${base_file})
    file(READ ${base_file} base_text)
    set(add_text "")
    if (EXISTS ${add_file})
        set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${add_file})
        file(READ ${add_file} add_text)
    endif ()
    file(MAKE_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/test_files/${TEST_NAME})
    file(WRITE ${CMAKE_CURRENT_BINARY_DIR}/test_files/${TEST_NAME}/${TEST_NAME}.i
         "${base_text}\n${add_text}")
endfunction(compose_test_input_from_file)

# Run the case with OPTIONS_A and with OPTIONS_B and require the same answer, cell by cell
# (remora_subset_compare). An optional extra argument is a string run B's log must contain;
# a second one is a string run A's log must contain.
function(add_test_layout TEST_NAME INPUT_NAME TEST_EXE PLTFILE CHKFILE OPTIONS_A OPTIONS_B)

    setup_test(${INPUT_NAME})

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(CHK_CLAUSE "")
    if(NOT "${CHKFILE}" STREQUAL "none")
        set(CHK_CLAUSE " && ${SUBSET_COMPARE_EXE} --chk runB/${CHKFILE} runA/${CHKFILE}")
    endif()
    set(LOG_CLAUSE "")
    set(LOG_A_CLAUSE "")
    list(LENGTH ARGN n_logs)
    if(n_logs GREATER 0)
        list(GET ARGN 0 log_b)
        set(LOG_CLAUSE " && grep -q -- \"${log_b}\" ${TEST_NAME}.runB.log")
    endif()
    if(n_logs GREATER 1)
        list(GET ARGN 1 log_a)
        set(LOG_A_CLAUSE " && grep -q -- \"${log_a}\" ../${TEST_NAME}.log")
    endif()
    set(test_command sh -c "mkdir -p runA runB && cd runA && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${INPUT_NAME}.i ${RUNTIME_OPTIONS} ${OPTIONS_A} > ../${TEST_NAME}.log 2>&1${LOG_A_CLAUSE} && cd ../runB && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${INPUT_NAME}.i ${RUNTIME_OPTIONS} ${OPTIONS_B} > ../${TEST_NAME}.runB.log 2>&1 && cd .. && cat ${TEST_NAME}.runB.log >> ${TEST_NAME}.log && ${SUBSET_COMPARE_EXE} runB/${PLTFILE} runA/${PLTFILE}${CHK_CLAUSE}${LOG_CLAUSE}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_layout)

# A reference run that several add_test_layout_vs tests compare with: INPUT_NAME's case under
# OPTIONS, run once, in test_files/<REF_NAME>/run. It is a CTest fixture, so it runs before the
# tests that need it, also under ctest -R or -L picking only those.
function(add_layout_reference REF_NAME INPUT_NAME TEST_EXE OPTIONS)

    set(TEST_NAME ${REF_NAME})
    setup_test(${INPUT_NAME})

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(test_command sh -c "mkdir -p run && cd run && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${INPUT_NAME}.i ${RUNTIME_OPTIONS} ${OPTIONS} > ../${REF_NAME}.log 2>&1")

    add_test(${REF_NAME} ${test_command})
    set_tests_properties(${REF_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        FIXTURES_SETUP ${REF_NAME}
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${REF_NAME}.log"
    )
endfunction(add_layout_reference)

# As add_test_layout, with run A replaced by the reference run REF_NAME (add_layout_reference)
# of the same input, so tests that share a reference do not each repeat it. An optional extra
# argument is a string this test's run must print.
function(add_test_layout_vs TEST_NAME REF_NAME INPUT_NAME TEST_EXE PLTFILE CHKFILE OPTIONS_B)

    setup_test(${INPUT_NAME})

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(REF_DIR ${CMAKE_CURRENT_BINARY_DIR}/test_files/${REF_NAME}/run)
    set(CHK_CLAUSE "")
    if(NOT "${CHKFILE}" STREQUAL "none")
        set(CHK_CLAUSE " && ${SUBSET_COMPARE_EXE} --chk runB/${CHKFILE} ${REF_DIR}/${CHKFILE}")
    endif()
    set(LOG_CLAUSE "")
    if(NOT "${ARGN}" STREQUAL "")
        set(LOG_CLAUSE " && grep -q -- \"${ARGN}\" ${TEST_NAME}.log")
    endif()
    set(test_command sh -c "mkdir -p runB && cd runB && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${INPUT_NAME}.i ${RUNTIME_OPTIONS} ${OPTIONS_B} > ../${TEST_NAME}.log 2>&1 && cd .. && ${SUBSET_COMPARE_EXE} runB/${PLTFILE} ${REF_DIR}/${PLTFILE}${CHK_CLAUSE}${LOG_CLAUSE}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        FIXTURES_REQUIRED ${REF_NAME}
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_layout_vs)

# Run the input to its end, writing CHKFILE partway, and restart from CHKFILE twice, under
# OPTIONS_A and under OPTIONS_B, which give the restarted runs different box layouts. The two
# restarted runs must agree bitwise, cell by cell, in PLTFILE and in every MultiFab of the final
# checkpoint FINAL_CHKFILE (remora_subset_compare). The finer levels may be split into different
# boxes but must cover the same cells. An error that does not depend on the layout leaves the
# two in agreement, so the first must also match the continuous run's PLTFILE, to within
# CONTINUOUS_RTOL times the largest magnitude of each variable on each level. LOG_SUBSTRING is
# plain text both restarted runs' output must contain, to show the options took effect.
function(add_test_restart_layout TEST_NAME TEST_EXE PLTFILE CHKFILE FINAL_CHKFILE OPTIONS_A
         OPTIONS_B CONTINUOUS_RTOL LOG_SUBSTRING)

    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(RESTART "${RUNTIME_OPTIONS} remora.restart=../run0/${CHKFILE}")
    set(test_command sh -c "mkdir -p run0 runA runB && cd run0 && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} > ../${TEST_NAME}.log 2>&1 && cd ../runA && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RESTART} ${OPTIONS_A} > ../${TEST_NAME}.runA.log 2>&1 && cd ../runB && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RESTART} ${OPTIONS_B} > ../${TEST_NAME}.runB.log 2>&1 && cd .. && cat ${TEST_NAME}.runA.log ${TEST_NAME}.runB.log >> ${TEST_NAME}.log && grep -q -- \"${LOG_SUBSTRING}\" ${TEST_NAME}.runA.log && grep -q -- \"${LOG_SUBSTRING}\" ${TEST_NAME}.runB.log && ${SUBSET_COMPARE_EXE} runB/${PLTFILE} runA/${PLTFILE} && ${SUBSET_COMPARE_EXE} --chk runB/${FINAL_CHKFILE} runA/${FINAL_CHKFILE} && ${SUBSET_COMPARE_EXE} --rel_tol ${CONTINUOUS_RTOL} runA/${PLTFILE} run0/${PLTFILE}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_restart_layout)

# NetCDF history tests (PnetCDF builds). ncmpidiff compares two NetCDF files, headers and
# values; with -t abs,rel a value passes if it meets either tolerance. ncmpidump prints a
# file's values.
if (REMORA_ENABLE_PNETCDF)
    find_program(NCMPIDIFF_EXE ncmpidiff HINTS ${PNETCDF_PREFIX}/bin)
    find_program(NCMPIDUMP_EXE ncmpidump HINTS ${PNETCDF_PREFIX}/bin)
    if (NOT NCMPIDIFF_EXE OR NOT NCMPIDUMP_EXE)
        message(STATUS "ncmpidiff or ncmpidump not found; skipping the NetCDF history tests")
    endif ()
endif ()

# Run the case and compare its NetCDF history file NCFILE with the gold copy,
# REMORA_Gold_Files/<TEST_NAME>/<NCFILE>.
function(add_test_nc_history TEST_NAME TEST_EXE NCFILE)

    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} > ${TEST_NAME}.log 2>&1 && ${NCMPIDIFF_EXE} -t 1e-11,1e-11 ${PLOT_GOLD}/${NCFILE} ${NCFILE} >> ${TEST_NAME}.log 2>&1")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_nc_history)

# Run INPUT_NAME's case, an input written by compose_test_input, with OPTIONS_A and with
# OPTIONS_B, two sets of options that must not change the output, such as two box layouts, and
# require the two NetCDF history files NCFILE to be identical.
function(add_test_nc_layout TEST_NAME INPUT_NAME TEST_EXE NCFILE OPTIONS_A OPTIONS_B)

    setup_test(${INPUT_NAME})

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(test_command sh -c "mkdir -p runA runB && cd runA && ${MPI_COMMANDS} ${TEST_EXE} ${CMAKE_CURRENT_BINARY_DIR}/test_files/${INPUT_NAME}/${INPUT_NAME}.i ${RUNTIME_OPTIONS} ${OPTIONS_A} > ../${TEST_NAME}.log 2>&1 && cd ../runB && ${MPI_COMMANDS} ${TEST_EXE} ${CMAKE_CURRENT_BINARY_DIR}/test_files/${INPUT_NAME}/${INPUT_NAME}.i ${RUNTIME_OPTIONS} ${OPTIONS_B} >> ../${TEST_NAME}.log 2>&1 && cd .. && ${NCMPIDIFF_EXE} runA/${NCFILE} runB/${NCFILE} >> ${TEST_NAME}.log 2>&1")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_nc_layout)

# Run INPUT_NAME's case, an input written by compose_test_input, to the end, and again in two
# parts: to STOP_STEP, writing checkpoint chk<STOP_STEP>, then restarted from it. The
# restarted run continues the first part's NetCDF history file NCFILE, which must end up
# identical to the continuous run's.
function(add_test_nc_history_restart TEST_NAME INPUT_NAME TEST_EXE NCFILE STOP_STEP)

    setup_test(${INPUT_NAME})

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    string(LENGTH "${STOP_STEP}" n_digits)
    math(EXPR n_zeros "5 - ${n_digits}")
    string(REPEAT "0" ${n_zeros} zeros)
    set(CHKFILE "chk${zeros}${STOP_STEP}")
    set(RUN "${MPI_COMMANDS} ${TEST_EXE} ${CMAKE_CURRENT_BINARY_DIR}/test_files/${INPUT_NAME}/${INPUT_NAME}.i ${RUNTIME_OPTIONS}")
    set(test_command sh -c "mkdir -p runA runB && cd runA && ${RUN} > ../${TEST_NAME}.log 2>&1 && cd ../runB && ${RUN} remora.max_step=${STOP_STEP} remora.check_int=${STOP_STEP} remora.check_file=chk >> ../${TEST_NAME}.log 2>&1 && ${RUN} remora.restart=${CHKFILE} remora.check_int=-1 >> ../${TEST_NAME}.log 2>&1 && cd .. && ${NCMPIDIFF_EXE} runA/${NCFILE} runB/${NCFILE} >> ${TEST_NAME}.log 2>&1")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_nc_history_restart)

# Run INPUT_NAME's case with OPTIONS and check the ocean_time records of the history files it
# writes. Each further argument is "<file>=<t1>,<t2>,...": the file must hold exactly those
# times, in order, as ncmpidump prints them. See Tests/check_nc_times.sh. The files are removed
# before the run, so one left by an earlier run cannot pass.
function(add_test_nc_times TEST_NAME INPUT_NAME TEST_EXE OPTIONS)

    setup_test(${INPUT_NAME})

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    string(REPLACE ";" " " TIMES_ARGS "${ARGN}")
    string(REGEX REPLACE "=[^ ]*" "" NCFILES "${TIMES_ARGS}")
    set(test_command sh -c "rm -f ${NCFILES} && ${MPI_COMMANDS} ${TEST_EXE} ${CMAKE_CURRENT_BINARY_DIR}/test_files/${INPUT_NAME}/${INPUT_NAME}.i ${RUNTIME_OPTIONS} ${OPTIONS} > ${TEST_NAME}.log 2>&1 && ${CMAKE_CURRENT_SOURCE_DIR}/check_nc_times.sh ${NCMPIDUMP_EXE} ${TIMES_ARGS} >> ${TEST_NAME}.log 2>&1")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_nc_times)

# Assert how far an integrated quantity drifts over a run. INPUT_NAME picks the input file, so
# several tests can share one case; OPTIONS go on the command line; the remaining arguments are
# <column> <bound> <below|above> triples handed to check_conservation.sh.
function(add_test_conservation TEST_NAME INPUT_NAME TEST_EXE OPTIONS)

    setup_test(${INPUT_NAME})

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    # sum_integrated_quantities returns immediately below verbosity 1, and its default six
    # digits cannot resolve the drifts asserted on here. The data log is opened for append, so
    # a stale one from an earlier run would supply the wrong first row.
    set(SUM_OPTS "remora.v=1 remora.sum_interval=1 remora.sum_precision=12 remora.data_log=cons.log")
    string(REPLACE ";" " " CHECKS "${ARGN}")

    set(test_command sh -c "rm -f cons.log && ${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${INPUT_NAME}.i ${SUM_OPTS} ${OPTIONS} > ${TEST_NAME}.log 2>&1 && ${CMAKE_CURRENT_SOURCE_DIR}/check_conservation.sh cons.log ${CHECKS}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_conservation)

# Run INPUT_NAME's inputs with OPTIONS and pass if the run exits cleanly: for
# self-checking modes that abort on an inconsistency, so no gold file is needed.
function(add_test_run TEST_NAME INPUT_NAME TEST_EXE OPTIONS)

    setup_test(${INPUT_NAME})

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${INPUT_NAME}.i ${OPTIONS} > ${TEST_NAME}.log 2>&1 || (cat ${TEST_NAME}.log && false)")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_run)

# Run must succeed AND its log must contain LOG_SUBSTRING. For a code path whose answers are
# not worth blessing into a gold file, but which must keep reaching the named behavior.
function(add_test_log TEST_NAME TEST_EXE LOG_SUBSTRING)

    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i > ${TEST_NAME}.log 2>&1 && grep -q -- \"${LOG_SUBSTRING}\" ${TEST_NAME}.log")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_log)

# The run must succeed and its log must NOT contain LOG_SUBSTRING. The counterpart of
# add_test_log, for a warning that must stay quiet where it does not apply.
function(add_test_log_absent TEST_NAME TEST_EXE LOG_SUBSTRING)

    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i > ${TEST_NAME}.log 2>&1 && ! grep -q -- \"${LOG_SUBSTRING}\" ${TEST_NAME}.log")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 600
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_log_absent)

# Assert variables' min and max in a plotfile against values known from outside REMORA -- a
# closed-form reference, or constants that an initial condition must reproduce. Unlike a gold
# file this says what the numbers should BE, so it also catches a baseline that was wrong when
# it was blessed. Pass any number of <var> <min> <max> triples after TOL; they are all checked
# against a single model run. See Tests/check_extrema.sh for the comparison itself.
function(add_test_extrema TEST_NAME TEST_EXE PLTFILE TOL)

    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    string(REPLACE ";" " " EXTREMA_ARGS "${ARGN}")
    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} > ${TEST_NAME}.log && ${CMAKE_CURRENT_SOURCE_DIR}/check_extrema.sh ${FEXTREMA_EXE} ${CURRENT_TEST_BINARY_DIR}/${PLTFILE} ${TOL} ${EXTREMA_ARGS}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_extrema)

# Assert which refinement levels a run creates, and that it stays stationary while doing it.
# Grid structure is the only place a tagging bug shows: a criterion that has stopped tagging,
# or one that has started tagging the coastline, still writes a self-consistent plotfile, so
# fcompare alone cannot see it. MAX_LEVEL is the deepest level REMORA must build; 0 asserts
# that nothing was tagged. See Tests/check_max_level.sh for the assertion itself.
function(add_test_nlevels TEST_NAME TEST_EXE PLTFILE MAX_LEVEL)

    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(FCOMPARE_TOLERANCE "-r 1e-14 --abs_tol 1.0e-14")
    set(FCOMPARE_FLAGS "-a ${FCOMPARE_TOLERANCE}")
    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} > ${TEST_NAME}.log && ${CMAKE_CURRENT_SOURCE_DIR}/check_max_level.sh ${TEST_NAME}.log ${MAX_LEVEL} && ${FCOMPARE_EXE} ${FCOMPARE_FLAGS} ${CURRENT_TEST_BINARY_DIR}/plt00000 ${CURRENT_TEST_BINARY_DIR}/${PLTFILE}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_nlevels)

# Assert how far a refinement level reaches, and that the run stays stationary. Where
# add_test_nlevels checks which levels exist, this checks where one of them is, which is the
# only thing that distinguishes "the region the user asked to refine was refined" from "part
# of it was". Pass the level, the direction (0/1/2 for x/y/z), and the physical extent it must
# span. See Tests/check_level_extent.sh.
function(add_test_extent TEST_NAME TEST_EXE PLTFILE LEVEL DIM LO HI)

    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(FCOMPARE_TOLERANCE "-r 1e-14 --abs_tol 1.0e-14")
    set(FCOMPARE_FLAGS "-a ${FCOMPARE_TOLERANCE}")
    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} > ${TEST_NAME}.log && ${CMAKE_CURRENT_SOURCE_DIR}/check_level_extent.sh ${CURRENT_TEST_BINARY_DIR}/${PLTFILE} ${LEVEL} ${DIM} ${LO} ${HI} && ${FCOMPARE_EXE} ${FCOMPARE_FLAGS} ${CURRENT_TEST_BINARY_DIR}/plt00000 ${CURRENT_TEST_BINARY_DIR}/${PLTFILE}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_extent)

# Assert how many cells a refinement level covers. The third grid assertion, for a change that
# removes cells from inside a refined region while leaving its bounding box alone -- which
# neither add_test_nlevels nor add_test_extent can see. Summed over boxes, so it does not
# depend on how the region is chopped for load balance. No stationary comparison: use this for
# a case that is actually evolving. See Tests/check_level_cells.sh.
function(add_test_cells TEST_NAME TEST_EXE PLTFILE LEVEL NCELLS)

    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} > ${TEST_NAME}.log && ${CMAKE_CURRENT_SOURCE_DIR}/check_level_cells.sh ${CURRENT_TEST_BINARY_DIR}/${PLTFILE} ${LEVEL} ${NCELLS}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_cells)

# Stationary test -- compare with time 0
function(add_test_0 TEST_NAME TEST_EXE PLTFILE)
    setup_test()

    resolve_test_exe("${TEST_DIR}" "${TEST_EXE}" TEST_EXE)

    set(FCOMPARE_TOLERANCE "-r 1e-14 --abs_tol 1.0e-14")
    set(FCOMPARE_FLAGS "-a ${FCOMPARE_TOLERANCE}")
    set(test_command sh -c "${MPI_COMMANDS} ${TEST_EXE} ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${RUNTIME_OPTIONS} > ${TEST_NAME}.log && ${FCOMPARE_EXE} ${FCOMPARE_FLAGS} ${CURRENT_TEST_BINARY_DIR}/plt00000 ${CURRENT_TEST_BINARY_DIR}/${PLTFILE}")

    add_test(${TEST_NAME} ${test_command})
    set_tests_properties(${TEST_NAME}
        PROPERTIES
        TIMEOUT 5400
        PROCESSORS ${NP}
        WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}/"
        LABELS "regression"
        ATTACHED_FILES_ON_FAIL "${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.log"
    )
endfunction(add_test_0)

#=============================================================================
# Regression tests
#=============================================================================

add_test_r(DoublyPeriodic               "remora_exec" "plt00010")
add_test_r(Seamount                     "remora_exec" "plt00010")
compose_test_input(Seamount_zero_beta_plane_abort Seamount)
add_test_abort(Seamount_zero_beta_plane_abort "remora_exec" "gives f = 0 everywhere")
compose_test_input(Seamount_prob_hi_z_abort Seamount)
add_test_abort(Seamount_prob_hi_z_abort "remora_exec" "must be 0, the free surface at rest")
compose_test_input(Seamount_deep_bathymetry Seamount)
add_test_log(Seamount_deep_bathymetry "remora_exec" "deeper than the z-component of remora.prob_lo")
add_test_r(Advection                    "remora_exec" "plt00010")
# The bulk fluxes with the wind taken relative to the surface current. Over a uniform current, a
# step with the relative wind must match a step with the absolute wind less the subtracted part
# of the current (all values exact in binary).
compose_test_input(Advection_wind_minus_current Advection)
add_test_r_selfcompare(Advection_wind_minus_current "remora_exec" "plt00001"
    "remora.bulk_flux_relative_wind=true remora.uwind=5.5 remora.vwind=1.25"
    "remora.bulk_flux_relative_wind=false remora.uwind=5 remora.vwind=1")
compose_test_input(Advection_wind_minus_current_factor Advection)
add_test_r_selfcompare(Advection_wind_minus_current_factor "remora_exec" "plt00001"
    "remora.bulk_flux_relative_wind=true remora.bulk_flux_current_factor=0.5 remora.uwind=5.25 remora.vwind=1.125"
    "remora.bulk_flux_relative_wind=false remora.uwind=5 remora.vwind=1")
compose_test_input(Advection_wind_minus_current_no_bulk_abort Advection)
add_test_abort(Advection_wind_minus_current_no_bulk_abort "remora_exec"
    "remora.bulk_flux_relative_wind requires bulk flux")
compose_test_input(Advection_current_factor_abort Advection)
add_test_abort(Advection_current_factor_abort "remora_exec"
    "remora.bulk_flux_current_factor must be between 0 and 1")
compose_test_input(Advection_current_factor_unused_abort Advection)
add_test_abort(Advection_current_factor_unused_abort "remora_exec"
    "remora.bulk_flux_current_factor applies only with remora.bulk_flux_relative_wind=true")
# Shortwave penetration moves part of the surface shortwave below the top cell: with shortwave
# it must change the answer, and with none it must change nothing.
compose_test_input(Advection_sw_penetration Advection)
add_test_r_selfdiffer(Advection_sw_penetration "remora_exec" "plt00001"
    "remora.shortwave_penetration=true" "remora.shortwave_penetration=false")
compose_test_input(Advection_sw_penetration_no_sw Advection)
add_test_r_selfcompare(Advection_sw_penetration_no_sw "remora_exec" "plt00001"
    "remora.shortwave_penetration=true" "remora.shortwave_penetration=false")
compose_test_input(Advection_jerlov_type_abort Advection)
add_test_abort(Advection_jerlov_type_abort "remora_exec"
    "remora.jerlov_type must be I, IA, IB, II, III, 1C, 3C, 5C or 7C")
compose_test_input(Advection_sw_penetration_no_bulk_abort Advection)
add_test_abort(Advection_sw_penetration_no_bulk_abort "remora_exec"
    "remora.shortwave_penetration needs the surface shortwave radiation")
add_test_r(Advection_ML                 "remora_exec" "plt00010")
add_test_r(Upwelling                    "remora_exec" "plt00010")
add_test_r(Upwelling_GLS                "remora_exec" "plt00010")
add_test_r(Upwelling_NLEOS              "remora_exec" "plt00010")
add_test_r(Upwelling_qdrag              "remora_exec" "plt00010")
add_test_r(Upwelling_logdrag            "remora_exec" "plt00010")
add_test_r(Upwelling_Fennel             "remora_exec" "plt00010")
add_test_r(Upwelling_ECB                "remora_exec" "plt00003")
# KPP interior mixing. In a statically unstable column at rest, Akv and Akt must be the internal
# wave and convective values of ROMS lmd_vmix.F: 1e-6/sqrt(1e-7) + 0.01 and 1e-7/sqrt(1e-7) +
# 0.01 at the interior w-levels, so half that in the top and bottom cells of the plotfile.
compose_test_input(Upwelling_KPP_convection Upwelling)
add_test_extrema(Upwelling_KPP_convection "remora_exec" "plt00001" 1e-12
    Akv 0.0065811388301 0.01316227766  Akt 0.005158113883 0.010316227766)
compose_test_input(Upwelling_KPP_ri_smoothing_abort Upwelling)
add_test_abort(Upwelling_KPP_ri_smoothing_abort "remora_exec"
    "remora.kpp_ri_horavg and remora.kpp_ri_veravg need remora.kpp_ri_splines = false")
# The biology kernels must not depend on how CPU tiles split a box: run each model on
# Seamount, whose biology varies in both x and y, untiled and with small horizontal
# tiles, and require the two runs to agree bitwise. (Upwelling is uniform in x, so it
# cannot show a kernel that mixes up columns across x tile edges.)
compose_test_input(Seamount_Fennel_tiled Seamount)
add_test_layout(Seamount_Fennel_tiled Seamount_Fennel_tiled "remora_exec" "plt00003" "none"
    "remora.omp_tile_size=1024000 1024000 1024000" "remora.omp_tile_size=2 3 1024000")
compose_test_input(Seamount_ECB_tiled Seamount)
add_test_layout(Seamount_ECB_tiled Seamount_ECB_tiled "remora_exec" "plt00003" "none"
    "remora.omp_tile_size=1024000 1024000 1024000" "remora.omp_tile_size=2 3 1024000")
add_test_r(Channel_Test                 "remora_exec" "plt00010")
# Akv, Akt, tke and gls in a plotfile at initialization, against the values the inputs set
compose_test_input(Channel_Test_mixing_plot_vars Channel_Test)
add_test_extrema(Channel_Test_mixing_plot_vars "remora_exec" "plt00000" 1e-12
    Akv 1.0e-4 2.0e-4  Akt 5.0e-5 1.0e-4  tke 1.0e-5 1.0e-5  gls 2.0e-6 2.0e-6)
add_test_r(DoubleGyre                   "remora_exec" "plt00010")
# Walls on all sides, one box against six: the wall conditions fill every ghost face of the 2D
# velocities, so the exchange after them is skipped and the answer must not depend on the layout
add_test_layout(DoubleGyre_layout DoubleGyre "remora_exec" "plt00010" "none"
                "amr.max_grid_size=256"
                "amr.max_grid_size_x=27 amr.max_grid_size_y=54 amr.blocking_factor=1")
# Walls on all sides, one box against six, with the 2D velocities not exchanged after their
# boundary conditions on the fast steps (remora.cf_set_2d_bcs = 0): the barotropic fluxes
# on the box edges along a wall must still come out the same in every layout
add_test_layout(DoubleGyre_layout_bcs_unexchanged DoubleGyre "remora_exec" "plt00010" "none"
                "amr.max_grid_size=256 remora.cf_set_2d_bcs=0"
                "amr.max_grid_size_x=27 amr.max_grid_size_y=54 amr.blocking_factor=1 remora.cf_set_2d_bcs=0")
# The same with that exchange on the first fast step of each set only (remora.cf_set_2d_bcs = 2),
# so the record of which time levels had it is both set and cleared during the fast steps
add_test_layout(DoubleGyre_layout_bcs_first_exchanged DoubleGyre "remora_exec" "plt00010" "none"
                "amr.max_grid_size=256 remora.cf_set_2d_bcs=2"
                "amr.max_grid_size_x=27 amr.max_grid_size_y=54 amr.blocking_factor=1 remora.cf_set_2d_bcs=2")
add_test_r_hitol(BoundaryLayer          "remora_exec" "plt00010")
# Each way of forming the gradient Richardson number, and each smoothing of it, must change
# the answer once the wind has made shear
compose_test_input(BoundaryLayer_KPP_ri_splines BoundaryLayer)
add_test_r_selfdiffer(BoundaryLayer_KPP_ri_splines "remora_exec" "plt00010"
    "remora.kpp_ri_splines=true" "remora.kpp_ri_splines=false")
compose_test_input(BoundaryLayer_KPP_ri_horavg BoundaryLayer)
add_test_r_selfdiffer(BoundaryLayer_KPP_ri_horavg "remora_exec" "plt00010"
    "remora.kpp_ri_horavg=true" "remora.kpp_ri_horavg=false")
compose_test_input(BoundaryLayer_KPP_ri_veravg BoundaryLayer)
add_test_r_selfdiffer(BoundaryLayer_KPP_ri_veravg "remora_exec" "plt00010"
    "remora.kpp_ri_veravg=true" "remora.kpp_ri_veravg=false")
# Double diffusion must change the answer in a column in its diffusive convection regime
compose_test_input(BoundaryLayer_KPP_ddmix BoundaryLayer)
add_test_r_selfdiffer(BoundaryLayer_KPP_ddmix "remora_exec" "plt00010"
    "remora.kpp_ddmix=true" "remora.kpp_ddmix=false")
# The horizontal average of the Richardson number reads neighbouring columns, so KPP with it must
# not depend on how tiles split a box. BoundaryLayer has shear mixing and walls in x, though it is
# uniform in y.
compose_test_input(BoundaryLayer_KPP_tiled BoundaryLayer)
add_test_layout(BoundaryLayer_KPP_tiled BoundaryLayer_KPP_tiled "remora_exec" "plt00010" "none"
    "remora.omp_tile_size=1024000 1024000 1024000" "remora.omp_tile_size=2 3 1024000")
# The KPP surface boundary layer, its nonlocal transport under surface cooling, and the Shapiro
# filter of the layer depths must each change the answer
compose_test_input(BoundaryLayer_KPP_surface_layer BoundaryLayer)
add_test_r_selfdiffer(BoundaryLayer_KPP_surface_layer "remora_exec" "plt00010"
    "remora.kpp_surface_layer=true" "remora.kpp_surface_layer=false")
compose_test_input(BoundaryLayer_KPP_nonlocal BoundaryLayer)
add_test_r_selfdiffer(BoundaryLayer_KPP_nonlocal "remora_exec" "plt00010"
    "remora.kpp_nonlocal=true" "remora.kpp_nonlocal=false")
compose_test_input(BoundaryLayer_KPP_shapiro BoundaryLayer)
add_test_r_selfdiffer(BoundaryLayer_KPP_shapiro "remora_exec" "plt00010"
    "remora.kpp_shapiro=true" "remora.kpp_shapiro=false")
# The Shapiro filter reads neighbouring columns, so it must not depend on the tiling either
compose_test_input(BoundaryLayer_KPP_shapiro_tiled BoundaryLayer)
add_test_layout(BoundaryLayer_KPP_shapiro_tiled BoundaryLayer_KPP_shapiro_tiled "remora_exec"
    "plt00010" "none"
    "remora.omp_tile_size=1024000 1024000 1024000" "remora.omp_tile_size=2 3 1024000")
# A restart must carry the surface boundary layer depth, which the next step starts from
compose_test_input(BoundaryLayer_KPP_restart BoundaryLayer)
add_test_restart_exact(BoundaryLayer_KPP_restart "remora_exec" "plt00010" "chk00005")
compose_test_input(BoundaryLayer_KPP_nonlocal_abort BoundaryLayer)
add_test_abort(BoundaryLayer_KPP_nonlocal_abort "remora_exec"
    "remora.kpp_nonlocal needs remora.kpp_surface_layer = true")
compose_test_input(BoundaryLayer_KPP_shapiro_abort BoundaryLayer)
add_test_abort(BoundaryLayer_KPP_shapiro_abort "remora_exec"
    "remora.kpp_shapiro needs remora.kpp_surface_layer or remora.kpp_bottom_layer = true")
# The KPP bottom boundary layer must change the answer. BoundaryLayer starts at rest, so its
# bottom layer has no thickness in the first steps.
compose_test_input(Channel_Test_KPP_bottom_layer Channel_Test)
add_test_r_selfdiffer(Channel_Test_KPP_bottom_layer "remora_exec" "plt00010"
    "remora.kpp_bottom_layer=true" "remora.kpp_bottom_layer=false")
# The Shapiro filter of the bottom layer height must change the answer, and must not depend on
# the tiling. Channel_Test varies in both x and y.
compose_test_input(Channel_Test_KPP_bottom_shapiro Channel_Test)
add_test_r_selfdiffer(Channel_Test_KPP_bottom_shapiro "remora_exec" "plt00010"
    "remora.kpp_shapiro=true" "remora.kpp_shapiro=false")
compose_test_input(Channel_Test_KPP_bottom_tiled Channel_Test)
add_test_layout(Channel_Test_KPP_bottom_tiled Channel_Test_KPP_bottom_tiled "remora_exec"
    "plt00010" "none"
    "remora.omp_tile_size=1024000 1024000 1024000" "remora.omp_tile_size=2 3 1024000")
# The KPP nonlocal transport carries the salt left by evaporation down. The minimum is the initial
# salinity. The maximum is the present answer; without the nonlocal transport it is 4.6e-4
# lower.
compose_test_input(DoublyPeriodic_KPP_nonlocal_salt DoublyPeriodic)
add_test_extrema(DoublyPeriodic_KPP_nonlocal_salt "remora_exec" "plt00004" 3e-4
    salt 35 35.0056)
# KPP through a regrid. Every column is the same and at rest, so the velocities stay zero only
# if a refined level that appears and then grows takes over the boundary layer heights.
compose_test_input(DoublyPeriodic_KPP_ML_regrid DoublyPeriodic)
add_test_extrema(DoublyPeriodic_KPP_ML_regrid "remora_exec" "plt00008" 1e-12
    x_velocity 0 0  y_velocity 0 0  z_velocity 0 0)
# A uniform current that turns in time, over a flat bottom: the vertical velocity is exactly zero.
# A subcycled patch disturbs it, by 7e-4 m/s if the parent's barotropic flux is held over its step.
# With remora.cf_flux_trend it must stay below 1.5e-4 m/s.
compose_test_input(DoublyPeriodic_ML_flux_trend DoublyPeriodic)
add_test_extrema(DoublyPeriodic_ML_flux_trend "remora_exec" "plt00021" 1.5e-4  z_velocity 0 0)
# The trend needs the previous step's flux, which a restart must take from the checkpoint
compose_test_input_from_file(DoublyPeriodic_ML_flux_trend_restart
    ${CMAKE_CURRENT_BINARY_DIR}/test_files/DoublyPeriodic_ML_flux_trend/DoublyPeriodic_ML_flux_trend.i)
add_test_restart_exact(DoublyPeriodic_ML_flux_trend_restart "remora_exec" "plt00021" "chk00010")
# The step after a refined level comes back has no previous flux to take a trend from, so it must
# hold the flux, as without the option
compose_test_input_from_file(DoublyPeriodic_ML_flux_trend_return
    ${CMAKE_CURRENT_BINARY_DIR}/test_files/DoublyPeriodic_ML_flux_trend/DoublyPeriodic_ML_flux_trend.i)
add_test_r_selfcompare(DoublyPeriodic_ML_flux_trend_return "remora_exec" "plt00012"
    "remora.cf_flux_trend=0" "remora.cf_flux_trend=1")
# Imposed on the first fast step alone, the trend would change the transport
compose_test_input_from_file(DoublyPeriodic_ML_flux_trend_schedule_abort
    ${CMAKE_CURRENT_BINARY_DIR}/test_files/DoublyPeriodic_ML_flux_trend/DoublyPeriodic_ML_flux_trend.i)
add_test_abort(DoublyPeriodic_ML_flux_trend_schedule_abort "remora_exec"
    "remora.cf_flux_trend needs remora.cf_set_2d_bcs = 1 or remora.cf_impose_flux = 1")
# An analytic grid's x_rho starts at prob_lo, where the problem places its cells: the bathymetry,
# a function of x_rho, gives the initial volume computed from the closed form in the input.
compose_test_input(BoundaryLayer_prob_lo_coords BoundaryLayer)
add_test_log(BoundaryLayer_prob_lo_coords "remora_exec" "VOLUME *= *18708829785.3")
add_test_r(DogboneAnalytic              "remora_exec" "plt00010")
add_test_r(DogboneAnalytic_MLvel        "remora_exec" "plt_ml00010")
# MLvel with cf_avgdown_volume_weighted: must match its own gold and differ from MLvel's, so
# the volume-weighted path runs in CI and a flag that silently does nothing is caught.
add_test_r_differ(DogboneAnalytic_MLvel_volavg "remora_exec" "plt_ml00010" DogboneAnalytic_MLvel)
add_test_r(DogboneAnalytic_MLquad       "remora_exec" "plt_ml_quad00010")
# A refined patch whose low x edge lies on the periodic seam. The only lane whose fine level
# touches a periodic boundary, so the only one that holds the periodic-boundary handling in
# BuildMask, fill_ghost_kcomps, FillCoarsePatchMap and the ubar/vbar average-down in place.
# Also the only multi-level lane with Coriolis on. Its gold is from one rank, one box per
# level; under MPI the level-1 box splits at j = 30, so it also holds the interface ghost
# refresh after set_2d_cf_bcs, without which the answer depended on the box layout.
add_test_r(Channel_Test_ML_seam         "remora_exec" "plt00010")

#=============================================================================
# Time subcycling on refined levels (remora.do_substep)
#
# The default path's answers are pinned by Advection_ML and the two DogboneAnalytic_ML gold
# lanes. These assert behaviour those cannot: that subcycling actually engages, and that the
# two drivers still agree where they should. Here, level 1 receives dt[0]/2 (fixed_dt = 100,
# ref_ratio = 2).
#=============================================================================
add_test_log(Advection_ML_subcycle      "remora_exec" "with dt = 50")

# The load-bearing one: at a timestep ratio of 1 the recursive driver must reproduce
# timeStepML, separating a broken driver from the answer changes subcycling legitimately
# makes. With DogboneAnalytic_ML_conservation_lockstep it is one of the two things still
# holding lockstep in place.
# do_reflux is off in the subcycled run because it is a correction the lockstep driver does
# not apply at all, so leaving it on would compare a feature rather than the drivers. It
# moves the tracer by 3e-4 here, well clear of the tolerance.
add_test_r_selfcompare(Advection_ML_subcycle_identity "remora_exec" "plt00005"
                       "remora.do_substep=0"
                       "remora.do_substep=1 remora.dt_ref_ratio=1 remora.do_reflux=0")

# Advection has a flat bottom, so D matches across the interface and set_2d_cf_bcs reduces to
# the interpolation it replaces. This lane has varying bathymetry and a refinement ratio of 3,
# so the mass-flux form is actually exercised.
add_test_log(DogboneAnalytic_ML_subcycle "remora_exec" "3 x 3          3          60       0.6667")

#=============================================================================
# Conservation
#
# Advection is doubly periodic and DogboneAnalytic is closed by slipwalls, so in both nothing
# can leave the domain and the totals have to hold. Bounds come from measurement, not from
# taste; the numbers each one is separating are in the comments.
#=============================================================================

# Tracer mass. Refluxing takes the drift from 7.8e-5 to below what 12 digits can resolve.
add_test_conservation(Advection_ML_conservation Advection_ML_subcycle "remora_exec"
                      "remora.max_step=20 remora.do_reflux=1 remora.reflux_clamp=0"
                      tracer 1e-10 below)

# The control, and the reason the lane above means anything: without refluxing the same run
# must drift. If this ever passes by conserving, the case has stopped exercising the
# correction -- no interface, no gradient across it, or a no-op -- and its partner above is
# proving nothing.
add_test_conservation(Advection_ML_conservation_control Advection_ML_subcycle "remora_exec"
                      "remora.max_step=20 remora.do_reflux=0"
                      tracer 1e-6 above)

# Three levels, where the correction at the 1/2 interface has to be accumulated over several
# steps of level 1 before it is applied. A two-level case refluxes once per step of the only
# coarse level there is, so it passes whether or not that accumulation is right.
add_test_conservation(Advection_3L_conservation Advection_3L_conservation "remora_exec"
                      "remora.max_step=20 remora.do_reflux=1 remora.reflux_clamp=0"
                      tracer 1e-10 below)

# A uniform tracer must stay uniform through refluxing where the patch edge crosses sloping
# bathymetry. It measures within 1.3e-7 after 10 steps, against a bound of 1e-5. See the input for
# why the layers differ.
compose_test_input(Seamount_ML_uniform_salt Seamount)
add_test_extrema(Seamount_ML_uniform_salt "remora_exec" "plt00010" 1e-5
                 salt 32.0 32.0)

# Its control. A run without refluxing keeps the salinity exactly uniform too, so the lane above
# also passes with the correction off; turning it off must change the answer.
compose_test_input_from_file(Seamount_ML_uniform_salt_control
    ${CMAKE_CURRENT_BINARY_DIR}/test_files/Seamount_ML_uniform_salt/Seamount_ML_uniform_salt.i)
add_test_r_selfdiffer(Seamount_ML_uniform_salt_control "remora_exec" "plt00010"
                      "remora.do_reflux=1" "remora.do_reflux=0")

# A dye where the cells are not all the same width. Every case above has uniform pm and pn, so
# the register gives the coarse cell next to the patch the right amount whatever area it weights
# the fine fluxes by. Here only the receiving cell's own pm*pn does (#961): the 20 steps conserve
# to below what 12 digits resolve, and weighting by the face average of pm*pn drifts 2.3e-9.
add_test_conservation(BoundaryLayer_ML_conservation BoundaryLayer_ML_conservation "remora_exec"
                      "remora.do_reflux=1" tracer 1e-10 below)

# Its control, for the same reason as the others: without refluxing the run drifts 4.9e-8.
add_test_conservation(BoundaryLayer_ML_conservation_control BoundaryLayer_ML_conservation "remora_exec"
                      "remora.do_reflux=0" tracer 1e-8 above)

# The fine-to-coarse velocity average must be ROMS's fine2coarse mean over ratio x ratio fine
# faces. check_cf_avgdown recomputes it the way ROMS does and aborts past check_cf_tol, so
# reaching the printed line, which it prints only once the fine velocity is nonzero, is the
# assertion. Ratio 5, the smallest at which the stencil is wider than one fine face on each
# side of the coarse face: 7e-16 relative, against a tolerance of 1e-12.
compose_test_input(Seamount_ML_r5_avgdown Seamount)
add_test_log(Seamount_ML_r5_avgdown "remora_exec" "CF average-down stencil")
# The same with land under part of the stencil, for x-faces and y-faces, where the mean is over
# the wet fine faces only, and with ubar and vbar checked too: 6e-16 relative, against a
# tolerance of 1e-12.
compose_test_input(DogboneAnalytic_MLmask_r5_avgdown DogboneAnalytic_MLmask)
add_test_log(DogboneAnalytic_MLmask_r5_avgdown "remora_exec" "CF average-down stencil")

# ubar and vbar handed back as transport (remora.cf_avgdown_bar_transport, #1032): over the
# seamount's flank, with the parent's h the mean of the fine h, the parent's transport under the
# patch must equal the sum of the fine transports to check_cf_tol. check_cf_avgdown aborts
# otherwise, so reaching the printed line is the assertion.
compose_test_input(Seamount_ML_bar_transport Seamount_hires_r4)
add_test_log(Seamount_ML_bar_transport "remora_exec" "CF average-down transport")
# Its control: handed back as velocities, as ROMS does, the same check must abort.
compose_test_input_from_file(Seamount_ML_bar_transport_control_abort
    ${CMAKE_CURRENT_BINARY_DIR}/test_files/Seamount_ML_bar_transport/Seamount_ML_bar_transport.i)
add_test_abort(Seamount_ML_bar_transport_control_abort "remora_exec"
               "barotropic transport under the patch differs from the fine level")
# With the stencil: the transport is smoothed and summed, and both checks run.
compose_test_input_from_file(Seamount_ML_r5_bar_transport
    ${CMAKE_CURRENT_BINARY_DIR}/test_files/Seamount_ML_r5_avgdown/Seamount_ML_r5_avgdown.i)
add_test_log(Seamount_ML_r5_bar_transport "remora_exec" "CF average-down transport")

# The cached coarse-fine fills, checked against a recomputation on every replay
# (remora.cf_2d_fill_cache = 2 aborts on any difference): three levels with a regrid every
# step, a ratio-3 nest with masks, and a patch on the periodic seam of a domain bounded by
# walls, the only kind in which the parent data kept during the substeps is a copy.
# Six steps for the three-level case: level 2 appears at step 4.
add_test_run(Advection_3L_cf_fill_cache_check Advection_3L_conservation "remora_exec"
             "remora.max_step=6 remora.cf_2d_fill_cache=2")
add_test_run(DogboneAnalytic_MLvel_cf_fill_cache_check DogboneAnalytic_MLvel "remora_exec"
             "remora.cf_2d_fill_cache=2")
add_test_run(Channel_Test_ML_seam_cf_fill_cache_check Channel_Test_ML_seam "remora_exec"
             "remora.cf_2d_fill_cache=2")
# Output must not change a three-level run under the lockstep driver, which averages down
# coarse pair first and relies on the average-down after the step. Six steps: level 2 appears
# at step 4, and is remade at steps 5 and 6.
add_test_r_selfcompare(Advection_3L_lockstep_plotint "remora_exec" "plt00006"
                       "remora.plot_int=1" "remora.plot_int=6")
# A level whose fast step may be unstable under remora.fixed_dt draws a warning: here level
# 2 at a Courant number of 4.34, the value worked out by hand from its fast step, depth and cell
# size. The deck as it stands (1.08) must not.
compose_test_input(Advection_3L_fixed_dt_warning Advection_3L_lockstep_plotint)
add_test_log(Advection_3L_fixed_dt_warning "remora_exec" "Courant number of 4.34 on level 2")
compose_test_input(Advection_3L_fixed_dt_no_warning Advection_3L_lockstep_plotint)
add_test_log_absent(Advection_3L_fixed_dt_no_warning "remora_exec" "remora.fixed_dt may be unstable")
# The same under the subcycled driver, whose post_timestep skips the average-down timeStep has
# just done unless an output came in between. A plotfile every step lets post_timestep average
# down after every step, one only at the end never, so the two agree only if timeStep's own
# average-down leaves nothing for post_timestep to do.
compose_test_input(Channel_Test_ML_seam_subcycle_plotint Channel_Test_ML_seam)
add_test_r_selfcompare(Channel_Test_ML_seam_subcycle_plotint "remora_exec" "plt00004"
                       "remora.plot_int=1" "remora.plot_int=4")
# A restart of the same case from step 5 must continue it. None of what the coarse-fine fills
# keep across the fast steps and substeps is in the checkpoint, so the restarted run has to
# rebuild it and come out as the continuous one did.
compose_test_input(Channel_Test_ML_seam_subcycle_restart Channel_Test_ML_seam)
add_test_restart(Channel_Test_ML_seam_subcycle_restart "remora_exec" "plt00010" "chk00005")
# Remaking a level on other boxes that cover the same cells must not change the answer: every
# field that outlives a step goes to the new boxes as it was. Restarted from step 5 with smaller
# boxes, the refined levels are remade at the first regrid, and the two restarted runs and the
# continuous run, which keeps its boxes, must agree bitwise. In Channel_Test_ML_remake_gap the
# patch stops one coarse cell short of its own periodic image, where a coarse-fine ghost cell
# and the cell it wraps to differ. In Channel_Test_3L_remake_grow level 2 grows to a wall at
# that regrid in all three runs, and in the restarted ones its new cells read the ghost cells
# beyond the wall of level 1, which the same regrid remakes. Channel_Test_3L_remake_trend is
# the subcycled one with remora.cf_flux_trend, whose trend needs the flux level 1 stored in its
# step before the regrid.
foreach(name Channel_Test_ML_remake_lockstep Channel_Test_3L_remake_subcycle
             Channel_Test_ML_remake_gap Channel_Test_3L_remake_grow Channel_Test_3L_remake_trend)
    set(finest 1)
    if(name MATCHES "3L")
        set(finest 2)
    endif()
    compose_test_input(${name} Channel_Test_ML_seam)
    add_test_restart_layout(${name} "remora_exec" "plt00010" "chk00005" "chk00010"
                            "amr.max_grid_size=8" "amr.max_grid_size_x=16 amr.max_grid_size_y=8"
                            0 "Remaking level ${finest}")
endforeach()
# A level-2 patch that grows partway through must stay close to a run that has the larger patch
# from the start. The largest difference in salinity is 4.1e-5, and 3.3e-4 if the new cells take
# their previous salinity from the current one instead of from level 1's previous step.
compose_test_input(Channel_Test_3L_regrid_grow Channel_Test_ML_seam)
add_test_r_selfcompare(Channel_Test_3L_regrid_grow "remora_exec" "plt00007"
                       "" "remora.wider.start_time=0" 1.2e-4)
# A patch that moves onto cells none of which it covered before starts from the coarser level
# there, so under one-way coupling it must hardly matter where it was. One run moves it from
# the box next to the new one, the other from a box far away. The outermost ghost cells of the
# new patch reach the nearer box, which leaves 2.1e-10; ghost cells of the old patch that
# overwrite the new cells give 8.2e-7, or 6.4e-9 if only those beyond the wall do.
compose_test_input(Channel_Test_ML_regrid_move Channel_Test_ML_seam)
add_test_r_selfcompare(Channel_Test_ML_regrid_move "remora_exec" "plt00008"
                       "remora.far.start_time=1e6" "remora.near.start_time=1e6" 1e-9)
# Levels that a regrid removes and a later one makes again on the same boxes start from the
# coarser level, so under one-way coupling nothing may remain of when they were there before:
# steps 1-2 in one run, steps 3-4 in the other.
compose_test_input(Channel_Test_3L_regrid_return Channel_Test_ML_seam)
add_test_r_selfcompare(Channel_Test_3L_regrid_return "remora_exec" "plt00008" ""
                       "remora.seam.start_time=700 remora.seam.end_time=1500 remora.inner.start_time=700 remora.inner.end_time=1500")
# Levels made again by a regrid have taken steps before, so their next step reads the previous
# step's tracers. The same case against levels made there for the first time, which start with
# a simpler step: they differ by up to 6.5e-4 in temperature, and by 0.44 in salinity if the
# returning levels start from zero previous-step tracers.
compose_test_input(Channel_Test_3L_regrid_return_new Channel_Test_ML_seam Channel_Test_3L_regrid_return)
add_test_r_selfcompare(Channel_Test_3L_regrid_return_new "remora_exec" "plt00008" ""
                       "remora.seam.start_time=1e6 remora.inner.start_time=1e6" 2e-3)
# A level made again takes the earlier right-hand sides of its momentum equations from the
# coarser level. In a uniform current they must give the coarse flow exactly, which they do only
# if each comes from the coarse right-hand side of the same step: the vertical velocity is
# 2e-7 m/s when every one is the coarse level's latest.
compose_test_input(DoublyPeriodic_ML_regrid_return DoublyPeriodic)
add_test_extrema(DoublyPeriodic_ML_regrid_return "remora_exec" "plt00010" 1e-12
    z_velocity 0 0)
# In lockstep a level reads its parent's barotropic fields partway through each step, and the
# two levels order their time levels by the parity of their step counts. A level made at a
# parent step of the other parity must read them reordered. The first step of a new level
# leaves 2.6e-7 m/s of vertical velocity in this uniform current; reading the wrong time level
# leaves 2.9e-5.
compose_test_input(DoublyPeriodic_ML_regrid_parity DoublyPeriodic)
add_test_extrema(DoublyPeriodic_ML_regrid_parity "remora_exec" "plt00006" 3e-6
    z_velocity 0 0)
# A restart whose first regrid enlarges a subcycled level must continue the run bitwise. The
# new cells are interpolated in time between level 0's last two steps, at times the checkpoint
# does not store.
compose_test_input(Channel_Test_ML_regrid_grow_restart Channel_Test_ML_seam)
add_test_restart_exact(Channel_Test_ML_regrid_grow_restart "remora_exec" "plt00008" "chk00006")

# The floor. Both totals are exact on one level, so the AMR bounds are measured against
# roundoff rather than against an unknown scheme error.
add_test_conservation(Advection_conservation_baseline Advection_ML_subcycle "remora_exec"
                      "remora.max_step=20 amr.max_level=0"
                      tracer 1e-12 below volume 1e-12 below)

# Closed basin with no drag or mixing, so the kinetic energy of the collapsing free-surface bump
# can only come from potential energy. The two change by 1% of the potential energy and their
# sum by 4e-5, which is the time-stepping error: it halves with the time step.
add_test_conservation(DogboneAnalytic_energy DogboneAnalytic_ML_subcycle "remora_exec"
                      "remora.max_step=20 amr.max_level=0 remora.rdrag2=0 remora.Akv_bak=0 remora.Akt_bak=0 remora.uv_horizontal_advection_scheme=centered2"
                      kineng+poteng 1e-4 below poteng 5e-3 above)

# Volume is the integral of the free surface, so what costs it here is how that surface is
# written in the fine ghost band. REMORA writes it as ROMS's put_refine2d does -- every
# leapfrog record plus Zt_avg1 (cf_fill_all_kcomp), interpolated onto the child's sub-time
# (cf_time_interp_zeta) -- and neither preserves volume: one at a time they take the drift
# from 2.0e-09 to 2.9e-08 and 1.4e-08 (measured; no lane turns off one alone). That is the
# trade ROMS makes. The default path measures 2.9e-08, against 2.0e-09 for the lane below and
# 2.0e-6 for the lockstep driver, which interpolates ubar instead of imposing the flux. Single
# level is exact on this case too, measured; the lane asserting that is the Advection one.
add_test_conservation(DogboneAnalytic_ML_conservation DogboneAnalytic_ML_subcycle "remora_exec"
                      "remora.max_step=20"
                      volume 1e-7 below)

# The conservative path, pinned at a tighter bound (1e-8). Switching off only the two
# ghost-band knobs keeps ROMS's restriction stencil and flux distribution and brings the drift
# back to 2.0e-09, where the transport side of the interface sits on its own: of that,
# cf_avgdown_stencil's stencil mean costs about 3e-10 and cf_flux_pc is exactly neutral
# (both measured; no lane isolates either). If this lane drifts, the conservative path has
# regressed whatever the default path is doing.
add_test_conservation(DogboneAnalytic_ML_conservation_cons DogboneAnalytic_ML_subcycle "remora_exec"
                      "remora.max_step=20 remora.cf_fill_all_kcomp=0 remora.cf_time_interp_zeta=0"
                      volume 1e-8 below)

# With the parent's flux imposed on the transport itself, the fine level's transport through the
# interface is the parent's to roundoff only if the trend of remora.cf_flux_trend averages to zero
# over the parent's step.
add_test_conservation(DogboneAnalytic_ML_conservation_trend DogboneAnalytic_ML_subcycle "remora_exec"
                      "remora.max_step=20 remora.cf_flux_trend=1 remora.cf_impose_flux=1"
                      volume 1e-11 below)

# The must-drift control for the volume lanes above, and the assertion behind the lockstep
# figure they are quoted against. Lockstep interpolates the parent's ubar at the interface
# instead of imposing its fast-time-averaged flux -- its shared barotropic loop leaves DU_avg2
# still accumulating when a child needs it -- and volume drifts 2.0e-6, two orders past the
# 1e-7 the default path is held to. If this lane ever conserves, the case has stopped
# separating the two drivers and neither bound above is measuring the coarse-fine treatment.
add_test_conservation(DogboneAnalytic_ML_conservation_lockstep DogboneAnalytic_ML_subcycle "remora_exec"
                      "remora.max_step=20 remora.do_substep=0"
                      volume 1e-7 above)

# The assumption underneath all of the above: the fine cell edges have to sum to the coarse
# edge, or the mass flux imposed at the interface cannot be conservative whatever else is
# right. check_cf_metrics aborts past remora.check_cf_tol, so reaching the printed line is the
# assertion. It measures 0 on this ratio-2 analytic grid and 1.4e-16 on Dogbone's ratio 3, but
# is not guaranteed on the NetCDF path, where a finer level interpolates its metrics from the
# parent's and scales them by the refinement ratio. All three lanes set the tolerance to 1e-14,
# within a factor of 40 of the largest measurement, rather than the 1e-12 default.
add_test_log(Advection_ML_cf_metrics "remora_exec" "CF edge tiling")

# The ratio-3 grid the DogboneAnalytic_ML golds and both volume lanes above are measured on,
# so the identity those numbers rest on is asserted where they are taken rather than only at
# ratio 2: three fine faces to a coarse one, 1.4e-16.
add_test_log(DogboneAnalytic_ML_cf_metrics "remora_exec" "CF edge tiling")

# The same check where it is not trivially satisfied: every other multi-level case has uniform
# pm and pn, so their fine edges sum to the coarse edge for a reason particular to them.
add_test_log(BoundaryLayer_ML_cf_metrics "remora_exec" "CF edge tiling")

# What a viewer rebuilds from the plotfile: node (i,j,k) of a level sits at prob_lo + (i,j,k)*dx
# from the Header plus the Nu_nd displacement. With expand_plotvars_to_unif_rr the refined
# level's Header dz is the native one over the ratio, and the nodal set has to be refined in z
# with it.
# check_plot_z rebuilds z the viewer's way and aborts unless every level's top and bottom
# node layers reproduce z_phys_nd, so reaching the printed line is the assertion. It also
# prints the coarse-fine mismatch at coincident nodes, 2e-2 here from the two levels' own
# bathymetry, which is reported rather than asserted (check_plot_z_tol).
add_test_log(BoundaryLayer_ML_plot_z "remora_exec" "Plot nodal z")

# amr.do_substep is a deprecated alias and has to keep working. The warning is the
# observable proof the fallback was read rather than silently ignored, and setting both
# spellings is an error rather than a silent precedence rule.
add_test_log(Advection_ML_do_substep_alias "remora_exec" "amr.do_substep is deprecated")
add_test_abort(Advection_ML_do_substep_both_abort "remora_exec" "and amr.do_substep are both")

#=============================================================================
# High-resolution initialization (remora.hires_grid_level / remora.hires_init_level)
#
# Bathymetry, grid metrics, or the initial state specified on a refined level and averaged
# down to level 0. The two transparency lanes reuse existing baselines, since a constant
# bathymetry must average down exactly; Seamount_hires is the lane that fails if the feature
# silently stops doing anything. hires_init_level is covered here for analytic initial
# conditions, and its NetCDF reader by the developer lanes in Exec/GulfRefinementTest.
#=============================================================================

add_test_r_gold(Channel_Test_hires       "remora_exec" "plt00010"    Channel_Test)
add_test_r_gold(DogboneAnalytic_MLhires  "remora_exec" "plt_ml00010" DogboneAnalytic_MLvel)

# The only tests with a partially-masked coarse cell. Their exact solution is rest, so
# they need no gold file: plt00010 must equal plt00000. A plain arithmetic average-down
# lets the zeroed fine land cells drag those coarse cells off their initial value, which
# breaks stationarity by ~1e-2 in salt and velocity.
# coastbox spans the full width of the domain, 0 to 750 in y. The dogbone's coasts run through
# it, but the basins at its two ends are water from edge to edge, so level 1 still reaches both.
add_test_extent(DogboneAnalytic_MLmask  "remora_exec" "plt00010" 1 1 0.0 750.0)
add_test_extent(DogboneAnalytic_MLmask_rr2 "remora_exec" "plt00010" 1 1 0.0 750.0)
# A box tags only its water cells. coastbox holds 100 wet level-0 cells (two columns of 15 at
# its ends, and five rows of the 14-cell channel between them), so level 1 covers 100*9*16
# cells at ratio 3 and 100*4*16 at ratio 2; the whole box would be 240 level-0 cells. The
# counts are exact because, with no tag buffer and blocking factor 1, the grids at
# amr.grid_eff = 0.7 cover the wet cells and nothing else. The grids are static, so the
# initial plotfile of a zero-step run is enough.
compose_test_input(DogboneAnalytic_MLmask_boxwater DogboneAnalytic_MLmask)
add_test_cells(DogboneAnalytic_MLmask_boxwater     "remora_exec" "plt00000" 1 14400)
compose_test_input(DogboneAnalytic_MLmask_rr2_boxwater DogboneAnalytic_MLmask_rr2)
add_test_cells(DogboneAnalytic_MLmask_rr2_boxwater "remora_exec" "plt00000" 1 6400)
# A field test given a box tags only inside it. Every cell passes temp > -1, so the test with
# the box must refine what the box alone does: its 100 wet level-0 cells (14400 level-1
# cells), or, without a mask, all 240 (34560). Without the box both would refine the whole
# domain's water. The second goes through the path a run without a mask takes.
compose_test_input(DogboneAnalytic_MLmask_fieldbox DogboneAnalytic_MLmask)
add_test_cells(DogboneAnalytic_MLmask_fieldbox        "remora_exec" "plt00000" 1 14400)
compose_test_input(DogboneAnalytic_MLmask_fieldbox_nomask DogboneAnalytic_MLmask)
add_test_cells(DogboneAnalytic_MLmask_fieldbox_nomask "remora_exec" "plt00000" 1 34560)
# With tag_land, kept for direct comparison with a ROMS nest, the box is refined in full:
# 240 level-0 cells, 240*9*16 level-1 cells.
compose_test_input(DogboneAnalytic_MLmask_boxland DogboneAnalytic_MLmask)
add_test_cells(DogboneAnalytic_MLmask_boxland      "remora_exec" "plt00000" 1 34560)
compose_test_input(DogboneAnalytic_MLcoasttag_tagland_abort DogboneAnalytic_MLcoasttag)
add_test_abort(DogboneAnalytic_MLcoasttag_tagland_abort "remora_exec"
               "tag_land applies only to a box region")
# Refinement from the grid file's refinement variable, which only a PnetCDF build reads. Each
# grid file carries mask_rho and refinement alone, which is all an analytic run reads from it.
# In gridref_grd.nc, given at level 0, five of the nine level-0 cells that ask for level 2 are
# water: level 2 covers 5*(3*2)^2*16 cells, which a finer level than the file's can reach only
# by looking up the file cell it lies in. (Level 1 is larger than asked: AMReX grows it to
# contain level 2.) In gridref_hires_grd.nc, given at level 1, the region asking for level 1
# starts and ends partway into level-0 cells, of which 84 are water: level 1 covers 84*9*16
# cells only if level 0 takes the largest value under each of its cells.
if (REMORA_ENABLE_PNETCDF)
  compose_test_input(DogboneAnalytic_gridref DogboneAnalytic)
  add_test_cells(DogboneAnalytic_gridref       "remora_exec" "plt00000" 2 2880)
  compose_test_input(DogboneAnalytic_gridref_hires DogboneAnalytic)
  add_test_cells(DogboneAnalytic_gridref_hires "remora_exec" "plt00000" 1 12096)
endif ()
# A pair: the same gradient criterion keyed on a physical field, which must not see the coast,
# and on the mask, which must. Either one alone passes for the wrong reason.
add_test_nlevels(DogboneAnalytic_MLcoastskip "remora_exec" "plt00010" 0)
add_test_nlevels(DogboneAnalytic_MLcoasttag  "remora_exec" "plt00010" 1)
# MLcoastskip covers a cell-centered field, where the cell's own mask is the whole story.
# This covers a face-staggered one, where it is not: 12960 cells are refined if x_velocity is
# guarded by mskr(i,j) alone instead of by both cells sharing its face.
add_test_cells(DogboneAnalytic_MLdryface     "remora_exec" "plt00010" 1 6480)
add_test_r_differ(Seamount_hires         "remora_exec" "plt00010"    Seamount)
add_test_r_differ(Seamount_hires_r4      "remora_exec" "plt00010"    Seamount_hires)

# Six of the seven Fennel tracers are constants in the analytic profile, and a constant survives
# the average-down unchanged, so these are exact. tracer == 0 alongside them is what catches a
# Bio_comp = Tracer_comp + nscalar offset regression shifting biology into the dye slot.
add_test_extrema(Upwelling_Fennel_hires_init "remora_exec" "plt00000" 1e-12
                 tracer        0.0  0.0
                 NH4           0.1  0.1
                 chlorophyll   0.02 0.02
                 phytoplankton 0.08 0.08
                 zooplankton   0.06 0.06
                 LdetritusN    0.02 0.02
                 SdetritusN    0.04 0.04)

# Analytic hires_init_level. Seamount's temperature is convex in z and z_r varies within a
# coarse cell, so averaging down differs from evaluating at level 0 (max temp 17.475031408 with
# the flag off). Expected extrema come from Tests/reference/hires_init_analytic_reference.py,
# which matches the whole level-0 field to 1e-14. One lane per bathymetry source at the init
# level: analytic there, analytic there above coarser grid data, averaged down from finer.
add_test_extrema(Seamount_hires_init             "remora_exec" "plt00000" 1e-8
                 temp 10.077862333 17.474890098
                 salt 32.0 32.0)
add_test_extrema(Seamount_hires_init_above_grid  "remora_exec" "plt00000" 1e-8
                 temp 10.077862333 17.474877547
                 salt 32.0 32.0)
add_test_extrema(Seamount_hires_init_below_grid  "remora_exec" "plt00000" 1e-8
                 temp 10.077862333 17.474875997
                 salt 32.0 32.0)

# zeta is averaged down too: VOLUME at t = 0 reads it back. See the input for the arithmetic.
add_test_log(DogboneAnalytic_hires_init_zeta    "remora_exec" "VOLUME *= *63566666.666")

# Rest must stay rest when the initial state is also averaged down through partial masks.
add_test_0(DogboneAnalytic_MLmask_hires_init    "remora_exec" "plt00010")

# Biology evaluated on the hires level and averaged down: the constants survive exactly, and an
# unfilled component would come out 0. The max temp is a snapshot; it separates this lane from
# Upwelling_Fennel_hires_init (21.935181561), which does not set hires_init_level.
add_test_extrema(Upwelling_Fennel_hires_init_ic "remora_exec" "plt00000" 1e-8
                 temp          14.520483402 21.935189849
                 tracer        0.0  0.0
                 NH4           0.1  0.1
                 chlorophyll   0.02 0.02
                 phytoplankton 0.08 0.08
                 zooplankton   0.06 0.06
                 LdetritusN    0.02 0.02
                 SdetritusN    0.04 0.04)

add_test_abort(Seamount_hires_init_gridscale_abort "remora_exec" "requires remora.grid_scale_type = constant")
add_test_abort(Seamount_hires_grid_max_abort  "remora_exec" "hires_grid_level must be less than or equal to amr.max_level")
add_test_abort(Seamount_hires_init_max_abort  "remora_exec" "hires_init_level must be less than or equal to amr.max_level")
add_test_abort(Seamount_hires_grid_zero_abort "remora_exec" "hires_grid_level must be greater than 0")

#=============================================================================
# Boundary conditions
#
# BC_per_variable states four conditions as one West South East North list and must land them on
# the right faces; BC_per_side names each face outright and cannot get the order wrong.
#
# The y pairing is pinned by the VELOCITY conditions: for cell-centered tracers, and for zeta and
# tke, noslipwall and slipwall both map to foextrap, so South and North are indistinguishable in
# those fields. Only xvel/yvel and ubar/vbar tell them apart -- no_slip_wall gives ext_dir on both
# components, slip_wall foextrap tangential and ext_dir normal. Swapping in conditions that look
# equally distinct but agree for the velocities would silently blind this lane.
#
# The dye is zero in the initial condition and enters only through the western inflow value, so it
# is nonzero only if that value was read. Agreement alone cannot assert that -- two runs that both
# ignored the value would agree at zero -- so the extrema clause pins its magnitude. The tolerance
# is deliberately loose: the claim is "order 0.1, and certainly not zero", not a blessed digit
# string. Entry is by horizontal diffusion; see BC_per_variable.i on why it is not advective.
#=============================================================================

add_test_equiv(BC_per_variable BC_per_side "remora_exec" "plt00010" "plt_side00010"
               0.05 tracer 0.0 0.127)

add_test_abort(BC_inflow_no_value "remora_exec" "needs an inflow value")

# A side's normal velocity condition must come from the normal component's own setting. On the
# East, u and ubar are slip walls in both inputs, and v and vbar are outflow in one and slip
# walls in the other. Both give the tangential component foextrap, so the runs must agree.
file(COPY ${CMAKE_CURRENT_SOURCE_DIR}/test_files/BC_per_variable/BC_per_variable.i
     DESTINATION ${CMAKE_CURRENT_BINARY_DIR}/test_files/BC_normal_velocity_own_type)
add_test_equiv(BC_normal_velocity_own_type BC_normal_velocity_slipwall "remora_exec"
               "plt00010" "plt_slipwall00010")

# Symmetry sides must mirror the tracer into every ghost cell. zeta is zero here, so its fill is
# not checked. The fields are symmetric about both midlines of the domain, so periodic sides give
# the same ghost cells. The bump varies in x and y, so a wrong mirror index breaks the agreement.
# Its maximum is that of a diffusing Gaussian, s^2 / (s^2 + 2 K t), with s = 4100 m, K = 100 m2/s
# and t = 3000 s.
compose_test_input(BC_symmetry Advection)
add_test_equiv(BC_symmetry BC_symmetry_periodic "remora_exec" "plt00010" "plt_periodic00010"
               0.01 tracer 0.0 0.9655)

# Flather on a side where zeta does not read the boundary file must stop at setup.
compose_test_input(BC_flather_no_zeta_data BC_per_variable)
add_test_abort(BC_flather_no_zeta_data "remora_exec"
               "East boundary uses Flather for the normal barotropic velocity")
if (REMORA_ENABLE_PNETCDF)
    # Harmonic forcing must agree with independently sampled boundary time series.
    add_test_equiv(TidalBoundary reference "remora_exec" "plt_tides00004" "plt_reference00004"
                   0.005 x_velocity -0.0114 0.0340 y_velocity -0.0125 0.0314)
    foreach (test TidalBoundary_clamped TidalBoundary_mixed)
        compose_test_input(${test} TidalBoundary)
        add_test_equiv(${test} reference "remora_exec" "plt_tides00004" "plt_reference00004")
    endforeach ()
    # No Flather side, so the tide file must change nothing
    compose_test_input(TidalBoundary_withheld TidalBoundary)
    add_test_equiv(TidalBoundary_withheld reference "remora_exec" "plt_tides00004"
                   "plt_reference00004")
    compose_test_input(TidalBoundary_unused TidalBoundary)
    add_test_log(TidalBoundary_unused "remora_exec"
                 "no tides on the West boundary, because its normal barotropic velocity (ubar) is not flather")
    # Variants of TidalBoundary that read its data files from its test directory
    compose_test_input(TidalBoundary_phase_units_abort TidalBoundary)
    compose_test_input(TidalBoundary_restart TidalBoundary)
    add_test_abort(TidalBoundary_phase_units_abort "remora_exec" "units must be 'degrees'")
    add_test_restart(TidalBoundary_restart "remora_exec" "plt00004" "chk00002")
else ()
    compose_test_input(TidalBoundary_no_pnetcdf_abort TidalBoundary)
    add_test_abort(TidalBoundary_no_pnetcdf_abort "remora_exec"
                   "remora.tide_type = netcdf requires a PnetCDF build")
endif ()
# The tide type is checked while the inputs are read, so this needs no NetCDF.
compose_test_input(TidalBoundary_type_abort TidalBoundary)
add_test_abort(TidalBoundary_type_abort "remora_exec" "remora.tide_type must be none or netcdf")

# Radiation conditions with nudging, with momentum nudging coefficients read from a file in
# 1/day, on sides cut into several boxes. The boundary fill reads the coefficient in the
# outermost ghost layer, so all of the ghost cells have to be converted to 1/s: a coefficient
# left in 1/day makes the fill overshoot by a factor of about 1000 per step, and the overflow
# trap stops the run.
if (REMORA_ENABLE_PNETCDF)
  add_test_run(BC_nudg_coeff_ghosts BC_nudg_coeff_ghosts "remora_exec" "")
endif ()

#=============================================================================
# IdealMiniGrid, IdealRivGrid, BioToy and Dogbone: grid, initial state, boundary data,
# forcing, climatology, rivers and biology read from the NetCDF files in REMORA-data
# (REMORA_DATA_DIR). Each case is an input from Exec/ with the test's additions.
#=============================================================================

# Link the NetCDF files in REMORA-data's DATA_SUBDIR into the test's run directory and into each
# of the subdirectories given after TEST_NAME (runA and runB for a test that runs twice), so the
# inputs can name the files without a path.
function(link_remora_data DATA_SUBDIR TEST_NAME)
    file(GLOB data_files ${REMORA_DATA_DIR}/${DATA_SUBDIR}/*.nc)
    foreach (subdir "." ${ARGN})
        set(run_dir ${CMAKE_CURRENT_BINARY_DIR}/test_files/${TEST_NAME}/${subdir})
        file(MAKE_DIRECTORY ${run_dir})
        foreach (data_file ${data_files})
            get_filename_component(name ${data_file} NAME)
            file(CREATE_LINK ${data_file} ${run_dir}/${name} SYMBOLIC)
        endforeach ()
    endforeach ()
endfunction()

# A REMORA_DATA_DIR that is set must hold every file of Tests/REMORA_data_files.txt. Without
# this, a missing directory would leave its tests out and CI would pass without running them.
if (REMORA_ENABLE_PNETCDF AND NOT "${REMORA_DATA_DIR}" STREQUAL "")
    file(STRINGS ${CMAKE_CURRENT_SOURCE_DIR}/REMORA_data_files.txt data_list REGEX "^/")
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
                 ${CMAKE_CURRENT_SOURCE_DIR}/REMORA_data_files.txt)
    set(missing_data "")
    foreach (data_file ${data_list})
        if (NOT EXISTS "${REMORA_DATA_DIR}${data_file}")
            list(APPEND missing_data "${data_file}")
        endif ()
    endforeach ()
    if (missing_data)
        string(REPLACE ";" "\n  " missing_data "${missing_data}")
        message(FATAL_ERROR "REMORA_DATA_DIR (${REMORA_DATA_DIR}) lacks files the regression "
                "tests read (see Tests/REMORA_data_files.txt):\n  ${missing_data}")
    endif ()
endif ()

if (REMORA_ENABLE_PNETCDF AND EXISTS "${REMORA_DATA_DIR}/IdealMiniGrid")
    set(IDEALMINIGRID_EXEC_DIR ${PROJECT_SOURCE_DIR}/Exec/IdealMiniGrid)
    set(IDEALMINIGRID_BASE ${CMAKE_CURRENT_BINARY_DIR}/test_files/IdealMiniGrid/IdealMiniGrid.i)

    # Clamped boundaries everywhere, with the Salt boundary file
    compose_test_input_from_file(IdealMiniGrid ${IDEALMINIGRID_EXEC_DIR}/inputs)
    link_remora_data(IdealMiniGrid IdealMiniGrid)
    add_test_r(IdealMiniGrid "remora_exec" "plt00100")

    # Variants of IdealMiniGrid
    compose_test_input_from_file(IdealMiniGrid_restart ${IDEALMINIGRID_BASE})
    link_remora_data(IdealMiniGrid IdealMiniGrid_restart runA runB)
    add_test_restart(IdealMiniGrid_restart "remora_exec" "plt00100" "chk00050")
    foreach (test IdealMiniGrid_Uvel IdealMiniGrid_NSWall IdealMiniGridMask)
        compose_test_input_from_file(${test} ${IDEALMINIGRID_BASE})
        link_remora_data(IdealMiniGrid ${test})
        add_test_r(${test} "remora_exec" "plt00100")
    endforeach ()

    # Chapman/Flather barotropic boundaries with clamped baroclinic ones (Uvel boundary file),
    # Orlanski radiation with nudging (Salt boundary file), wind stress from a forcing file,
    # climatology nudging, and the initial state read on a finer level and averaged down
    foreach (pair "IdealMiniGrid_CF_Uvel;inputs_chapman_flather"
                  "IdealMiniGrid_CFO_Salt;inputs_cf_orlanski"
                  "IdealMiniGridWind;inputs_frc"
                  "IdealMiniGridClim;inputs_clim_nudg"
                  "IdealMiniGrid_synth_hires;inputs_synth_hires")
        list(GET pair 0 test)
        list(GET pair 1 input)
        compose_test_input_from_file(${test} ${IDEALMINIGRID_EXEC_DIR}/${input})
        link_remora_data(IdealMiniGrid ${test})
        add_test_r(${test} "remora_exec" "plt00100")
    endforeach ()

    # In the REMORA-data climatology only salinity differs from the initial state, so
    # IdealMiniGridClim cannot tell whether temperature or velocity are read. This climatology
    # differs from the initial state in every field and changes in time; the run must match
    # its own reference and differ from IdealMiniGridClim's.
    compose_test_input_from_file(IdealMiniGridClim_varying
                                 ${IDEALMINIGRID_EXEC_DIR}/inputs_clim_nudg)
    link_remora_data(IdealMiniGrid IdealMiniGridClim_varying)
    add_test_r_differ(IdealMiniGridClim_varying "remora_exec" "plt00100" IdealMiniGridClim)

    # Wind and air temperature on a lat-lon grid, interpolated to a rotated model grid and
    # turned to its directions, must agree with the same forcing given on the model grid. The
    # lat-lon records are split over two files whose _FillValue is NaN.
    compose_test_input_from_file(IdealMiniGrid_frc_latlon
                                 ${IDEALMINIGRID_EXEC_DIR}/inputs_frc_latlon)
    link_remora_data(IdealMiniGrid IdealMiniGrid_frc_latlon)
    add_test_equiv(IdealMiniGrid_frc_latlon reference "remora_exec" "plt_latlon00010"
                   "plt_reference00010")

    # Climatology nudging with a refined patch. The coefficient file covers level 0 only and
    # level 1 must take its coefficients from level 0: reading the file on level 1 aborts,
    # because the file does not fit the patch. The run must finish with the patch made.
    compose_test_input_from_file(IdealMiniGridClim_ML ${IDEALMINIGRID_EXEC_DIR}/inputs_clim_nudg)
    link_remora_data(IdealMiniGrid IdealMiniGridClim_ML)
    add_test_cells(IdealMiniGridClim_ML "remora_exec" "plt00010" 1 2560)

    # A refined patch restarted from its step-5 checkpoint with smaller boxes, 4 by 4 and 8 by 4
    # cells instead of the checkpoint's 8 by 8. The first regrid remakes the patch on the new
    # boxes, and the Flather fills from the boundary file there read the bathymetry and free
    # surface on that level. The two restarted runs and the continuous run, which remakes
    # nothing, must agree bitwise. The open boundary matters here: beyond it the level keeps
    # values that its valid cells do not determine.
    compose_test_input_from_file(IdealMiniGrid_ML_restart_layout
                                 ${IDEALMINIGRID_EXEC_DIR}/inputs_chapman_flather)
    link_remora_data(IdealMiniGrid IdealMiniGrid_ML_restart_layout run0 runA runB)
    add_test_restart_layout(IdealMiniGrid_ML_restart_layout "remora_exec" "plt00010" "chk00005"
                            "chk00010" "amr.max_grid_size=4"
                            "amr.max_grid_size_x=8 amr.max_grid_size_y=4" 0 "Remaking level 1")

    # The corner coordinates of a refined patch on a periodic edge must not depend on how level 0
    # is split into boxes. A ghost node on the edge that a neighbouring box holds as a valid node
    # must keep that box's value, not take the periodic image of the far edge. The first run
    # splits level 0 along x only, so no box face meets the periodic edge; on two ranks the
    # default layout would split it along y, as the second run does.
    if (NCMPIDIFF_EXE AND NCMPIDUMP_EXE)
        compose_test_input_from_file(IdealMiniGrid_periodic_seam ${IDEALMINIGRID_BASE})
        link_remora_data(IdealMiniGrid IdealMiniGrid_periodic_seam runA runB)
        add_test_nc_layout(IdealMiniGrid_periodic_seam IdealMiniGrid_periodic_seam "remora_exec"
                           "idmini_seam_his_d02.nc" "amr.max_grid_size_x=6"
                           "amr.max_grid_size_y=8")
    endif ()
elseif (REMORA_ENABLE_PNETCDF)
    message(STATUS "REMORA_DATA_DIR does not hold IdealMiniGrid; skipping the IdealMiniGrid tests")
endif ()

# Rivers from a NetCDF file: five sources of fresh water on IdealRivGrid, in an ocean of
# uniform temperature and salinity that stays at rest without them. IdealRivGrid_no_rivers
# requires the run to change when the rivers are turned off.
if (REMORA_ENABLE_PNETCDF AND EXISTS "${REMORA_DATA_DIR}/IdealRivGrid")
    set(IDEALRIVGRID_BASE ${CMAKE_CURRENT_BINARY_DIR}/test_files/IdealRivGrid/IdealRivGrid.i)
    compose_test_input_from_file(IdealRivGrid ${PROJECT_SOURCE_DIR}/Exec/IdealRivGrid/inputs)
    link_remora_data(IdealRivGrid IdealRivGrid)
    add_test_r(IdealRivGrid "remora_exec" "plt00100")

    compose_test_input_from_file(IdealRivGrid_restart ${IDEALRIVGRID_BASE})
    link_remora_data(IdealRivGrid IdealRivGrid_restart runA runB)
    add_test_restart(IdealRivGrid_restart "remora_exec" "plt00100" "chk00050")

    compose_test_input_from_file(IdealRivGrid_no_rivers ${IDEALRIVGRID_BASE})
    link_remora_data(IdealRivGrid IdealRivGrid_no_rivers runA runB)
    add_test_r_selfdiffer(IdealRivGrid_no_rivers "remora_exec" "plt00100"
                          "remora.do_rivers=true" "remora.do_rivers=false")
elseif (REMORA_ENABLE_PNETCDF)
    message(STATUS "REMORA_DATA_DIR does not hold IdealRivGrid; skipping the IdealRivGrid tests")
endif ()

# Fennel biology with its initial state and bulk-flux forcing read from NetCDF files.
if (REMORA_ENABLE_PNETCDF AND EXISTS "${REMORA_DATA_DIR}/BioToy")
    set(BIOTOY_BASE ${CMAKE_CURRENT_BINARY_DIR}/test_files/BioToy/BioToy.i)
    compose_test_input_from_file(BioToy ${PROJECT_SOURCE_DIR}/Exec/BioToy/inputs)
    link_remora_data(BioToy BioToy)
    add_test_r(BioToy "remora_exec" "plt00100")

    compose_test_input_from_file(BioToy_restart ${BIOTOY_BASE})
    link_remora_data(BioToy BioToy_restart runA runB)
    add_test_restart(BioToy_restart "remora_exec" "plt00100" "chk00050")

    # The initial tracers must be the file's: these are the extrema of bio_toy_ini_fennel
    # over the domain's 4 x 4 columns, as printed to 11 significant digits.
    compose_test_input_from_file(BioToy_init ${BIOTOY_BASE})
    link_remora_data(BioToy BioToy_init)
    add_test_extrema(BioToy_init "remora_exec" "plt00000" 1e-6
        temp          3.1440570354     5.9277100563
        salt          34.870620728     34.921421051
        NO3           15.007040024     15.055850029
        NH4           0.18798069656    0.19091920555
        chlorophyll   0.0046783871949  0.013777149841
        phytoplankton 0.029044510797   0.042063359171
        zooplankton   0.00062383821933 0.0010572569445
        LdetritusN    0.00014021000243 0.0025898949243
        SdetritusN    0.03883105889    0.04835832864
        LdetritusC    0.00014021000243 0.0025898949243
        SdetritusC    0.03883105889    0.04835832864
        TIC           2109.8149414     2111.2709961
        alkalinity    2350.1088867     2352.677002)
elseif (REMORA_ENABLE_PNETCDF)
    message(STATUS "REMORA_DATA_DIR does not hold BioToy; skipping the BioToy tests")
endif ()

# The dogbone channel read from a NetCDF grid and initial state must agree with DogboneAnalytic,
# which sets up the same channel analytically, on one level and with a level refined by 3.
if (REMORA_ENABLE_PNETCDF AND EXISTS "${REMORA_DATA_DIR}/Dogbone")
    foreach (test Dogbone Dogbone_ML)
        compose_test_input_from_file(${test} ${PROJECT_SOURCE_DIR}/Exec/Dogbone/inputs)
        link_remora_data(Dogbone ${test})
        add_test_equiv(${test} analytic "remora_exec" "plt00010" "plt_analytic00010")
    endforeach ()
elseif (REMORA_ENABLE_PNETCDF)
    message(STATUS "REMORA_DATA_DIR does not hold Dogbone; skipping the Dogbone tests")
endif ()

#=============================================================================
# Barotropic substep count
#
# remora.ndtfast is the number of barotropic steps per baroclinic step. Advance and
# timeStepML form the fast step as dt / ndtfast and set_weights sizes the barotropic filter
# with it, none of which is guarded at the point of use, so it has to be positive by the time
# parsing finishes. It has no usable default: it cannot be inferred from dt, which a
# CFL-driven run does not know until run time. Zero divides by zero
# and sizes the weight vectors to one element, which advance_2d then reads past the end of;
# amrex::Vector does not bounds-check that. So the unset case must abort, and does.
#
# The other three lanes cover the input names around it. fixed_fast_dt is gone and must be
# rejected rather than ignored: amrex does not abort on unused inputs, so a stale input file
# naming it would otherwise run with whatever substep count it did not ask for. The
# fixed_ndtfast_ratio alias must still deliver the count it names -- agreement here cannot
# pass for the wrong reason, because a run that ignored the alias would be left at zero and
# abort rather than agree -- and naming the count under both spellings at once is an error,
# since silently preferring one leaves the input file reading as though it asked for the other.
#=============================================================================

add_test_equiv(Channel_Test_ndtfast_alias Channel_Test_ndtfast_named "remora_exec" "plt00010" "plt_named00010")

add_test_abort(Channel_Test_ndtfast_unset_abort  "remora_exec" "remora.ndtfast must be a positive integer")
add_test_abort(Channel_Test_fixed_fast_dt_abort  "remora_exec" "remora.fixed_fast_dt has been removed")
add_test_abort(Channel_Test_ndtfast_both_abort   "remora_exec" "and remora.fixed_ndtfast_ratio are both")

#=============================================================================
# Land on the boundary ring beside water, as in a ROMS closed basin. The gold test pins the
# wall boundary conditions putting zero on that land (ROMS t3dbc/zetabc). The other two
# need no gold: writing output every step must not change the solution, and a run restarted
# from its step-5 checkpoint must finish where the continuous run does. Before the wall fills
# masked the ring, they differed in y_velocity by 3.5e-2 and 6.7e-3 relative.
#=============================================================================

add_test_r(DogboneAnalytic_maskring          "remora_exec" "plt00010")
add_test_r_selfcompare(DogboneAnalytic_maskring_plotint "remora_exec" "plt00010"
                       "remora.plot_int=1" "remora.plot_int=10")
add_test_restart(DogboneAnalytic_maskring_restart "remora_exec" "plt00010" "chk00005")

# With steps of 0.3 s, remora.check_int_time = 1.5 must write a checkpoint every 5 steps, and the
# run must restart from the second. The summed steps fall short of 3 s by round-off.
compose_test_input(DogboneAnalytic_check_int_time DogboneAnalytic_maskring)
add_test_restart(DogboneAnalytic_check_int_time "remora_exec" "plt00012" "chk00010")

# NetCDF history output of the masked case, three records: against a gold file, with 12 boxes
# instead of 2 (each point on a face between boxes is written by one box), and continued
# across a restart
if (REMORA_ENABLE_PNETCDF AND NCMPIDIFF_EXE AND NCMPIDUMP_EXE)
    compose_test_input(DogboneAnalytic_nc_history DogboneAnalytic_maskring)
    add_test_nc_history(DogboneAnalytic_nc_history "remora_exec" "dogbone_his_d01.nc")
    add_test_nc_layout(DogboneAnalytic_nc_history_mgs8 DogboneAnalytic_nc_history "remora_exec"
                       "dogbone_his_d01.nc" "" "amr.max_grid_size=8")
    add_test_nc_history_restart(DogboneAnalytic_nc_history_restart DogboneAnalytic_nc_history
                                "remora_exec" "dogbone_his_d01.nc" 5)
    # Output every 1.5 s of model time is output every 5 steps of 0.3 s, so the files must agree.
    # The last step is written in any case, so it takes 15 steps to test both the first interval
    # and one between two later records, where the summed steps fall short by round-off.
    add_test_nc_layout(DogboneAnalytic_nc_plot_int_time DogboneAnalytic_nc_history
                       "remora_exec" "dogbone_his_d01.nc" "remora.max_step=15 remora.fixed_dt=0.3"
                       "remora.max_step=15 remora.fixed_dt=0.3 remora.plot_int=-1 remora.plot_int_time=1.5")
    # Two records to a file: the first file holds the records at 0 and 30 s, the second those
    # at 60 and 90 s.
    add_test_nc_times(DogboneAnalytic_nc_chunks DogboneAnalytic_nc_history "remora_exec"
                      "remora.max_step=15 remora.chunk_history_file=true remora.steps_per_history_file=2"
                      "dogbone_his00000_d01.nc=0,30" "dogbone_his00001_d01.nc=60,90")

    # The history file of a refined level, whose patch covers part of the domain and has land
    # and moving water in it: against a stored copy, and with more boxes on both levels
    compose_test_input(DogboneAnalytic_ML_nc_history DogboneAnalytic_MLmask_rr2)
    add_test_nc_history(DogboneAnalytic_ML_nc_history "remora_exec" "dogbone_ml_his_d02.nc")
    add_test_nc_layout(DogboneAnalytic_ML_nc_history_mgs8 DogboneAnalytic_ML_nc_history
                       "remora_exec" "dogbone_ml_his_d02.nc" "" "amr.max_grid_size=8")
endif ()
# A refined patch against the walls must keep the ring in its grow cells beyond the domain.
# Injected from level 0, or evaluated on level 1 by hires_grid_level, the mask is the same, so
# the runs must agree. Before the ring was injected there, extrapolation copied the water
# inside it outward, and the injected run differed.
add_test_equiv(DogboneAnalytic_MLmaskring DogboneAnalytic_MLmaskring_hires "remora_exec"
               "plt00010" "plt_hires00010")
# The same across a periodic seam with land on its far side and water on the patch's side:
# extrapolation there made the land wet, and a fill that zeroed every out-of-domain cell would
# make the open y=250..500 stretch across the seam dry. Either breaks the agreement.
add_test_equiv(DogboneAnalytic_MLmaskring_periodic DogboneAnalytic_MLmaskring_periodic_hires
               "remora_exec" "plt_per00010" "plt_per_hires00010")

#=============================================================================
# Land layout. Which rank owns a box never changes the answer, so every remora.load_balance
# strategy, weighting boxes by their wet cells, must reproduce AMReX's own mapping bitwise.
# Leaving out the level-0 boxes that are land over their whole footprint
# (remora.drop_dry_boxes) must leave every kept cell -- the plotted fields and every field in
# the checkpoint -- bitwise as the full layout has it: on one level; with a nest near the coast
# made at a regrid; with the ghost cells no exchange fills overwritten by a finite value (what
# is computed from it stays on land, so the plotted fields still agree, though the land-face
# tendencies in the checkpoint do not; a NaN there would spread to the water); and across a
# restart, which keeps the checkpoint's BoxArray.
#=============================================================================

# drop_dry_boxes is on by default, so the reference runs ask for the full layout.
set(FULL_LAYOUT "remora.drop_dry_boxes=false")
# Two reference runs, each shared by two tests: AMReX's mapping, and the default (sfc), both
# with the full layout.
add_layout_reference(DogboneAnalytic_landlayout_ref_amrex DogboneAnalytic_landlayout "remora_exec"
                     "remora.load_balance=amrex ${FULL_LAYOUT}")
add_layout_reference(DogboneAnalytic_landlayout_ref_full DogboneAnalytic_landlayout "remora_exec"
                     "${FULL_LAYOUT}")
add_test_layout_vs(DogboneAnalytic_loadbalance_knapsack DogboneAnalytic_landlayout_ref_amrex
                   DogboneAnalytic_landlayout "remora_exec" "plt00004" "none"
                   "remora.load_balance=knapsack remora.load_balance_land_weight=0 ${FULL_LAYOUT}")
add_test_layout_vs(DogboneAnalytic_loadbalance_roundrobin DogboneAnalytic_landlayout_ref_amrex
                   DogboneAnalytic_landlayout "remora_exec" "plt00004" "none"
                   "remora.load_balance=roundrobin remora.load_balance_land_weight=0.25 ${FULL_LAYOUT}")
# With land from the west edge on, weighing wet cells alone moves boxes between the two ranks:
# 11 and 21 instead of AMReX's 16 and 16. The answer must not move with them. A build without
# MPI runs on one rank, which holds all 32 boxes whatever the strategy.
if(REMORA_ENABLE_MPI)
    set(SFC_BOXES_PER_RANK "boxes per rank 11 to 21")
else()
    set(SFC_BOXES_PER_RANK "boxes per rank 32 to 32")
endif()
add_test_layout(DogboneAnalytic_loadbalance_sfc DogboneAnalytic_landlayout "remora_exec"
                "plt00004" "none" "remora.load_balance=amrex remora.prob.mask_x_lo=-100. ${FULL_LAYOUT}"
                "remora.load_balance=sfc remora.load_balance_land_weight=0 remora.prob.mask_x_lo=-100. ${FULL_LAYOUT}"
                "${SFC_BOXES_PER_RANK}")
# Boxes of 48 or 32 by 32 cells: AMReX's cut of the curve gives the two ranks 2 and 4 boxes
# (its efficiency, mean over maximum load, is 0.8), the balanced cut 3 and 3, by cell count
# alone. Both logs are checked, so the two runs are known to differ in layout. The answer must
# not move with them.
if(REMORA_ENABLE_MPI)
    set(SFC_CUT_LOG_B "max/mean rank load 1.125 by weight, 1.125 by cell count")
    set(SFC_CUT_LOG_A "SFC efficiency: 0.8")
else()
    set(SFC_CUT_LOG_B "boxes per rank 6 to 6")
    set(SFC_CUT_LOG_A "SFC efficiency: 1")
endif()
set(SFC_CUT_BOXES "amr.max_grid_size_x=48 amr.max_grid_size_y=32")
add_test_layout(DogboneAnalytic_loadbalance_sfc_cut DogboneAnalytic_landlayout "remora_exec"
                "plt00004" "chk00004"
                "remora.load_balance=amrex DistributionMapping.verbose=1 ${SFC_CUT_BOXES} ${FULL_LAYOUT}"
                "${SFC_CUT_BOXES} ${FULL_LAYOUT}" "${SFC_CUT_LOG_B}" "${SFC_CUT_LOG_A}")
add_test_layout_vs(DogboneAnalytic_drop DogboneAnalytic_landlayout_ref_full
                   DogboneAnalytic_landlayout "remora_exec" "plt00004" "chk00004"
                   "remora.drop_dry_boxes=true")
add_test_layout(DogboneAnalytic_MLdrop DogboneAnalytic_MLlandlayout "remora_exec"
                "plt00008" "chk00008" "${FULL_LAYOUT}" "remora.drop_dry_boxes=true")
add_test_layout_vs(DogboneAnalytic_drop_ghosts DogboneAnalytic_landlayout_ref_full
                   DogboneAnalytic_landlayout "remora_exec" "plt00004" "none"
                   "remora.drop_dry_boxes=true remora.dry_ghost_test=2 remora.dry_ghost_value=7")
add_test_restart_exact(DogboneAnalytic_drop_restart "remora_exec" "plt00010" "chk00005")
# Bulk fluxes work on the box grown by two cells, so on the ghost cells in dropped boxes too,
# with the logs, powers and divisions by air pressure of the COARE scheme; what they compute
# there has to stay finite. (NetCDF forcing, which CI does not build, was checked by hand.)
set(DROP_BULK "remora.bulk_fluxes=true remora.uwind_type=constant remora.vwind_type=constant remora.uwind=5.0 remora.vwind=2.0 remora.air_temperature=23.567 remora.air_humidity=0.776 remora.air_pressure=1013.48 remora.surface_radiation_flux=300.0 remora.rain=1.0e-5")
add_test_layout(DogboneAnalytic_drop_bulk DogboneAnalytic_landlayout "remora_exec"
                "plt00004" "chk00004" "${DROP_BULK} ${FULL_LAYOUT}" "${DROP_BULK} remora.drop_dry_boxes=true"
                "level 0 keeps 24 of 32 boxes")
# A build with particles drops no box (REMORA_land_layout.cpp), so there these would compare
# the full layout with itself, or, for drop_bulk, look for a box count that is never printed
# (#793). They are skipped instead.
if(REMORA_ENABLE_PARTICLES)
    set_tests_properties(DogboneAnalytic_drop DogboneAnalytic_MLdrop DogboneAnalytic_drop_ghosts
                         DogboneAnalytic_drop_restart DogboneAnalytic_drop_bulk
                         PROPERTIES DISABLED TRUE)
endif()

#=============================================================================
# Boxes hold whole water columns. A small amr.max_grid_size cuts the domain in x and y only,
# since amr.max_grid_size_z defaults to the number of vertical cells; the 24 boxes must give the
# single-box answer bitwise (before that default, the column was cut and the run aborted). A
# box cut in z on purpose is refused.
#=============================================================================

add_test_layout(DogboneAnalytic_maskring_mgs8 DogboneAnalytic_maskring "remora_exec"
                "plt00010" "chk00010" "" "amr.max_grid_size=8")
add_test_abort(DogboneAnalytic_split_column_abort "remora_exec" "Boxes must hold whole water columns")

#=============================================================================
# Performance tests
#=============================================================================


# Checkpoint restart and mismatch checks: a restart from CHKFILE must reproduce PLTFILE
# exactly, and restart must reject a checkpoint whose BiologyHeader model or Header
# component list differs from the run's. MISSING_HEADER (accept|reject) says whether a
# checkpoint without BiologyHeader restarts, as it does for models taking legacy files.
# An optional final checkpoint compares every level array as well as the plotfile.
function(add_test_checkpoint_restart TEST_NAME CHKFILE PLTFILE MISSING_HEADER)
    setup_test()
    resolve_test_exe("${TEST_DIR}" "remora_exec" TEST_EXE)
    set(FINAL_CHECKPOINT "-")
    if(ARGC GREATER 4)
        set(FINAL_CHECKPOINT "${ARGV4}")
    endif()
    # MPI_COMMANDS is deliberately split into launcher arguments for this script.
    separate_arguments(CHECKPOINT_MPI_COMMANDS NATIVE_COMMAND "${MPI_COMMANDS}")
    add_test(NAME ${TEST_NAME} COMMAND sh
        ${CMAKE_CURRENT_SOURCE_DIR}/check_checkpoint_restart.sh
        ${CURRENT_TEST_BINARY_DIR}/${TEST_NAME}.i ${FCOMPARE_EXE} ${CHKFILE} ${PLTFILE}
        ${MISSING_HEADER} ${FINAL_CHECKPOINT} ${SUBSET_COMPARE_EXE} ${CHECKPOINT_MPI_COMMANDS} ${TEST_EXE})
    set_tests_properties(${TEST_NAME} PROPERTIES TIMEOUT 5400
        PROCESSORS ${NP} WORKING_DIRECTORY "${CURRENT_TEST_BINARY_DIR}"
        LABELS "regression")
endfunction()
add_test_checkpoint_restart(Upwelling_Fennel_restart "chk00005" "plt00010" accept)
# ECB takes no checkpoint without BiologyHeader.
add_test_checkpoint_restart(Upwelling_ECB_restart    "chk00002" "plt00003" reject)

# Retained turbulence is exact; new cells use the coarse latest history slot.
add_test_run(GLS_regrid_lockstep Channel_Test_ML_seam remora_gls_regrid
  "remora.n_cell=20 24 12 remora.fixed_dt=1 remora.max_step=1 remora.plot_int=-1 remora.check_int=-1 amr.regrid_int=-1 remora.do_substep=0")
add_test_run(GLS_regrid_subcycle Channel_Test_ML_seam remora_gls_regrid
  "remora.n_cell=20 24 12 remora.fixed_dt=1 remora.max_step=1 remora.plot_int=-1 remora.check_int=-1 amr.regrid_int=-1 remora.do_substep=1")
add_test_run(GLS_regrid_floors Channel_Test_ML_seam remora_gls_regrid
  "remora.n_cell=12 12 4 amr.ref_ratio_vect=5 5 1 remora.max_step=0 remora.plot_int=-1 remora.check_int=-1 test.regrid_floors=1")

foreach(mode lockstep subcycle)
    compose_test_input(GLS_regrid_restart_${mode} Channel_Test_ML_seam)
    add_test_checkpoint_restart(GLS_regrid_restart_${mode} "chk00001" "plt00003" accept
                                "chk00003")
endforeach()

# The refined channel spans the y walls and the index of the coarse north face.
add_test_run(GLS_correction_predictor Channel_Test_ML_seam remora_gls_correction
    "remora.n_cell=12 12 3 remora.seam.in_box_hi=50000 300000 0 remora.fixed_dt=10 remora.max_step=0 remora.plot_int=-1 remora.check_int=-1 remora.gls_stability_type=canuto_a test.case=predictor")

# Manufactured columns exercise the advection floors, implicit solve, and length cap.
foreach(case bounds solve cap)
    set(nz 3)
    if(case STREQUAL "solve")
        set(nz 4)
    endif()
    set(pmin 1e-5)
    if(case STREQUAL "cap")
        set(pmin 1e-12)
    endif()
    set(correction_options
      "amr.max_level=0 remora.n_cell=12 12 ${nz} remora.is_periodic=1 1 0 remora.bc.ylo.type=Periodic remora.bc.yhi.type=Periodic remora.fixed_dt=10 remora.max_step=0 remora.plot_int=-1 remora.check_int=-1 remora.vertical_mixing_type=gls remora.gls_stability_type=canuto_a remora.gls_Pmin=${pmin} test.case=${case}")
    add_test_run(GLS_correction_${case} DoublyPeriodic remora_gls_correction "${correction_options}")
    if(case STREQUAL "cap")
        add_test_run(GLS_correction_cap_disabled DoublyPeriodic remora_gls_correction
          "${correction_options} remora.gls_length_cap=0")
    endif()
endforeach()

compose_test_input(GLS_Seamount_layout Seamount)
add_test_layout(GLS_Seamount_layout GLS_Seamount_layout remora_gls_correction
  "plt00003" "chk00003" "remora.omp_tile_size=8 8 1024000"
  "remora.omp_tile_size=1024000 1024000 1024000")

foreach(mode lockstep subcycle)
    set(name GLS_adaptive_restart_${mode})
    compose_test_input(${name} Channel_Test_ML_seam GLS_adaptive_restart)
    if(mode STREQUAL "subcycle")
        set(subcycle 1)
    else()
        set(subcycle 0)
    endif()
    add_test_layout(${name} ${name} remora_gls_correction "plt00003" "chk00003"
      "remora.do_substep=${subcycle}"
      "remora.do_substep=${subcycle} remora.restart=../runA/chk00002 test.case=evolve")
endforeach()

# MY25 shares the GLS predictor, with p=0 and m=n=1.
compose_test_input(GLS_MY25_layout Seamount GLS_Seamount_layout)
add_test_layout(GLS_MY25_layout GLS_MY25_layout remora_gls_correction
  "plt00003" "chk00003" "remora.gls_P=0 remora.gls_M=1 remora.gls_N=1 remora.omp_tile_size=8 8 1024000"
  "remora.gls_P=0 remora.gls_M=1 remora.gls_N=1 remora.omp_tile_size=1024000 1024000 1024000")

# remora.vert_adv_implicit, forced on everywhere by low Courant limits (the split takes most of
# W implicitly wherever it is not zero). Each test runs the case with the option off and on, and
# requires a different answer, so its check on the "on" run cannot pass because the split never
# engaged. Upwelling's salt is uniform and has no source, so the implicit tracer solves, and the
# thickness they divide by, must keep it at 35. Nothing here checks the implicit terms in the
# tke and gls solves: salt does not depend on them, and the difference only needs a change.
compose_test_input(Upwelling_GLS_vert_adv_implicit Upwelling_GLS)
add_test_r_selfdiffer(Upwelling_GLS_vert_adv_implicit "remora_exec" "plt00010"
    "remora.vert_adv_implicit=false" ""
    EXTREMA 1e-9 salt 35 35)
# Two levels, subcycled, with refluxing, the split forced on: the tracer total must still hold.
compose_test_input(Advection_ML_conservation_vert_adv_implicit Advection_ML_subcycle)
add_test_r_selfdiffer(Advection_ML_conservation_vert_adv_implicit "remora_exec" "plt00020"
    "remora.max_step=20 remora.plot_int=20 remora.do_reflux=1 remora.reflux_clamp=0 remora.vert_adv_implicit=false"
    "remora.max_step=20 remora.plot_int=20 remora.do_reflux=1 remora.reflux_clamp=0 remora.vert_adv_implicit=true remora.vert_adv_cu_max=0.02 remora.vert_adv_cu_max_uv=0.02"
    CONSERVATION tracer 1e-10 below)

# remora.gls_max_dt on BoundaryLayer (GLS, 50 s steps). A limit equal to the step gives one
# sub-step, which must reproduce the default; a limit of 10 s gives five, which must change
# the answer. tke and gls are in the plotfile so the comparison sees them directly.
compose_test_input(BoundaryLayer_gls_max_dt_one_substep BoundaryLayer)
add_test_r_selfcompare(BoundaryLayer_gls_max_dt_one_substep "remora_exec" "plt00010"
    "remora.gls_max_dt=0 remora.plot_vars_3d=salt temp x_velocity y_velocity tke gls"
    "remora.gls_max_dt=50 remora.plot_vars_3d=salt temp x_velocity y_velocity tke gls")
compose_test_input(BoundaryLayer_gls_max_dt_engaged BoundaryLayer)
add_test_r_selfdiffer(BoundaryLayer_gls_max_dt_engaged "remora_exec" "plt00010"
    "remora.gls_max_dt=0 remora.plot_vars_3d=salt temp x_velocity y_velocity tke gls"
    "remora.gls_max_dt=10 remora.plot_vars_3d=salt temp x_velocity y_velocity tke gls")
# Upwelling_GLS stretched to 100 levels at 600 s steps (see the input), where without sub-steps
# GLS overshoots and the along-channel flow runs 0.15 m/s faster than at 150 s steps. With 60 s
# sub-steps the flow must stay within 0.012 m/s of the 150 s run's extremes (-0.2925, 0.0151),
# and tke below 0.012 m2/s2. Without sub-steps x_velocity ranges over [-0.445, 0.037] and tke
# reaches 0.017; with sub-steps that skip weighting tke and gls by the layer thickness after the
# first, tke reaches 0.87.
compose_test_input(Upwelling_GLS_stretched_gls_max_dt Upwelling_GLS)
add_test_extrema(Upwelling_GLS_stretched_gls_max_dt "remora_exec" "plt00144" 0.012
    x_velocity -0.293 0.0151  tke 0 0)
# The same with remora.vert_adv_implicit forced on by low Courant limits. Its implicit W terms
# in the tke and gls solves must go in once per step, with the whole step, not in every
# sub-step: run B's peak tke must stay within 7e-4 of the run without the split (A, 2.1e-3).
# With the whole step in every sub-step, W advects tke and gls ten times a step and the peak
# falls to 8.1e-4. Run B must also differ from A, so the split engaged.
compose_test_input(Upwelling_GLS_stretched_gls_max_dt_vert_adv_implicit Upwelling_GLS
    Upwelling_GLS_stretched_gls_max_dt)
add_test_r_selfdiffer(Upwelling_GLS_stretched_gls_max_dt_vert_adv_implicit "remora_exec" "plt00144"
    "remora.vert_adv_implicit=false"
    "remora.vert_adv_implicit=true remora.vert_adv_cu_max=0.02 remora.vert_adv_cu_max_uv=0.02"
    EXTREMA 7e-4 tke 0 2.1e-3)
# A negative remora.gls_max_dt, and one that would take more than 1000 sub-steps a step, stop
# the run.
compose_test_input(BoundaryLayer_gls_max_dt_negative_abort BoundaryLayer)
add_test_abort(BoundaryLayer_gls_max_dt_negative_abort "remora_exec"
    "remora.gls_max_dt must be non-negative")
compose_test_input(BoundaryLayer_gls_max_dt_too_many_abort BoundaryLayer)
add_test_abort(BoundaryLayer_gls_max_dt_too_many_abort "remora_exec"
    "GLS sub-steps in a step of")

# remora.implicit_bdrag on DogboneAnalytic, which has quadratic bottom drag. Without drag the
# implicit bottom row reduces to the zero-flux one and prestep leaves out a zero stress, so
# the two routes must agree. With drag the option must change the answer.
compose_test_input(DogboneAnalytic_implicit_bdrag_no_drag DogboneAnalytic)
add_test_r_selfcompare(DogboneAnalytic_implicit_bdrag_no_drag "remora_exec" "plt00010"
    "remora.rdrag2=0 remora.implicit_bdrag=false"
    "remora.rdrag2=0 remora.implicit_bdrag=true")
compose_test_input(DogboneAnalytic_implicit_bdrag_engaged DogboneAnalytic)
add_test_r_selfdiffer(DogboneAnalytic_implicit_bdrag_engaged "remora_exec" "plt00010"
    "remora.implicit_bdrag=false"
    "remora.implicit_bdrag=true")
# A wind-driven column at 1200 s steps, where explicit drag grows without bound in the bottom
# layer (see the input). At steady state the bottom stress r*v balances the wind, so the
# bottom layer moves at -tau/r = -0.1/1025/1e-2 m/s whatever the drag route. The top layer's
# -0.10130859096 is the steady state of explicit drag at 300 s steps; the two routes' steady
# states coincide, since r*v_old = r*v_new there. Leaving the drag out of the 3D solve gives
# -0.0556 at the top, twice the drag rate -0.1148, and keeping the explicit stress in prestep as
# well grows without bound.
compose_test_input(DoublyPeriodic_implicit_bdrag_long_step DoublyPeriodic)
add_test_extrema(DoublyPeriodic_implicit_bdrag_long_step "remora_exec" "plt00288" 1e-9
    y_velocity -0.10130859096 -0.009756097561)

#=============================================================================
# The "debug" list: the tests the Debug CI job runs (ctest -L debug). The full suite runs in
# Release; Debug adds array bounds checks, AMREX_ASSERT and NaN-filled new arrays, which find
# a kernel reading outside its box or a value nobody set. So the list is chosen for which
# code it reaches, not for physics: small, short cases, at least one per part of the code.
# Keep it to about 10 minutes of tests in Debug, and add a short case when new code is not
# reached by any test here.
#=============================================================================
set(DEBUG_TESTS
    # Stepping, advection, EOS and bottom drag
    Seamount DoublyPeriodic Upwelling Channel_Test DoubleGyre BoundaryLayer DogboneAnalytic
    Upwelling_NLEOS Upwelling_qdrag Upwelling_logdrag
    # GLS and MY25
    Upwelling_GLS GLS_correction_bounds GLS_correction_cap GLS_correction_cap_disabled
    GLS_correction_solve GLS_correction_predictor GLS_regrid_lockstep GLS_regrid_subcycle
    GLS_MY25_layout GLS_Seamount_layout
    # KPP
    BoundaryLayer_KPP_ri_splines BoundaryLayer_KPP_ri_horavg BoundaryLayer_KPP_ri_veravg
    BoundaryLayer_KPP_ddmix BoundaryLayer_KPP_surface_layer BoundaryLayer_KPP_nonlocal
    BoundaryLayer_KPP_shapiro BoundaryLayer_KPP_tiled Upwelling_KPP_convection
    Channel_Test_KPP_bottom_layer
    # Biology
    Upwelling_ECB Seamount_Fennel_tiled Upwelling_Fennel_hires_init_ic
    # Surface fluxes and shortwave
    Advection_sw_penetration Advection_wind_minus_current
    # Boundary conditions
    BC_per_variable BC_symmetry
    # Multilevel: lockstep, subcycled, interpolation, refluxing, three levels, the CF cache
    DogboneAnalytic_MLvel DogboneAnalytic_MLquad DogboneAnalytic_ML_subcycle
    DogboneAnalytic_ML_conservation_lockstep DogboneAnalytic_ML_conservation
    Seamount_ML_uniform_salt Advection_3L_fixed_dt_warning
    DogboneAnalytic_MLvel_cf_fill_cache_check Channel_Test_ML_seam
    # Restart
    BoundaryLayer_KPP_restart DogboneAnalytic_maskring_restart GLS_adaptive_restart_lockstep
    GLS_adaptive_restart_subcycle DogboneAnalytic_drop_restart Upwelling_ECB_restart
    # Land masks, layout and dry boxes
    DogboneAnalytic_maskring DogboneAnalytic_maskring_mgs8 DogboneAnalytic_MLdryface
    DogboneAnalytic_MLmask_boxwater DogboneAnalytic_MLmask_boxland DogboneAnalytic_MLcoastskip
    DogboneAnalytic_MLmaskring_periodic DogboneAnalytic_MLmask_rr2
    # High-resolution bathymetry and initial state
    Seamount_hires_init DogboneAnalytic_hires_init_zeta Channel_Test_hires DogboneAnalytic_MLhires
)
# Registered only without PnetCDF, which the Debug job builds without
if (NOT REMORA_ENABLE_PNETCDF)
    list(APPEND DEBUG_TESTS TidalBoundary_no_pnetcdf_abort)
endif ()
foreach (test ${DEBUG_TESTS})
    if (NOT TEST ${test})
        message(FATAL_ERROR "The debug list names ${test}, which is not a test")
    endif ()
    set_property(TEST ${test} APPEND PROPERTY LABELS debug)
endforeach ()
