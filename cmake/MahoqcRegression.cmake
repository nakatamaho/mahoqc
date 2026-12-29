# Registration of the regression suite with CTest.
#
# One CTest test per pair of a case and a scalar type, named
# regression:<case>:<scalar type>, labelled "regression", with its milestone,
# and with "fast" or "slow" (docs/design/regression-harness.md, "Tools"). The
# list comes from `tools/run-regression.py --list`, which reads the milestone
# directories regressions/M<6-digit milestone>/, with G in place of M for the
# gausslet line, and the comparison
# specifications. The milestone label is the short name of ROADMAP.md: M0 for
# the directory M000000. A scalar type is registered only
# when this build enables it. Regression runs use one back-end thread:
# run-regression sets the thread variables of the BLAS, LAPACK, and OpenMP
# libraries to 1, and check-regression-files requires the input of a case to
# leave numerics.threads at its default of 1.
#
# Every test has a TIMEOUT: 300 s for a fast case and 1800 s for a slow one.
#
# A scalar type for which the comparison specification expects an error
# document (expected_errors; docs/design/regression-harness.md, "Expected
# errors") is registered in the same way, with the additional label
# "expected-error"; its test passes when the run gives the expected error.
#
# The executable a case names is the CMake target of that name. When the
# target does not exist in this build, the test is still registered and fails,
# so that a milestone cannot pass without its executables.
#
# Failures of the regression files never leave a milestone without tests:
#
# - a case that cannot be loaded is registered as the failing test
#   regression:<case>:invalid, which runs check-regression-files on that case;
#   the other cases stay registered;
# - when the listing as a whole fails (the layout of the regression directory
#   has a problem: an unexpected entry, a misnamed case directory, or a case
#   name in two milestone directories), the test
#   regression:configuration-error is registered instead. It always fails with
#   the message of the listing and carries the label "regression" and the
#   label of every milestone directory M<6 digits>.
#
# Call mahoqc_add_regression_tests() after every module and application has
# been added, so that the targets exist. Requires Python3::Interpreter.
# The optional arguments REGRESSION_DIR and TOOLS_DIR exist for the test of
# this file (tests/test_regression_cmake.py).

set(MAHOQC_REGRESSION_FAILURE_SCRIPT ${CMAKE_CURRENT_LIST_DIR}/MahoqcRegressionFailure.cmake)
set(MAHOQC_REGRESSION_TOOLS_DIR ${CMAKE_CURRENT_LIST_DIR}/../tools)

function(mahoqc_add_regression_tests)
    cmake_parse_arguments(PARSE_ARGV 0 arg "" "REGRESSION_DIR;TOOLS_DIR" "")
    set(regression_dir ${PROJECT_SOURCE_DIR}/regressions)
    if(arg_REGRESSION_DIR)
        set(regression_dir ${arg_REGRESSION_DIR})
    endif()
    set(tools_dir ${MAHOQC_REGRESSION_TOOLS_DIR})
    if(arg_TOOLS_DIR)
        set(tools_dir ${arg_TOOLS_DIR})
    endif()
    set(tool ${tools_dir}/run-regression.py)
    set(checker ${tools_dir}/check-regression-files.py)

    # Configure again when a regression file is added, removed, or changed,
    # and when a milestone or case directory is added or removed.
    file(GLOB_RECURSE regression_files CONFIGURE_DEPENDS ${regression_dir}/*.json)
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${regression_files})
    file(GLOB regression_entries CONFIGURE_DEPENDS LIST_DIRECTORIES true ${regression_dir}/*
         ${regression_dir}/[MG]*/*)

    # The label of every milestone directory, for the placeholder test: the
    # short name M<n>. 1 followed by the six digits, minus 1000000, is the
    # number without leading zeros, which math(EXPR) could otherwise misread.
    file(GLOB milestone_directories RELATIVE ${regression_dir} LIST_DIRECTORIES true ${regression_dir}/[MG]*)
    list(SORT milestone_directories)
    set(milestone_labels "")
    foreach(milestone_directory IN LISTS milestone_directories)
        if(milestone_directory MATCHES "^([MG])([0-9][0-9][0-9][0-9][0-9][0-9])$")
            set(milestone_series ${CMAKE_MATCH_1})
            set(milestone_digits ${CMAKE_MATCH_2})
            if(IS_DIRECTORY ${regression_dir}/${milestone_directory})
                math(EXPR milestone_number "1${milestone_digits} - 1000000")
                list(APPEND milestone_labels ${milestone_series}${milestone_number})
            endif()
        endif()
    endforeach()

    set(enabled_types binary32 binary64)
    if(MAHOQC_ENABLE_BINARY128)
        list(APPEND enabled_types binary128)
    endif()
    if(MAHOQC_ENABLE_MPFR)
        list(APPEND enabled_types mpfr)
    endif()
    list(JOIN enabled_types "," enabled_types_text)

    execute_process(
        COMMAND ${Python3_EXECUTABLE} ${tool} --list --enabled-types ${enabled_types_text}
                --regression-dir ${regression_dir}
        OUTPUT_VARIABLE listing
        ERROR_VARIABLE listing_error
        RESULT_VARIABLE listing_status
    )
    if(NOT listing_status EQUAL 0)
        set(message_file ${CMAKE_BINARY_DIR}/regression-configuration-error.txt)
        file(WRITE ${message_file}
             "The regression files could not be listed when this build was configured, so no "
             "regression case is registered. Fix the files (tools/check-regression-files.py "
             "reports every problem) and configure again.\n${listing_error}")
        add_test(
            NAME regression:configuration-error
            COMMAND ${CMAKE_COMMAND} -DMESSAGE_FILE=${message_file} -P ${MAHOQC_REGRESSION_FAILURE_SCRIPT}
        )
        set_tests_properties(regression:configuration-error PROPERTIES
                             LABELS "regression;${milestone_labels}" TIMEOUT 300)
        message(WARNING "The regression files are not valid; the failing test "
                        "regression:configuration-error is registered in place of the cases.\n"
                        "${listing_error}")
        return()
    endif()

    string(REPLACE "\n" ";" lines "${listing}")
    set(count 0)
    set(invalid 0)
    foreach(line IN LISTS lines)
        if(line STREQUAL "")
            continue()
        endif()
        string(REPLACE "\t" ";" fields "${line}")
        list(GET fields 0 kind)
        list(GET fields 1 case_name)
        if(kind STREQUAL "invalid")
            list(GET fields 2 milestone)
            list(GET fields 3 reason)
            set(test_name regression:${case_name}:invalid)
            add_test(
                NAME ${test_name}
                COMMAND Python3::Interpreter ${checker} --case ${case_name} --regression-dir ${regression_dir}
            )
            set_tests_properties(${test_name} PROPERTIES LABELS "regression;${milestone}" TIMEOUT 300)
            message(WARNING "Regression case ${case_name} cannot be loaded and is registered as the "
                            "failing test ${test_name}: ${reason}")
            math(EXPR invalid "${invalid} + 1")
            continue()
        endif()
        list(GET fields 2 scalar_tag)
        list(GET fields 3 milestone)
        list(GET fields 4 speed)
        list(GET fields 5 program)
        list(GET fields 6 outcome)
        if(TARGET ${program})
            set(program_argument --program $<TARGET_FILE:${program}>)
        else()
            # No such target: run-regression reports the missing executable.
            set(program_argument --program ${CMAKE_BINARY_DIR}/${program}-is-not-built)
        endif()
        if(speed STREQUAL "slow")
            set(timeout 1800)
        else()
            set(timeout 300)
        endif()
        set(test_name regression:${case_name}:${scalar_tag})
        add_test(
            NAME ${test_name}
            COMMAND Python3::Interpreter ${tool} --case ${case_name} --scalar-type ${scalar_tag}
                    ${program_argument} --regression-dir ${regression_dir}
                    --work-dir ${CMAKE_BINARY_DIR}/regression-work
        )
        set(labels "regression;${milestone};${speed}")
        if(outcome STREQUAL "expected-error")
            list(APPEND labels expected-error)
        endif()
        set_tests_properties(${test_name} PROPERTIES LABELS "${labels}" TIMEOUT ${timeout})
        math(EXPR count "${count} + 1")
    endforeach()
    message(STATUS "Regression tests registered: ${count}, invalid cases: ${invalid}")
endfunction()
