# Runs a program and checks both its exit status and its output, for the tests
# of io_check_input: CTest's PASS_REGULAR_EXPRESSION alone ignores the exit
# status, and the tests of the samples rely on it.
#
# Usage:
#   cmake -DPROGRAM=<path> [-DARGUMENT_1=<a>] [-DARGUMENT_2=<b>]
#         -DEXPECTED_EXIT=<status> -DEXPECTED_OUTPUT=<regular expression>
#         -P expect_exit_and_output.cmake
#
# The program is run with ARGUMENT_1 and ARGUMENT_2, those that are defined, in
# that order. EXPECTED_OUTPUT is matched against standard output followed by
# standard error. The script fails, and with it the test, when the exit status
# differs from EXPECTED_EXIT or the output does not match.

foreach(required IN ITEMS PROGRAM EXPECTED_EXIT EXPECTED_OUTPUT)
    if(NOT DEFINED ${required})
        message(FATAL_ERROR "expect_exit_and_output.cmake: ${required} is not defined")
    endif()
endforeach()

set(command "${PROGRAM}")
foreach(index IN ITEMS 1 2)
    if(DEFINED ARGUMENT_${index})
        list(APPEND command "${ARGUMENT_${index}}")
    endif()
endforeach()

execute_process(COMMAND ${command}
                RESULT_VARIABLE status
                OUTPUT_VARIABLE standard_output
                ERROR_VARIABLE standard_error)
set(output "${standard_output}${standard_error}")
message(STATUS "exit status: ${status}")
message(STATUS "output:\n${output}")

if(NOT "${status}" STREQUAL "${EXPECTED_EXIT}")
    message(FATAL_ERROR "the exit status is ${status}, expected ${EXPECTED_EXIT}")
endif()
if(NOT output MATCHES "${EXPECTED_OUTPUT}")
    message(FATAL_ERROR "the output does not match the regular expression ${EXPECTED_OUTPUT}")
endif()
