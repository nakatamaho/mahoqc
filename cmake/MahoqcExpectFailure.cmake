# Runs a command that must fail: the test passes only when the command exits
# with a nonzero status and its output (standard output and standard error)
# matches a regular expression. Used by the tests of modified data, which must
# be rejected with a stated message.
#
#   cmake -DMAHOQC_EXPECTED_REGEX=<regex> -P MahoqcExpectFailure.cmake -- <command> [<argument>...]

if(NOT DEFINED MAHOQC_EXPECTED_REGEX OR MAHOQC_EXPECTED_REGEX STREQUAL "")
    message(FATAL_ERROR "MahoqcExpectFailure: MAHOQC_EXPECTED_REGEX is not set")
endif()

# The arguments after "--" form the command.
set(command "")
set(after_separator FALSE)
math(EXPR last_argument "${CMAKE_ARGC} - 1")
foreach(position RANGE 1 ${last_argument})
    if(after_separator)
        list(APPEND command "${CMAKE_ARGV${position}}")
    elseif(CMAKE_ARGV${position} STREQUAL "--")
        set(after_separator TRUE)
    endif()
endforeach()
if(NOT command)
    message(FATAL_ERROR "MahoqcExpectFailure: no command after \"--\"")
endif()

execute_process(
    COMMAND ${command}
    RESULT_VARIABLE result
    OUTPUT_VARIABLE output
    ERROR_VARIABLE output
)
message("${output}")
if(result EQUAL 0)
    message(FATAL_ERROR "MahoqcExpectFailure: the command succeeded; it must fail")
endif()
if(NOT output MATCHES "${MAHOQC_EXPECTED_REGEX}")
    message(FATAL_ERROR "MahoqcExpectFailure: the command failed (${result}) without the "
                        "expected message \"${MAHOQC_EXPECTED_REGEX}\"")
endif()
message("MahoqcExpectFailure: the command failed as expected (${result})")
