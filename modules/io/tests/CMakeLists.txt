find_package(Threads REQUIRED)

# Each test runs twice, as the tests of core and linalg do. The second run sets
# every environment variable that gmpfrxx_mkII reads to a value that would
# change results if the numerical context did not override it (see
# docs/design/runtime-model.md, "Numerical context"), and sets the C locale of the process from LC_ALL=de_DE.UTF-8, which
# has a decimal comma: the test program calls setlocale(LC_ALL, "") when
# MAHOQC_TEST_HOSTILE_LOCALE=1 and exits with status 77, reported as skipped,
# when the locale is not installed.
set(mahoqc_io_hostile_environment
    "GMPXX_DEFAULT_MPF_PRECISION_BITS=64"
    "MPFRXX_DEFAULT_PRECISION_BITS=64"
    "MPFRXX_DEFAULT_EMIN=-1000"
    "MPFRXX_DEFAULT_EMAX=1000"
    "MPFRXX_DEFAULT_ROUNDING_MODE=RNDU"
    "MPCXX_DEFAULT_PRECISION_BITS=64"
    "MPCXX_DEFAULT_REAL_PRECISION_BITS=64"
    "MPCXX_DEFAULT_IMAG_PRECISION_BITS=80"
    "MPCXX_DEFAULT_ROUNDING_MODE=RNDZ"
    "MPCXX_DEFAULT_REAL_ROUNDING_MODE=RNDU"
    "MPCXX_DEFAULT_IMAG_ROUNDING_MODE=RNDD"
    "LC_ALL=de_DE.UTF-8"
    "MAHOQC_TEST_HOSTILE_LOCALE=1"
)

# The milestone as written in the top-level CMakeLists.txt, read from the file
# text rather than from MAHOQC_MILESTONE, so that the test of the provenance
# compares two independent routes. Exactly one line states it.
file(STRINGS ${PROJECT_SOURCE_DIR}/CMakeLists.txt mahoqc_io_milestone_lines
     REGEX "^[ \t]*set\\(MAHOQC_MILESTONE[ \t]")
if(NOT mahoqc_io_milestone_lines MATCHES "^set\\(MAHOQC_MILESTONE (m[0-9][0-9][0-9](-dev)?)\\)$")
    message(FATAL_ERROR "Expected one line set(MAHOQC_MILESTONE mNNN[-dev]) in "
                        "${PROJECT_SOURCE_DIR}/CMakeLists.txt, found: '${mahoqc_io_milestone_lines}'")
endif()
set(mahoqc_io_written_milestone "${CMAKE_MATCH_1}")

foreach(test_name IN ITEMS json sha256 xyz input output sidecar)
    add_executable(io_test_${test_name} test_${test_name}.cpp)
    target_link_libraries(io_test_${test_name} PRIVATE mahoqc::io mahoqc_warnings Threads::Threads)
    # The tests may include the internal headers of src/ to observe file access.
    target_include_directories(io_test_${test_name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/../src)
    add_test(NAME io-${test_name} COMMAND io_test_${test_name})
    set_tests_properties(io-${test_name} PROPERTIES LABELS "M0;io")
    add_test(NAME io-${test_name}-hostile-environment COMMAND io_test_${test_name})
    set_tests_properties(io-${test_name}-hostile-environment PROPERTIES
        LABELS "M0;io"
        SKIP_RETURN_CODE 77
        ENVIRONMENT "${mahoqc_io_hostile_environment}"
    )
endforeach()
target_compile_definitions(io_test_output PRIVATE
    MAHOQC_TEST_WRITTEN_MILESTONE="${mahoqc_io_written_milestone}"
    MAHOQC_TEST_MPLAPACK_REVISION="${MAHOQC_MPLAPACK_REVISION}")

# io_check_input reads one input document completely, as an executable does.
# The tests of the samples run it on every samples/M<6-digit milestone>/<sample>/input.json
# (cmake/MahoqcSamples.cmake) and rely on its exit status. Its own tests check
# the exit status and the output together (expect_exit_and_output.cmake): a
# valid sample of the fixture samples directory gives 0 and "valid"; an input
# whose multiplicity is 0 gives 1, with its error kind and location; a call
# without an input, or with two, is a usage error, 2. --cc admits the two
# thresholds of mahoqc-cc and refuses zero; neither --cc nor --ci admits a
# threshold of the other. The three modes of M10 differ in their sections, and
# those of the paths require method.correlation "mp2".
add_executable(io_check_input check_input.cpp)
target_link_libraries(io_check_input PRIVATE mahoqc::io mahoqc_warnings)
set(mahoqc_io_expect_script ${CMAKE_CURRENT_SOURCE_DIR}/expect_exit_and_output.cmake)
add_test(NAME io-check-input-valid
         COMMAND ${CMAKE_COMMAND}
                 -DPROGRAM=$<TARGET_FILE:io_check_input>
                 -DARGUMENT_1=${PROJECT_SOURCE_DIR}/tests/fixtures/regression-tools/samples/M000000/h2-geometry-file/input.json
                 -DEXPECTED_EXIT=0
                 "-DEXPECTED_OUTPUT=h2-geometry-file/input\\.json: valid\n$"
                 -P ${mahoqc_io_expect_script})
add_test(NAME io-check-input-rejects
         COMMAND ${CMAKE_COMMAND}
                 -DPROGRAM=$<TARGET_FILE:io_check_input>
                 -DARGUMENT_1=${PROJECT_SOURCE_DIR}/tests/fixtures/io-check-input/invalid-multiplicity.json
                 -DEXPECTED_EXIT=1
                 "-DEXPECTED_OUTPUT=invalid-multiplicity\\.json: invalid_input at system\\.multiplicity: "
                 -P ${mahoqc_io_expect_script})
add_test(NAME io-check-input-usage
         COMMAND ${CMAKE_COMMAND}
                 -DPROGRAM=$<TARGET_FILE:io_check_input>
                 -DEXPECTED_EXIT=2
                 "-DEXPECTED_OUTPUT=^usage: io_check_input \\[--symmetry[|]--mp2[|]--ci[|]--cc[|]--cc-gradient[|]--mp2-gradient[|]--mp2-optimize[|]--mp2-frequencies[|]--cc-optimize[|]--cc-frequencies[|]--gausslet[|]--gausslet-mp2[|]--gausslet-cc\\] <input\\.json>\n$"
                 -P ${mahoqc_io_expect_script})
add_test(NAME io-check-input-usage-two-inputs
         COMMAND ${CMAKE_COMMAND}
                 -DPROGRAM=$<TARGET_FILE:io_check_input>
                 -DARGUMENT_1=first.json
                 -DARGUMENT_2=second.json
                 -DEXPECTED_EXIT=2
                 "-DEXPECTED_OUTPUT=^usage: io_check_input \\[--symmetry[|]--mp2[|]--ci[|]--cc[|]--cc-gradient[|]--mp2-gradient[|]--mp2-optimize[|]--mp2-frequencies[|]--cc-optimize[|]--cc-frequencies[|]--gausslet[|]--gausslet-mp2[|]--gausslet-cc\\] <input\\.json>\n$"
                 -P ${mahoqc_io_expect_script})
set_tests_properties(io-check-input-valid io-check-input-rejects io-check-input-usage
                     io-check-input-usage-two-inputs PROPERTIES LABELS "M0;io")
foreach(entry IN ITEMS
        "accepted|--cc|cc-thresholds|0|json: valid"
        "zero-residual|--cc|cc-residual-zero|1|json: invalid_input at numerics\\.thresholds\\.cc_residual: "
        "zero-energy-change|--cc|cc-energy-change-zero|1|json: invalid_input at numerics\\.thresholds\\.cc_energy_change: "
        "for-ci|--ci|cc-thresholds|1|json: invalid_input at numerics\\.thresholds\\.cc_residual: "
        "of-ci|--cc|ci-residual|1|json: invalid_input at numerics\\.thresholds\\.ci_residual: ")
    string(REPLACE "|" ";" entry "${entry}")
    list(GET entry 0 name)
    list(GET entry 1 mode)
    list(GET entry 2 file)
    list(GET entry 3 status)
    list(GET entry 4 output)
    add_test(NAME io-check-input-cc-threshold-${name}
             COMMAND ${CMAKE_COMMAND}
                     -DPROGRAM=$<TARGET_FILE:io_check_input>
                     -DARGUMENT_1=${mode}
                     -DARGUMENT_2=${PROJECT_SOURCE_DIR}/tests/fixtures/io-check-input/${file}.json
                     -DEXPECTED_EXIT=${status}
                     "-DEXPECTED_OUTPUT=${output}"
                     -P ${mahoqc_io_expect_script})
    set_tests_properties(io-check-input-cc-threshold-${name} PROPERTIES LABELS "M9;io")
endforeach()
foreach(entry IN ITEMS
        "valid|--cc-gradient|cc-gradient|0|json: valid"
        "for-cc|--cc|cc-gradient|1|json: invalid_input at cc_gradient: "
        "optimize|--cc-optimize|cc-optimize|0|json: valid"
        "frequencies|--cc-frequencies|cc-frequencies|0|json: valid"
        "path-for-mp2|--mp2-optimize|cc-optimize|1|json: invalid_input at cc: "
        "for-path|--cc-optimize|cc-gradient|1|json: invalid_input at method\\.correlation: Expected ccsd"
        "correlation|--cc-gradient|mp2-correlation|1|json: invalid_input at mp2: ")
    string(REPLACE "|" ";" entry "${entry}")
    list(GET entry 0 name)
    list(GET entry 1 mode)
    list(GET entry 2 file)
    list(GET entry 3 status)
    list(GET entry 4 output)
    add_test(NAME io-check-input-cc-gradient-${name}
             COMMAND ${CMAKE_COMMAND}
                     -DPROGRAM=$<TARGET_FILE:io_check_input>
                     -DARGUMENT_1=${mode}
                     -DARGUMENT_2=${PROJECT_SOURCE_DIR}/tests/fixtures/io-check-input/${file}.json
                     -DEXPECTED_EXIT=${status}
                     "-DEXPECTED_OUTPUT=${output}"
                     -P ${mahoqc_io_expect_script})
    set_tests_properties(io-check-input-cc-gradient-${name} PROPERTIES LABELS "M11;io")
endforeach()
foreach(entry IN ITEMS
        "gradient|--mp2-gradient|mp2-gradient|0|json: valid"
        "optimize|--mp2-optimize|mp2-optimize|0|json: valid"
        "frequencies|--mp2-frequencies|mp2-frequencies|0|json: valid"
        "gradient-for-path|--mp2-frequencies|mp2-gradient|1|json: invalid_input at method\\.correlation: Expected mp2"
        "path-for-gradient|--mp2-gradient|mp2-correlation|1|json: invalid_input at method\\.correlation: Unknown key"
        "optimize-for-frequencies|--mp2-frequencies|mp2-optimize|1|json: invalid_input at optimization: "
        "zero-response|--mp2-gradient|mp2-response-zero|1|json: invalid_input at numerics\\.thresholds\\.mp2_response: "
        "zero-orbital-gradient|--mp2-gradient|mp2-orbital-gradient-zero|1|json: invalid_input at numerics\\.thresholds\\.orbital_gradient: "
        "for-mp2|--mp2|mp2-gradient|1|json: invalid_input at mp2_gradient: ")
    string(REPLACE "|" ";" entry "${entry}")
    list(GET entry 0 name)
    list(GET entry 1 mode)
    list(GET entry 2 file)
    list(GET entry 3 status)
    list(GET entry 4 output)
    add_test(NAME io-check-input-mp2-${name}
             COMMAND ${CMAKE_COMMAND}
                     -DPROGRAM=$<TARGET_FILE:io_check_input>
                     -DARGUMENT_1=${mode}
                     -DARGUMENT_2=${PROJECT_SOURCE_DIR}/tests/fixtures/io-check-input/${file}.json
                     -DEXPECTED_EXIT=${status}
                     "-DEXPECTED_OUTPUT=${output}"
                     -P ${mahoqc_io_expect_script})
    set_tests_properties(io-check-input-mp2-${name} PROPERTIES LABELS "M10;io")
endforeach()

mahoqc_isolate_directory_tests()
