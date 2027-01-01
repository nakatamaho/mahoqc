# Registration of the samples with CTest.
#
# The samples are example inputs for users under
# samples/M<6-digit milestone>/<sample>/, with G in place of M for the gausslet
# line (samples/README.md and
# docs/design/regression-harness.md, "Samples"). One CTest test per sample,
# named sample:<sample>, runs io_check_input on its input.json: the complete
# validation of the input by the io reader, including its XYZ file. The test is
# labelled "samples" and with the short name of its milestone (M0 for the
# directory M000000), so that a milestone run covers the samples of that
# milestone. As for the regression cases, a sample is registered only when this
# build enables the scalar type its input requests (numerics.scalar_type,
# read here with string(JSON)); an input from which no scalar type can be read
# is registered, and its test reports why it is invalid. Should io_check_input
# still meet an unbuilt scalar type, it exits with 77 and the test is reported
# as skipped, which tools/ci/run-ctest.sh treats as a failure. The naming and
# layout of the samples are checked by the test samples-files
# (tools/check-samples.py), registered in CMakeLists.txt. A sample reached
# through a symbolic link (the samples directory, its milestone directory, the
# sample directory, input.json, or the geometry file the input names) is not
# registered, so that no link is followed; samples-files reports the link.
#
# Call mahoqc_add_sample_tests() after modules/io has been added, so that the
# target io_check_input exists. The optional argument SAMPLES_DIR replaces
# samples/ of the project. SYMMETRY_CAPABLE lists samples for consumers
# that accept a distance override even without a symmetry section.
# MP2_CAPABLE, CI_CAPABLE, CC_CAPABLE, CC_GRADIENT_CAPABLE, MP2_GRADIENT_CAPABLE, GAUSSLET_CAPABLE, GAUSSLET_MP2_CAPABLE and GAUSSLET_CC_CAPABLE enable their respective
# executable sections; MP2_OPTIMIZE_CAPABLE and MP2_FREQUENCIES_CAPABLE those of
# mahoqc-optimize and mahoqc-frequencies with method.correlation "mp2", which they require, and
# CC_OPTIMIZE_CAPABLE and CC_FREQUENCIES_CAPABLE those with "ccsd" or "ccsd(t)".
# A sample of GAUSSLET_MP2_CAPABLE has a second input, reference-input.json, read by the test
# sample:<sample>:reference. One of GAUSSLET_CC_CAPABLE has a third one, space-input.json, read by
# sample:<sample>:space.

function(mahoqc_add_sample_tests)
    cmake_parse_arguments(PARSE_ARGV 0 arg "" "SAMPLES_DIR" "SYMMETRY_CAPABLE;MP2_CAPABLE;CI_CAPABLE;CC_CAPABLE;CC_GRADIENT_CAPABLE;MP2_GRADIENT_CAPABLE;MP2_OPTIMIZE_CAPABLE;MP2_FREQUENCIES_CAPABLE;CC_OPTIMIZE_CAPABLE;CC_FREQUENCIES_CAPABLE;GAUSSLET_CAPABLE;GAUSSLET_MP2_CAPABLE;GAUSSLET_CC_CAPABLE")
    set(samples_dir ${PROJECT_SOURCE_DIR}/samples)
    if(arg_SAMPLES_DIR)
        set(samples_dir ${arg_SAMPLES_DIR})
    endif()
    if(NOT TARGET io_check_input)
        message(FATAL_ERROR "mahoqc_add_sample_tests: the target io_check_input does not exist")
    endif()

    # Configure again when a sample input is added or removed.
    file(GLOB sample_inputs CONFIGURE_DEPENDS ${samples_dir}/[MG]*/*/input.json)
    if(IS_SYMLINK ${samples_dir})
        set(sample_inputs "")
    endif()
    set(count 0)
    set(registered "")
    foreach(input IN LISTS sample_inputs)
        file(RELATIVE_PATH relative ${samples_dir} ${input})
        # Only [MG]<6 digits>/<sample>/input.json; check-samples reports anything else.
        if(NOT relative MATCHES "^([MG])([0-9][0-9][0-9][0-9][0-9][0-9])/([a-z0-9]+(-[a-z0-9]+)*)/input\\.json$")
            continue()
        endif()
        set(milestone_series ${CMAKE_MATCH_1})
        set(milestone_digits ${CMAKE_MATCH_2})
        set(sample_name ${CMAKE_MATCH_3})
        set(milestone_dir ${samples_dir}/${milestone_series}${milestone_digits})
        set(sample_dir ${milestone_dir}/${sample_name})
        if(IS_SYMLINK ${milestone_dir} OR IS_SYMLINK ${sample_dir} OR IS_SYMLINK ${input})
            continue()
        endif()
        # A name in two milestone directories is registered once; check-samples
        # reports the duplicate.
        if(sample_name IN_LIST registered)
            continue()
        endif()
        list(APPEND registered ${sample_name})
        file(READ ${input} input_text)
        string(JSON geometry_file ERROR_VARIABLE geometry_error GET "${input_text}" system geometry file)
        if(NOT geometry_error AND NOT "${geometry_file}" STREQUAL "" AND IS_SYMLINK "${sample_dir}/${geometry_file}")
            continue()
        endif()
        string(JSON scalar_type ERROR_VARIABLE json_error GET "${input_text}" numerics scalar_type)
        if(NOT json_error AND ((scalar_type STREQUAL "binary128" AND NOT MAHOQC_ENABLE_BINARY128)
                               OR (scalar_type STREQUAL "mpfr" AND NOT MAHOQC_ENABLE_MPFR)))
            message(STATUS "Sample ${sample_name} requests ${scalar_type}, which this build does not "
                           "enable; it is not registered")
            continue()
        endif()
        # 1 followed by the six digits, minus 1000000: the milestone number
        # without leading zeros, which math(EXPR) could otherwise misread.
        math(EXPR milestone_number "1${milestone_digits} - 1000000")
        set(test_name sample:${sample_name})
        set(reader_options "")
        if(sample_name IN_LIST arg_MP2_GRADIENT_CAPABLE)
            set(reader_options --mp2-gradient)
        elseif(sample_name IN_LIST arg_MP2_OPTIMIZE_CAPABLE)
            set(reader_options --mp2-optimize)
        elseif(sample_name IN_LIST arg_MP2_FREQUENCIES_CAPABLE)
            set(reader_options --mp2-frequencies)
        elseif(sample_name IN_LIST arg_CC_OPTIMIZE_CAPABLE)
            set(reader_options --cc-optimize)
        elseif(sample_name IN_LIST arg_CC_FREQUENCIES_CAPABLE)
            set(reader_options --cc-frequencies)
        elseif(sample_name IN_LIST arg_CC_GRADIENT_CAPABLE)
            set(reader_options --cc-gradient)
        elseif(sample_name IN_LIST arg_GAUSSLET_CAPABLE)
            set(reader_options --gausslet)
        elseif(sample_name IN_LIST arg_GAUSSLET_MP2_CAPABLE)
            set(reader_options --gausslet-mp2)
        elseif(sample_name IN_LIST arg_GAUSSLET_CC_CAPABLE)
            set(reader_options --gausslet-cc)
        elseif(sample_name IN_LIST arg_CC_CAPABLE)
            set(reader_options --cc)
        elseif(sample_name IN_LIST arg_CI_CAPABLE)
            set(reader_options --ci)
        elseif(sample_name IN_LIST arg_MP2_CAPABLE)
            set(reader_options --mp2)
        elseif(sample_name IN_LIST arg_SYMMETRY_CAPABLE)
            set(reader_options --symmetry)
        endif()
        add_test(NAME ${test_name} COMMAND io_check_input ${reader_options} ${input})
        set_tests_properties(${test_name} PROPERTIES LABELS "samples;${milestone_series}${milestone_number}"
                             SKIP_RETURN_CODE 77 TIMEOUT 300)
        math(EXPR count "${count} + 1")
        if(sample_name IN_LIST arg_GAUSSLET_MP2_CAPABLE OR sample_name IN_LIST arg_GAUSSLET_CC_CAPABLE)
            add_test(NAME ${test_name}:reference COMMAND io_check_input --gausslet ${sample_dir}/reference-input.json)
            set_tests_properties(${test_name}:reference PROPERTIES LABELS "samples;${milestone_series}${milestone_number}"
                                 SKIP_RETURN_CODE 77 TIMEOUT 300)
        endif()
        if(sample_name IN_LIST arg_GAUSSLET_CC_CAPABLE)
            add_test(NAME ${test_name}:space COMMAND io_check_input --gausslet-mp2 ${sample_dir}/space-input.json)
            set_tests_properties(${test_name}:space PROPERTIES LABELS "samples;${milestone_series}${milestone_number}"
                                 SKIP_RETURN_CODE 77 TIMEOUT 300)
        endif()
    endforeach()
    message(STATUS "Sample tests registered: ${count}")
endfunction()
