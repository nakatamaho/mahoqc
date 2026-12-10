# The environment of the CTest tests. See docs/design/basis.md, "Finding the
# data directory" ("Tests and the regression harness").
#
# MAHOQC_BASIS_DATA_DIR is an input outside the input document, so a value
# set in a developer's environment must not reach a test.
# mahoqc_isolate_directory_tests() gives every test registered so far in the
# current directory that does not already name the variable in its
# ENVIRONMENT_MODIFICATION the entry MAHOQC_BASIS_DATA_DIR=unset:. A test
# that sets the variable itself registers MAHOQC_BASIS_DATA_DIR=set:<path>
# before the call. Every CMakeLists.txt that adds tests calls it at its end;
# the test basis-data-environment checks the result for every test.

function(mahoqc_isolate_directory_tests)
    get_property(tests DIRECTORY PROPERTY TESTS)
    foreach(test IN LISTS tests)
        get_property(modifications TEST ${test} PROPERTY ENVIRONMENT_MODIFICATION)
        set(named FALSE)
        foreach(modification IN LISTS modifications)
            if(modification MATCHES "^MAHOQC_BASIS_DATA_DIR=")
                set(named TRUE)
            endif()
        endforeach()
        if(NOT named)
            set_property(TEST ${test} APPEND PROPERTY ENVIRONMENT_MODIFICATION
                         "MAHOQC_BASIS_DATA_DIR=unset:")
        endif()
    endforeach()
endfunction()
