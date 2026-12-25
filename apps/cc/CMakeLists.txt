add_executable(mahoqc-cc main.cpp)
target_link_libraries(mahoqc-cc PRIVATE
    mahoqc::cc mahoqc::posthf mahoqc::scf mahoqc::symmetry mahoqc::integrals mahoqc::basis mahoqc::system
    mahoqc::io mahoqc::linalg mahoqc::core mahoqc_warnings)
mahoqc_add_executable_target(mahoqc-cc)

# results.cc of an output against the library; it reads the test molecules of the module.
add_executable(test_cc_output tests/test_output.cpp)
target_link_libraries(test_cc_output PRIVATE mahoqc::cc mahoqc::integrals mahoqc::symmetry
    mahoqc::io mahoqc_warnings)

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    set(cc_types binary32 binary64)
    if(MAHOQC_ENABLE_BINARY128)
        list(APPEND cc_types binary128)
    endif()
    set(cc_modes schema threshold:values threshold:iteration symmetry memory:below memory:above order exhausted hostile
        ch2:uhf ch2:rohf ch2:rhf-closed_shell ch2:rhf-spin_orbital)
    # One calculation with sanitizers takes 10 to 17 s.
    foreach(distance R 2R)
        list(APPEND cc_modes water:${distance}-closed_shell water:${distance}-spin_orbital-ccsd
            water:${distance}-spin_orbital-triples)
    endforeach()
    foreach(type IN LISTS cc_types)
        list(APPEND cc_modes results:${type} replay:${type})
    endforeach()
    if(MAHOQC_ENABLE_MPFR)
        list(APPEND cc_modes results:mpfr-closed results:mpfr-rohf results:mpfr-rohf-ccsd results:mpfr-small
            replay:mpfr)
    endif()
    foreach(mode IN LISTS cc_modes)
        string(REPLACE ":" "-" name cc-executable-${mode})
        add_test(NAME ${name} COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_cc.py
            $<TARGET_FILE:mahoqc-cc> $<TARGET_FILE:test_cc_output>
            ${CMAKE_BINARY_DIR}/${MAHOQC_BASIS_DATA_INSTALL_DIRECTORY} ${mode}
            ${MAHOQC_ENABLE_BINARY128} ${MAHOQC_ENABLE_MPFR})
        set_tests_properties(${name} PROPERTIES LABELS "M9;cc")
    endforeach()
    set_tests_properties(cc-executable-hostile PROPERTIES SKIP_RETURN_CODE 77 ENVIRONMENT
        "GMPXX_DEFAULT_MPF_PRECISION_BITS=64;MPFRXX_DEFAULT_PRECISION_BITS=64;MPFRXX_DEFAULT_EMIN=-1000;MPFRXX_DEFAULT_EMAX=1000;MPFRXX_DEFAULT_ROUNDING_MODE=RNDU;MPCXX_DEFAULT_PRECISION_BITS=64;MPCXX_DEFAULT_REAL_PRECISION_BITS=64;MPCXX_DEFAULT_IMAG_PRECISION_BITS=80;MPCXX_DEFAULT_ROUNDING_MODE=RNDZ;MPCXX_DEFAULT_REAL_ROUNDING_MODE=RNDU;MPCXX_DEFAULT_IMAG_ROUNDING_MODE=RNDD;LC_ALL=de_DE.UTF-8;MAHOQC_TEST_HOSTILE_LOCALE=1")
endif()
mahoqc_isolate_directory_tests()
