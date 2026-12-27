add_executable(mahoqc-mp2 main.cpp)
target_link_libraries(mahoqc-mp2 PRIVATE
    mahoqc::posthf mahoqc::scf mahoqc::symmetry mahoqc::integrals mahoqc::basis mahoqc::system
    mahoqc::io mahoqc::linalg mahoqc::core mahoqc_warnings)
mahoqc_add_executable_target(mahoqc-mp2)

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    function(mp2_contract mode)
        set(name mp2-executable-${mode})
        add_test(NAME ${name} COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_mp2.py
            $<TARGET_FILE:mahoqc-mp2> ${mode} ${MAHOQC_ENABLE_BINARY128} ${MAHOQC_ENABLE_MPFR})
        set_tests_properties(${name} PROPERTIES LABELS "M6;posthf")
        if(mode STREQUAL "hostile")
            set_tests_properties(${name} PROPERTIES SKIP_RETURN_CODE 77 ENVIRONMENT
                "GMPXX_DEFAULT_MPF_PRECISION_BITS=64;MPFRXX_DEFAULT_PRECISION_BITS=64;MPFRXX_DEFAULT_EMIN=-1000;MPFRXX_DEFAULT_EMAX=1000;MPFRXX_DEFAULT_ROUNDING_MODE=RNDU;MPCXX_DEFAULT_PRECISION_BITS=64;MPCXX_DEFAULT_REAL_PRECISION_BITS=64;MPCXX_DEFAULT_IMAG_PRECISION_BITS=80;MPCXX_DEFAULT_ROUNDING_MODE=RNDZ;MPCXX_DEFAULT_REAL_ROUNDING_MODE=RNDU;MPCXX_DEFAULT_IMAG_ROUNDING_MODE=RNDD;LC_ALL=de_DE.UTF-8;MAHOQC_TEST_HOSTILE_LOCALE=1")
        endif()
    endfunction()
    mp2_contract(contract)
    mp2_contract(replay)
    mp2_contract(hostile)
    mp2_contract(rohf)
    set_tests_properties(mp2-executable-rohf PROPERTIES LABELS "M10;posthf")
    add_test(NAME mp2-regression-fields
        COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_regression_fields.py)
    set_tests_properties(mp2-regression-fields PROPERTIES LABELS "M6;posthf")
endif()
mahoqc_isolate_directory_tests()
