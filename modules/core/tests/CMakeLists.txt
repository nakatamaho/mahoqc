find_package(Threads REQUIRED)

foreach(test_name IN ITEMS constants decimal error math numerical_context scalar_traits
        stored_bytes)
    add_executable(core_test_${test_name} test_${test_name}.cpp)
    target_link_libraries(core_test_${test_name} PRIVATE mahoqc::core mahoqc_warnings Threads::Threads)
    add_test(NAME core-${test_name} COMMAND core_test_${test_name})
    set_tests_properties(core-${test_name} PROPERTIES LABELS "M0;core")
    # The same test with every environment variable that gmpfrxx_mkII reads set
    # to a value that would change results if the numerical context did not
    # override it (see docs/design/runtime-model.md, "Numerical context"), and
    # with the C locale of the process set from LC_ALL=de_DE.UTF-8, which has a
    # decimal comma. The test program calls setlocale(LC_ALL, "") when
    # MAHOQC_TEST_HOSTILE_LOCALE=1 and exits with status 77, reported as
    # skipped, when the locale is not installed.
    add_test(NAME core-${test_name}-hostile-environment COMMAND core_test_${test_name})
    set_tests_properties(core-${test_name}-hostile-environment PROPERTIES
        LABELS "M0;core"
        SKIP_RETURN_CODE 77
        ENVIRONMENT "GMPXX_DEFAULT_MPF_PRECISION_BITS=64;MPFRXX_DEFAULT_PRECISION_BITS=64;MPFRXX_DEFAULT_EMIN=-1000;MPFRXX_DEFAULT_EMAX=1000;MPFRXX_DEFAULT_ROUNDING_MODE=RNDU;MPCXX_DEFAULT_PRECISION_BITS=64;MPCXX_DEFAULT_REAL_PRECISION_BITS=64;MPCXX_DEFAULT_IMAG_PRECISION_BITS=80;MPCXX_DEFAULT_ROUNDING_MODE=RNDZ;MPCXX_DEFAULT_REAL_ROUNDING_MODE=RNDU;MPCXX_DEFAULT_IMAG_ROUNDING_MODE=RNDD;LC_ALL=de_DE.UTF-8;MAHOQC_TEST_HOSTILE_LOCALE=1"
    )
endforeach()

if(MAHOQC_ENABLE_MPFR)
    # A process has one precision; core-stored_bytes uses 256 bits.
    foreach(bits IN ITEMS 300 1024)
        add_test(NAME core-stored_bytes-${bits} COMMAND core_test_stored_bytes ${bits})
        set_tests_properties(core-stored_bytes-${bits} PROPERTIES LABELS "M0;core")
    endforeach()
endif()

mahoqc_isolate_directory_tests()
