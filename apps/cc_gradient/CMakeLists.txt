# mahoqc-cc-gradient (M11 part E): the SCF, CCSD or CCSD(T), the gradient and the density matrices.
# See docs/design/cc-gradients.md.
add_executable(mahoqc-cc-gradient main.cpp)
target_link_libraries(mahoqc-cc-gradient PRIVATE
    mahoqc::cc mahoqc::posthf mahoqc::response_gradient mahoqc::scf_gradient mahoqc::rdm mahoqc::scf
    mahoqc::symmetry mahoqc::integrals mahoqc::basis mahoqc::system mahoqc::io mahoqc::linalg mahoqc::core
    mahoqc_warnings)
mahoqc_add_executable_target(mahoqc-cc-gradient)

# The program with failing I/O calls, checks that do not pass and planted observations; never installed.
add_executable(test_cc_gradient_faults tests/test_faults.cpp)
target_link_libraries(test_cc_gradient_faults PRIVATE $<TARGET_PROPERTY:mahoqc-cc-gradient,LINK_LIBRARIES>)
target_link_options(test_cc_gradient_faults PRIVATE
    LINKER:--wrap=write LINKER:--wrap=close LINKER:--wrap=rename)
target_compile_definitions(test_cc_gradient_faults PRIVATE
    MAHOQC_RELATIVE_DATA_PATH="${MAHOQC_RELATIVE_DATA_PATH}")

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    # One test for each mode; those that take long with sanitizers are in parts.
    set(modes keys limits output:rhf output:uhf output:rohf special types files names publication replay hostile errors
        response memory harness m9:cc-h2 m9:cc-li m9:cc-n-rohf m9:cc-nh2:all m9:cc-nh2:core)
    # The larger inputs of M9: seconds in an optimized build, up to minutes with sanitizers.
    if(CMAKE_BUILD_TYPE MATCHES "^(Release|RelWithDebInfo)$" AND NOT MAHOQC_ENABLE_SANITIZERS)
        list(APPEND modes m9:cc-ch2 m9:cc-n2 m9:cc-o2 m9:cc-acetylene m9:cc-water-r m9:cc-water-2r)
    endif()
    if(CMAKE_BUILD_TYPE MATCHES "^(Release|RelWithDebInfo)$" OR NOT MAHOQC_ENABLE_MPFR)
        list(APPEND modes m9:cc-lih) # with MPFR 44 s with sanitizers
    endif()
    foreach(type IN ITEMS binary128 mpfr)
        string(TOUPPER ${type} option)
        if(MAHOQC_ENABLE_${option})
            list(APPEND modes files:${type} types:${type}:rhf types:${type}:uhf types:${type}:rohf)
        endif()
    endforeach()
    if(MAHOQC_ENABLE_BINARY128)
        list(APPEND modes replay:binary128)
    endif()
    if(MAHOQC_ENABLE_MPFR)
        foreach(method IN ITEMS rhf uhf rohf)
            list(APPEND modes replay:mpfr:${method} types-limits:mpfr:${method})
        endforeach()
    endif()
    foreach(mode IN LISTS modes)
        string(REPLACE ":" "-" name "cc-gradient-executable-${mode}")
        string(REPLACE "m9-cc-" "m9-" name "${name}")
        add_test(NAME ${name} COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_cc_gradient.py
            $<TARGET_FILE:mahoqc-cc-gradient> $<TARGET_FILE:test_cc_gradient_faults> ${mode}
            ${MAHOQC_ENABLE_BINARY128} ${MAHOQC_ENABLE_MPFR})
        set_tests_properties(${name} PROPERTIES LABELS "M11;cc;scf_gradient;apps")
        if(mode MATCHES "^hostile")
            set_tests_properties(${name} PROPERTIES SKIP_RETURN_CODE 77 ENVIRONMENT
                "GMPXX_DEFAULT_MPF_PRECISION_BITS=64;MPFRXX_DEFAULT_PRECISION_BITS=64;MPFRXX_DEFAULT_EMIN=-1000;MPFRXX_DEFAULT_EMAX=1000;MPFRXX_DEFAULT_ROUNDING_MODE=RNDU;MPCXX_DEFAULT_PRECISION_BITS=64;MPCXX_DEFAULT_REAL_PRECISION_BITS=64;MPCXX_DEFAULT_IMAG_PRECISION_BITS=80;MPCXX_DEFAULT_ROUNDING_MODE=RNDZ;MPCXX_DEFAULT_REAL_ROUNDING_MODE=RNDU;MPCXX_DEFAULT_IMAG_ROUNDING_MODE=RNDD;LC_ALL=de_DE.UTF-8")
        endif()
    endforeach()
endif()
mahoqc_isolate_directory_tests()
