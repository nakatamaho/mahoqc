# mahoqc-mp2-gradient (M10 part D): the SCF, the second-order energy, its gradient and its density
# matrices. See docs/design/mp2-gradients.md.
add_executable(mahoqc-mp2-gradient main.cpp)
target_link_libraries(mahoqc-mp2-gradient PRIVATE
    mahoqc::posthf mahoqc::response_gradient mahoqc::scf_gradient mahoqc::rdm mahoqc::scf mahoqc::symmetry
    mahoqc::integrals mahoqc::basis mahoqc::system mahoqc::io mahoqc::linalg mahoqc::core mahoqc_warnings)
mahoqc_add_executable_target(mahoqc-mp2-gradient)

# The program with failing I/O calls, checks that do not pass and planted observations; never installed.
add_executable(test_mp2_gradient_faults tests/test_faults.cpp)
target_link_libraries(test_mp2_gradient_faults PRIVATE $<TARGET_PROPERTY:mahoqc-mp2-gradient,LINK_LIBRARIES>)
target_link_options(test_mp2_gradient_faults PRIVATE
    LINKER:--wrap=write LINKER:--wrap=close LINKER:--wrap=rename)
target_compile_definitions(test_mp2_gradient_faults PRIVATE
    MAHOQC_RELATIVE_DATA_PATH="${MAHOQC_RELATIVE_DATA_PATH}")

find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    # One test for each mode; those that take long with sanitizers are in parts.
    set(modes keys keys:others output:rhf output:uhf output:rohf special types types:loose files names publication
        replay hostile errors errors:planted errors:range covariance:uhf covariance:rohf response memory:rhf memory:rohf memory:one
        memory:energy memory:densities memory:contraction harness)
    # 3 s in an optimized build, 40 s in another one and three minutes with sanitizers.
    if(CMAKE_BUILD_TYPE MATCHES "^(Release|RelWithDebInfo)$" AND NOT MAHOQC_ENABLE_SANITIZERS)
        list(APPEND modes covariance:6-31g:uhf covariance:6-31g:rohf)
    endif()
    foreach(type IN ITEMS binary128 mpfr)
        string(TOUPPER ${type} option)
        if(MAHOQC_ENABLE_${option})
            list(APPEND modes files:${type} replay:${type} hostile:${type}:rhf hostile:${type}:uhf hostile:${type}:rohf
                 types:${type}:rhf types:${type}:uhf types:${type}:rohf)
            if(type STREQUAL "mpfr") # UHF apart from the others, for the time
                list(APPEND modes replay:mpfr:uhf)
            endif()
        endif()
    endforeach()
    foreach(mode IN LISTS modes)
        string(REPLACE ":" "-" name "mp2-gradient-executable-${mode}")
        add_test(NAME ${name} COMMAND Python3::Interpreter ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_mp2_gradient.py
            $<TARGET_FILE:mahoqc-mp2-gradient> $<TARGET_FILE:test_mp2_gradient_faults> ${mode}
            ${MAHOQC_ENABLE_BINARY128} ${MAHOQC_ENABLE_MPFR})
        set_tests_properties(${name} PROPERTIES LABELS "M10;posthf;scf_gradient;apps")
        if(mode MATCHES "^hostile")
            set_tests_properties(${name} PROPERTIES SKIP_RETURN_CODE 77 ENVIRONMENT
                "GMPXX_DEFAULT_MPF_PRECISION_BITS=64;MPFRXX_DEFAULT_PRECISION_BITS=64;MPFRXX_DEFAULT_EMIN=-1000;MPFRXX_DEFAULT_EMAX=1000;MPFRXX_DEFAULT_ROUNDING_MODE=RNDU;MPCXX_DEFAULT_PRECISION_BITS=64;MPCXX_DEFAULT_REAL_PRECISION_BITS=64;MPCXX_DEFAULT_IMAG_PRECISION_BITS=80;MPCXX_DEFAULT_ROUNDING_MODE=RNDZ;MPCXX_DEFAULT_REAL_ROUNDING_MODE=RNDU;MPCXX_DEFAULT_IMAG_ROUNDING_MODE=RNDD;LC_ALL=de_DE.UTF-8")
        endif()
    endforeach()
endif()
mahoqc_isolate_directory_tests()
