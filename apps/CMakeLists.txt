# The executables, one per module that performs a calculation, each in its own
# directory apps/<module>/ with its sources and its tests. See apps/README.md
# and docs/design/runtime-model.md, "Executables".

# Every executable is built into <build>/<bindir>/, the layout of an installed
# tree, receives the relative data path configured at the top level, and is
# installed into <prefix>/<bindir>/ (docs/design/basis.md, "Data directory").
# Libraries outside MahoQC (MPLAPACK, BLAS) keep the path they were linked
# from in the installed executable.
function(mahoqc_add_executable_target target)
    set_target_properties(${target} PROPERTIES
        RUNTIME_OUTPUT_DIRECTORY ${MAHOQC_RUNTIME_OUTPUT_DIRECTORY}
        INSTALL_RPATH_USE_LINK_PATH TRUE)
    target_compile_definitions(${target} PRIVATE
        MAHOQC_RELATIVE_DATA_PATH="${MAHOQC_RELATIVE_DATA_PATH}")
    add_dependencies(${target} mahoqc_basis_data)
    install(TARGETS ${target} RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
    set_property(GLOBAL APPEND PROPERTY MAHOQC_EXECUTABLES ${target})
endfunction()

add_subdirectory(system)
add_subdirectory(integrals)
add_subdirectory(scf)
add_subdirectory(symmetry)
add_subdirectory(scf_gradient)
add_subdirectory(optimize)
add_subdirectory(frequencies)
add_subdirectory(mp2)
add_subdirectory(mp2_gradient)
add_subdirectory(ci)
add_subdirectory(cc)
add_subdirectory(cc_gradient)
add_subdirectory(fcidump)
# The data of the gausslet lines as bytes in the program (common/gausslet_line.hpp), for the
# two programs below. See docs/design/gausslet-executable.md.
file(GLOB gausslet_line_files CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/modules/gausslet/data/*-p*.json)
set(gausslet_line_source ${CMAKE_CURRENT_BINARY_DIR}/gausslet_line_data.cpp)
add_custom_command(OUTPUT ${gausslet_line_source}
    COMMAND ${CMAKE_COMMAND} -DMAHOQC_EMBED_OUTPUT=${gausslet_line_source}
            "-DMAHOQC_EMBED_FILES=${gausslet_line_files}" -P ${CMAKE_SOURCE_DIR}/cmake/MahoqcEmbedFiles.cmake
    DEPENDS ${gausslet_line_files} ${CMAKE_SOURCE_DIR}/cmake/MahoqcEmbedFiles.cmake
    VERBATIM)
add_library(mahoqc_gausslet_lines STATIC ${gausslet_line_source})
target_include_directories(mahoqc_gausslet_lines PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/common)
target_link_libraries(mahoqc_gausslet_lines PUBLIC mahoqc::gausslet mahoqc::io PRIVATE mahoqc_warnings)
add_subdirectory(gausslet_scf)
add_subdirectory(gausslet_mp2)
add_subdirectory(gausslet_cc)

# `--version` of every executable registered above; the test compares this list with the
# add_executable calls of the directories.
add_executable(test_version_line common/tests/version_line.cpp)
target_link_libraries(test_version_line PRIVATE mahoqc::io mahoqc_warnings)
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    get_property(mahoqc_executables GLOBAL PROPERTY MAHOQC_EXECUTABLES)
    list(TRANSFORM mahoqc_executables REPLACE "(.+)" "$<TARGET_FILE:\\1>" OUTPUT_VARIABLE mahoqc_executable_files)
    add_test(NAME executables-version COMMAND Python3::Interpreter
        ${CMAKE_CURRENT_SOURCE_DIR}/common/tests/test_version.py $<TARGET_FILE:test_version_line>
        ${CMAKE_CURRENT_SOURCE_DIR} ${mahoqc_executable_files})
    set_tests_properties(executables-version PROPERTIES LABELS "M9;apps")
endif()
# The symmetry of the SCF driver shared by the executables (common/scf_symmetry.hpp).
add_executable(test_scf_symmetry common/tests/test_scf_symmetry.cpp)
target_compile_definitions(test_scf_symmetry PRIVATE MAHOQC_RELATIVE_DATA_PATH="${MAHOQC_RELATIVE_DATA_PATH}")
target_link_libraries(test_scf_symmetry PRIVATE
    mahoqc::scf mahoqc::symmetry mahoqc::integrals mahoqc::basis mahoqc::system mahoqc::io
    mahoqc::linalg mahoqc::core mahoqc_warnings)
add_test(NAME scf-symmetry-handover COMMAND test_scf_symmetry)
set_tests_properties(scf-symmetry-handover PROPERTIES LABELS "M4;scf;symmetry;apps")
# The export of the Hamiltonian of gausslets (common/gausslet_data.hpp).
add_executable(test_gausslet_data common/tests/test_gausslet_data.cpp)
target_include_directories(test_gausslet_data PRIVATE ${CMAKE_SOURCE_DIR}/modules/gausslet/tests)
target_link_libraries(test_gausslet_data PRIVATE mahoqc_gausslet_lines mahoqc::gausslet_product
                                                 mahoqc::gausslet_scf mahoqc_warnings)
if(Python3_Interpreter_FOUND)
    # default, heavy (long with sanitizers) or long
    function(add_gausslet_data_test kind bits name)
        if(NOT MAHOQC_ENABLE_LONG_TESTS AND
           (kind STREQUAL long OR (kind STREQUAL heavy AND MAHOQC_ENABLE_SANITIZERS)))
            return()
        endif()
        set(name gausslet-export-${bits}-${name})
        list(POP_FRONT ARGN mode)
        add_test(NAME ${name} COMMAND Python3::Interpreter
            ${CMAKE_CURRENT_SOURCE_DIR}/common/tests/test_gausslet_data.py ${mode}
            $<TARGET_FILE:test_gausslet_data> ${bits} ${ARGN})
        set(labels G4 gausslet apps)
        if(kind STREQUAL long OR (kind STREQUAL heavy AND MAHOQC_ENABLE_SANITIZERS))
            list(APPEND labels long)
            set_tests_properties(${name} PROPERTIES TIMEOUT 1800)
        endif()
        set_tests_properties(${name} PROPERTIES LABELS "${labels}")
        if(MAHOQC_ENABLE_SANITIZERS) # complete stacks of every MPFR number take most of the time
            set_tests_properties(${name} PROPERTIES ENVIRONMENT ASAN_OPTIONS=malloc_context_size=1)
        endif()
    endfunction()
    foreach(bits 24 53)
        add_gausslet_data_test(default ${bits} line line)
        add_gausslet_data_test(default ${bits} one-body cases one-body far)
        add_gausslet_data_test(default ${bits} moves moves)
        add_gausslet_data_test(default ${bits} sites cases S3)
        add_gausslet_data_test(heavy ${bits} few-sites cases S5 S6 S7)
        add_gausslet_data_test(heavy ${bits} atom cases S1)
        add_gausslet_data_test(heavy ${bits} two-centers cases S2)
        add_gausslet_data_test(heavy ${bits} two-orbitals cases S4)
        add_gausslet_data_test(heavy ${bits} faults faults)
    endforeach()
    add_gausslet_data_test(default 53 stored stored)
    set(gausslet_wide)
    if(MAHOQC_ENABLE_BINARY128)
        list(APPEND gausslet_wide 113)
    endif()
    if(MAHOQC_ENABLE_MPFR)
        list(APPEND gausslet_wide 256)
    endif()
    foreach(bits IN LISTS gausslet_wide)
        add_gausslet_data_test(heavy ${bits} line line)
        add_gausslet_data_test(default ${bits} moves moves)
        add_gausslet_data_test(heavy ${bits} one-body cases one-body)
        if(bits EQUAL 113)
            add_gausslet_data_test(heavy ${bits} sites cases S3)
            add_gausslet_data_test(long ${bits} few-sites cases far S5 S6)
        else()
            add_gausslet_data_test(long ${bits} sites cases far S3 S5 S6)
        endif()
        add_gausslet_data_test(long ${bits} atom cases S1)
        add_gausslet_data_test(long ${bits} two-centers cases S2)
        add_gausslet_data_test(long ${bits} two-orbitals cases S4)
        add_gausslet_data_test(long ${bits} faults faults)
    endforeach()
endif()
# The gradient of second order for a converged determinant (common/mp2_gradient.hpp), with the
# comparisons and molecules of the tests of its modules.
add_executable(test_mp2_gradient common/tests/test_mp2_gradient.cpp)
target_include_directories(test_mp2_gradient PRIVATE
    ${CMAKE_SOURCE_DIR}/modules/scf_gradient/src ${CMAKE_SOURCE_DIR}/modules/scf_gradient/tests
    ${CMAKE_SOURCE_DIR}/modules/response_gradient/src ${CMAKE_SOURCE_DIR}/modules/response_gradient/tests
    ${CMAKE_SOURCE_DIR}/modules/posthf/src ${CMAKE_SOURCE_DIR}/modules/posthf/tests)
target_link_libraries(test_mp2_gradient PRIVATE
    mahoqc::posthf mahoqc::response_gradient mahoqc::scf_gradient mahoqc::io mahoqc_warnings)
# The test counts the calls of the eigensolver of binary64 and, in posthf, the conversions of a limit
# and the references of binary64, whose function has another name with Clang.
target_link_options(test_mp2_gradient PRIVATE
    "LINKER:--wrap=_ZN6mahoqc6posthf6detail12memory_bytesEl"
    "LINKER:--wrap=_ZN6mahoqc6posthf19make_spin_referenceIdEENS0_13SpinReferenceIT_EERKNS0_12Mp2ReferenceIS3_EEl"
    "LINKER:--wrap=_ZN6mahoqc6posthf19make_spin_referenceITkNS_10RealScalarEdEENS0_13SpinReferenceIT_EERKNS0_12Mp2ReferenceIS3_EEl"
    "LINKER:--wrap=_ZN6mahoqc6linalg15symmetric_eigenENS0_15BasicMatrixViewIdEENS0_15BasicVectorViewIdEE")
set(mp2_gradient_types binary)
if(MAHOQC_ENABLE_MPFR)
    list(APPEND mp2_gradient_types 256 512)
endif()
foreach(type IN LISTS mp2_gradient_types)
    set(modes frozen symmetry)
    if(type STREQUAL "512") # in parts, for the time with sanitizers
        list(APPEND modes limits:inputs limits:runs limits:empty)
    else()
        list(APPEND modes limits)
    endif()
    if(type STREQUAL "binary")
        list(APPEND modes molecules invariance)
    else()
        # Each reference apart, for the time with sanitizers.
        list(APPEND modes molecules:uhf)
        if(type STREQUAL "512") # and each core
            list(APPEND modes molecules:rhf:0 molecules:rhf:1 molecules:rohf:0 molecules:rohf:1)
        else()
            list(APPEND modes molecules:rhf molecules:rohf)
        endif()
    endif()
    if(type STREQUAL "512")
        list(APPEND modes invariance:rhf invariance:uhf invariance:rohf
             difference-water difference-oh difference-nh2)
    endif()
    foreach(mode IN LISTS modes)
        string(REPLACE ":" "-" name "mp2-gradient-${mode}-${type}")
        add_test(NAME ${name} COMMAND test_mp2_gradient ${mode} ${type})
        set_tests_properties(${name} PROPERTIES LABELS "M10;scf_gradient;apps")
    endforeach()
endforeach()
# The frozen and active sets along a path (common/mp2_path.hpp) against the independent verifier
# (docs/verification/mp2-gradients.md, "Part E").
add_executable(test_orbital_sets common/tests/test_orbital_sets.cpp)
# The energies and their scale on a path of ROHF with singles alone, from determinants by hand.
add_executable(test_mp2_path_energies common/tests/test_mp2_path_energies.cpp)
# The evaluator of scf_gradient with the function of second order. The test compiles the source of the
# evaluator itself, with a log of its calls (common/tests/mp2_path_evaluator.hpp).
add_executable(test_mp2_path common/tests/test_mp2_path.cpp)
foreach(target IN ITEMS test_orbital_sets test_mp2_path_energies test_mp2_path)
    target_include_directories(${target} PRIVATE
        ${CMAKE_SOURCE_DIR}/modules/scf_gradient/src ${CMAKE_SOURCE_DIR}/modules/scf_gradient/tests
        ${CMAKE_SOURCE_DIR}/modules/response_gradient/src ${CMAKE_SOURCE_DIR}/modules/response_gradient/tests
        ${CMAKE_SOURCE_DIR}/modules/posthf/src ${CMAKE_SOURCE_DIR}/modules/posthf/tests)
    target_link_libraries(${target} PRIVATE
        mahoqc::posthf mahoqc::response_gradient mahoqc::scf_gradient mahoqc::io mahoqc_warnings)
endforeach()
foreach(type IN LISTS mp2_gradient_types)
    set(fixture ${CMAKE_SOURCE_DIR}/modules/scf_gradient/tests/data/orbital-sets.json)
    add_test(NAME mp2-path-sets-${type} COMMAND test_orbital_sets ${fixture} ${type})
    add_test(NAME mp2-path-energies-${type} COMMAND test_mp2_path_energies ${fixture} ${type})
    # In parts, for the time with sanitizers. Optimizations and Hessians of three nuclei take minutes
    # with MPFR and run in the binary types.
    set(parts)
    if(type STREQUAL "binary")
        set(parts points:RHF points:UHF points:ROHF limiting exchange:RHF exchange:UHF exchange:ROHF exchange:drivers
            exchange:proton swapped one-sided refused store failures symmetry observed optimization hessian:RHF
            hessian:UHF hessian:ROHF hessian:symmetric)
    elseif(type STREQUAL "256")
        set(parts points:RHF:0 points:RHF:1 points:RHF:2 points:RHF:3 points:RHF:5 points:UHF:0 points:UHF:1
            points:ROHF:NH2:0 points:ROHF:NH2:1 points:ROHF:H4 points:ROHF:LiH+ limiting exchange:RHF:1 exchange:RHF:2
            exchange:UHF exchange:ROHF exchange:drivers exchange:proton swapped:RHF swapped:UHF swapped:ROHF one-sided:RHF one-sided:UHF
            one-sided:ROHF refused:RHF refused:UHF refused:ROHF:LiH+ store:records store:observations store:noise
            failures:steps failures:order failures:outside failures:optimizer failures:hessian symmetry:RHF symmetry:ROHF
            symmetry:memory:RHF symmetry:memory:UHF symmetry:memory:ROHF observed:final observed:refused observed:hessian optimization:RHF hessian:RHF)
    endif()
    set(names sets energies)
    # The turns that the test of the energies supplies, against fractions.
    if(Python3_Interpreter_FOUND)
        add_test(NAME mp2-path-turns-${type} COMMAND Python3::Interpreter
            ${CMAKE_CURRENT_SOURCE_DIR}/common/tests/test_path_turns.py $<TARGET_FILE:test_mp2_path_energies>
            ${fixture} ${type})
        list(APPEND names turns)
    endif()
    foreach(part IN LISTS parts)
        string(TOLOWER "${part}" name)
        string(REPLACE ":" "-" name "${name}")
        string(REPLACE "+" "" name "${name}")
        add_test(NAME mp2-path-${name}-${type} COMMAND test_mp2_path ${part} ${type})
        list(APPEND names ${name})
    endforeach()
    foreach(name IN LISTS names)
        set_tests_properties(mp2-path-${name}-${type} PROPERTIES LABELS "M10;scf_gradient;apps")
    endforeach()
endforeach()
# mahoqc-optimize and mahoqc-frequencies with MP2 as programs, in parts for the time with sanitizers
# (docs/verification/mp2-gradients.md, "Part E, step 2").
if(Python3_Interpreter_FOUND)
    set(modes keys keys:texts keys:types keys:values keys:refused:0 keys:refused:1 keys:foreign none
        first:rhf:0 first:rhf:1 first:uhf:0 first:uhf:1 first:rohf:0 first:rohf:1
        log:rhf:0 log:rhf:1 log:uhf:0 log:uhf:1 log:rohf:0 log:rohf:1 special replay errors errors:input errors:later errors:ends
        observed:rhf observed:uhf observed:rohf noise memory harness:rhf harness:uhf harness:rohf)
    set(types binary32)
    if(MAHOQC_ENABLE_BINARY128)
        list(APPEND types binary128)
    endif()
    if(MAHOQC_ENABLE_MPFR)
        list(APPEND types mpfr)
        list(APPEND modes replay:mpfr:rhf replay:mpfr:uhf replay:mpfr:rohf hostile:mpfr:rohf)
    endif()
    foreach(type IN LISTS types)
        list(APPEND modes types:${type}:rhf types:${type}:uhf types:${type}:rohf)
    endforeach()
    list(APPEND modes hostile:binary64)
    # STO-3G: seconds in an optimized build, minutes with sanitizers.
    if(CMAKE_BUILD_TYPE MATCHES "^(Release|RelWithDebInfo)$" AND NOT MAHOQC_ENABLE_SANITIZERS)
        set(runs runs:rhf:0 runs:rhf:1 runs:uhf:0 runs:uhf:1 runs:rohf:0 runs:rohf:1 runs:oh:0 runs:oh:1)
    else()
        set(runs)
    endif()
    foreach(program IN ITEMS optimize frequencies)
        set(own ${modes})
        if(program STREQUAL "optimize")
            list(APPEND own final ${runs})
        endif()
        foreach(mode IN LISTS own)
            string(REPLACE ":" "-" name "mp2-${program}-executable-${mode}")
            add_test(NAME ${name} COMMAND Python3::Interpreter
                ${CMAKE_CURRENT_SOURCE_DIR}/common/tests/test_path_programs.py ${program}
                $<TARGET_FILE:mahoqc-${program}> $<TARGET_FILE:test_${program}_faults> ${mode}
                ${MAHOQC_ENABLE_BINARY128} ${MAHOQC_ENABLE_MPFR})
            set_tests_properties(${name} PROPERTIES LABELS "M10;posthf;scf_gradient;apps")
            if(mode MATCHES "^hostile")
                set_tests_properties(${name} PROPERTIES SKIP_RETURN_CODE 77 ENVIRONMENT
                    "GMPXX_DEFAULT_MPF_PRECISION_BITS=64;MPFRXX_DEFAULT_PRECISION_BITS=64;MPFRXX_DEFAULT_EMIN=-1000;MPFRXX_DEFAULT_EMAX=1000;MPFRXX_DEFAULT_ROUNDING_MODE=RNDU;MPCXX_DEFAULT_PRECISION_BITS=64;MPCXX_DEFAULT_REAL_PRECISION_BITS=64;MPCXX_DEFAULT_IMAG_PRECISION_BITS=80;MPCXX_DEFAULT_ROUNDING_MODE=RNDZ;MPCXX_DEFAULT_REAL_ROUNDING_MODE=RNDU;MPCXX_DEFAULT_IMAG_ROUNDING_MODE=RNDD;LC_ALL=de_DE.UTF-8")
            endif()
        endforeach()
    endforeach()
endif()
# The term of the amplitudes in nearly dependent bases, binary64 against a wide type.
if(MAHOQC_ENABLE_BINARY128 OR MAHOQC_ENABLE_MPFR)
    add_executable(test_mp2_near_dependence common/tests/test_mp2_near_dependence.cpp)
    target_include_directories(test_mp2_near_dependence PRIVATE
        ${CMAKE_SOURCE_DIR}/modules/scf_gradient/src ${CMAKE_SOURCE_DIR}/modules/scf_gradient/tests
        ${CMAKE_SOURCE_DIR}/modules/response_gradient/src ${CMAKE_SOURCE_DIR}/modules/response_gradient/tests
        ${CMAKE_SOURCE_DIR}/modules/posthf/src ${CMAKE_SOURCE_DIR}/modules/posthf/tests)
    target_link_libraries(test_mp2_near_dependence PRIVATE
        mahoqc::posthf mahoqc::response_gradient mahoqc::scf_gradient mahoqc::io mahoqc_warnings)
    foreach(method IN ITEMS rhf uhf rohf)
        add_test(NAME mp2-gradient-dependent-${method} COMMAND test_mp2_near_dependence ${method})
        set_tests_properties(mp2-gradient-dependent-${method} PROPERTIES LABELS "M10;posthf;scf_gradient;apps")
    endforeach()
endif()
# The density matrices of order one and two against derivatives of the energy with respect to
# operators, with 512 bits (docs/verification/mp2-gradients.md, "Two-electron operator").
if(MAHOQC_ENABLE_MPFR)
    add_executable(test_mp2_density_operators common/tests/test_mp2_density_operators.cpp)
    target_include_directories(test_mp2_density_operators PRIVATE
        ${CMAKE_SOURCE_DIR}/modules/scf_gradient/src ${CMAKE_SOURCE_DIR}/modules/scf_gradient/tests
        ${CMAKE_SOURCE_DIR}/modules/response_gradient/src ${CMAKE_SOURCE_DIR}/modules/response_gradient/tests
        ${CMAKE_SOURCE_DIR}/modules/posthf/src ${CMAKE_SOURCE_DIR}/modules/posthf/tests)
    target_link_libraries(test_mp2_density_operators PRIVATE
        mahoqc::posthf mahoqc::response_gradient mahoqc::scf_gradient mahoqc::io mahoqc_warnings)
    # Those of NH2 with UHF, two SCF calculations for each point, take more than 30 s with sanitizers.
    foreach(kind IN ITEMS one two)
        foreach(case IN ITEMS water nh2-rohf h4-uhf h4-rohf nh2-uhf)
            set(labels "M10;posthf;apps")
            if(case STREQUAL "nh2-uhf")
                if(NOT MAHOQC_ENABLE_LONG_TESTS)
                    continue()
                endif()
                list(APPEND labels long)
            endif()
            set(name mp2-density-operator-${kind}-${case})
            add_test(NAME ${name} COMMAND test_mp2_density_operators ${kind} ${case})
            set_tests_properties(${name} PROPERTIES LABELS "${labels}")
        endforeach()
    endforeach()
endif()
# The same gradient against differences of energies with 512 bits, on the molecules of the plan
# (docs/verification/mp2-gradients.md, "Energy differences"). Each case is a test of its own, that of
# a larger molecule one for each displaced nucleus, so that they can run side by side.
if(MAHOQC_ENABLE_MPFR)
    add_executable(test_mp2_gradient_slopes common/tests/test_mp2_gradient_slopes.cpp)
    # Prints the numbers of the calibrations of part C, for tools/reference/gradient-calibration.py.
    add_executable(measure_mp2_gradient EXCLUDE_FROM_ALL common/tests/measure_mp2_gradient.cpp)
    foreach(target IN ITEMS test_mp2_gradient_slopes measure_mp2_gradient)
        add_dependencies(${target} mahoqc_basis_data)
        target_include_directories(${target} PRIVATE
            ${CMAKE_SOURCE_DIR}/modules/scf_gradient/src ${CMAKE_SOURCE_DIR}/modules/scf_gradient/tests
            ${CMAKE_SOURCE_DIR}/modules/response_gradient/src ${CMAKE_SOURCE_DIR}/modules/response_gradient/tests
            ${CMAKE_SOURCE_DIR}/modules/posthf/src ${CMAKE_SOURCE_DIR}/modules/posthf/tests)
        target_link_libraries(${target} PRIVATE
            mahoqc::posthf mahoqc::response_gradient mahoqc::scf_gradient mahoqc::io mahoqc_warnings)
    endforeach()
    set(slopes_data ${CMAKE_BINARY_DIR}/${MAHOQC_BASIS_DATA_INSTALL_DIRECTORY})
    # MODE CASE, below 30 s with sanitizers.
    foreach(case IN ITEMS "pairs closed" "pairs water" "pairs nh2" "slopes he")
        separate_arguments(arguments UNIX_COMMAND "${case}")
        string(REPLACE " " "-" name "mp2-gradient-${case}")
        add_test(NAME ${name} COMMAND test_mp2_gradient_slopes ${slopes_data} ${arguments})
        set_tests_properties(${name} PROPERTIES LABELS "M10;scf_gradient;apps")
    endforeach()
    set(cases)
    foreach(case IN ITEMS h4 h4-cation-uhf h4-cation-rohf li-uhf li-rohf)
        list(APPEND cases "slopes ${case}")
    endforeach()
    foreach(case IN ITEMS oh-uhf o2-rohf water-cartesian water-spherical)
        list(APPEND cases "slopes:0 ${case}" "slopes:1 ${case}")
    endforeach()
    # nh2-uhf-2a1 is a higher state, a saddle point of UHF; that of ROHF is run by hand.
    foreach(case IN ITEMS water nh2-uhf nh2-rohf nh2-uhf-2a1 ch2-rohf)
        list(APPEND cases "slopes:0 ${case}" "slopes:1 ${case}" "slopes:2 ${case}")
    endforeach()
    list(APPEND cases "slopes:0 ammonia" "slopes:1 ammonia" "slopes:2 ammonia" "slopes:3 ammonia"
         "charge water" "charge oh-uhf" "charge nh2-rohf"
         "separated h2-he" "separated h2-h-uhf" "separated h2-h-rohf"
         "singular oh-uhf" "singular oh-rohf" "singular ch-rohf")
    # Whether these lists hold every component of the table once.
    string(REPLACE ";" "," listed "${cases};slopes he")
    add_test(NAME mp2-gradient-cases COMMAND test_mp2_gradient_slopes ${slopes_data} cases "${listed}")
    set_tests_properties(mp2-gradient-cases PROPERTIES LABELS "M10;scf_gradient;apps")
    if(MAHOQC_ENABLE_LONG_TESTS)
        foreach(case IN LISTS cases)
            separate_arguments(arguments UNIX_COMMAND "${case}")
            # The number of the nucleus last: mp2-gradient-slopes-water-0.
            string(REGEX REPLACE "^slopes:([0-9]) (.+)$" "slopes \\2 \\1" name "${case}")
            string(REPLACE " " "-" name "mp2-gradient-${name}")
            add_test(NAME ${name} COMMAND test_mp2_gradient_slopes ${slopes_data} ${arguments})
            set_tests_properties(${name} PROPERTIES LABELS "M10;scf_gradient;apps;long" TIMEOUT 3600)
        endforeach()
    endif()
    # Hessian and optimized geometry of the programs against energies of mahoqc-mp2 with 512 bits
    # (docs/verification/mp2-gradients.md, "Second differences" and "Bond lengths"): MODE CASE.
    set(checks "hessian h2-short" "slope h2")
    if(MAHOQC_ENABLE_LONG_TESTS)
        list(APPEND checks "hessian h2" "hessian oh" "hessian nh2" "slope oh" "optimized water" "optimized nh2"
             "optimized oh" "stencil acetylene")
    endif()
    if(NOT Python3_Interpreter_FOUND)
        set(checks "")
    endif()
    foreach(case IN LISTS checks)
        separate_arguments(arguments UNIX_COMMAND "${case}")
        string(REPLACE " " "-" name "mp2-path-checks-${case}")
        set(jobs 3)
        set(labels "M10;posthf;scf_gradient;apps")
        if(NOT case MATCHES "h2-short|slope h2")
            set(jobs 4)
            list(APPEND labels long)
        endif()
        if(case MATCHES "^(optimized|stencil) ") # one program after the other
            set(jobs 1)
        endif()
        add_test(NAME ${name} COMMAND Python3::Interpreter
            ${CMAKE_SOURCE_DIR}/tools/reference/mp2-path-checks.py $<TARGET_FILE_DIR:mahoqc-mp2> - ${arguments} --jobs ${jobs})
        set_tests_properties(${name} PROPERTIES LABELS "${labels}" PROCESSORS ${jobs} TIMEOUT 3600)
    endforeach()
endif()
# The gradient of CCSD and CCSD(T) for a converged determinant (common/cc_gradient.hpp):
# docs/verification/cc-gradients.md, "Part D". The differences of energies in every run use
# binary128, those with 512 bits are long, a test for each component.
set(cc_gradient_data ${CMAKE_BINARY_DIR}/${MAHOQC_BASIS_DATA_INSTALL_DIRECTORY})
set(cc_gradient_targets test_cc_gradient test_cc_density_derivatives)
add_executable(test_cc_gradient common/tests/test_cc_gradient.cpp)
# The relaxed matrices of orders one and two as derivatives of the energy, in binary128
# (docs/verification/cc-gradients.md, "Part E"), and the contract of cc_order_two in binary64.
add_executable(test_cc_density_derivatives common/tests/test_cc_density_derivatives.cpp)
if(MAHOQC_ENABLE_MPFR)
    add_executable(test_cc_gradient_slopes common/tests/test_cc_gradient_slopes.cpp)
    list(APPEND cc_gradient_targets test_cc_gradient_slopes)
endif()
if(MAHOQC_ENABLE_MPFR AND MAHOQC_ENABLE_BINARY128)
    # Prints the numbers of the calibrations of part D.
    add_executable(measure_cc_gradient EXCLUDE_FROM_ALL common/tests/measure_cc_gradient.cpp)
    list(APPEND cc_gradient_targets measure_cc_gradient)
endif()
foreach(target IN LISTS cc_gradient_targets)
    add_dependencies(${target} mahoqc_basis_data)
    target_include_directories(${target} PRIVATE
        ${CMAKE_SOURCE_DIR}/modules/scf_gradient/src ${CMAKE_SOURCE_DIR}/modules/scf_gradient/tests
        ${CMAKE_SOURCE_DIR}/modules/response_gradient/src ${CMAKE_SOURCE_DIR}/modules/response_gradient/tests
        ${CMAKE_SOURCE_DIR}/modules/posthf/src ${CMAKE_SOURCE_DIR}/modules/posthf/tests)
    target_link_libraries(${target} PRIVATE
        mahoqc::cc mahoqc::posthf mahoqc::response_gradient mahoqc::scf_gradient mahoqc::io mahoqc_warnings)
endforeach()
set(modes cases)
if(MAHOQC_ENABLE_BINARY128)
    list(APPEND modes h4:rhf h4:uhf h4:rohf dropped references corrected)
endif()
if(MAHOQC_ENABLE_MPFR)
    list(APPEND modes returned:rhf returned:uhf returned:rohf)
endif()
foreach(mode IN LISTS modes)
    string(REPLACE ":" "-" name "cc-gradient-${mode}")
    if(mode STREQUAL "corrected")
        set(name cc-gradient-corrected-energy)
    endif()
    add_test(NAME ${name} COMMAND test_cc_gradient ${cc_gradient_data} ${mode})
    set_tests_properties(${name} PROPERTIES LABELS "M11;cc;scf_gradient;apps")
endforeach()
set(modes contract)
if(MAHOQC_ENABLE_BINARY128)
    list(APPEND modes rhf uhf rohf)
endif()
foreach(mode IN LISTS modes)
    add_test(NAME cc-density-derivatives-${mode}
        COMMAND test_cc_density_derivatives ${cc_gradient_data} ${mode})
    set_tests_properties(cc-density-derivatives-${mode} PROPERTIES LABELS "M11;cc;scf_gradient;apps")
endforeach()
if(MAHOQC_ENABLE_MPFR AND MAHOQC_ENABLE_LONG_TESTS)
    foreach(system IN ITEMS water water-core nh2-uhf nh2-uhf-core nh2-rohf nh2-rohf-core)
        foreach(component IN ITEMS 0x 1z 2y)
            set(name cc-gradient-slopes-${system}-${component})
            add_test(NAME ${name} COMMAND test_cc_gradient_slopes ${cc_gradient_data} ${system} ${component})
            set_tests_properties(${name} PROPERTIES LABELS "M11;cc;scf_gradient;apps;long" TIMEOUT 3600)
        endforeach()
    endforeach()
endif()
# mahoqc-optimize and mahoqc-frequencies with CCSD and CCSD(T) as programs, in parts for the time with
# sanitizers (docs/verification/cc-gradients.md, "Part F").
if(Python3_Interpreter_FOUND)
    set(modes keys first:rhf first:uhf first:rohf log:rhf log:uhf log:rohf special replay errors:first errors:later
        observed floors memory harness types:binary32:rhf types:binary32:uhf types:binary32:rohf)
    foreach(type IN ITEMS binary128 mpfr)
        string(TOUPPER ${type} option)
        if(MAHOQC_ENABLE_${option})
            list(APPEND modes types:${type}:rhf types:${type}:uhf types:${type}:rohf)
        endif()
    endforeach()
    foreach(program IN ITEMS optimize frequencies)
        foreach(mode IN LISTS modes)
            string(REPLACE ":" "-" name "cc-${program}-executable-${mode}")
            add_test(NAME ${name} COMMAND Python3::Interpreter
                ${CMAKE_CURRENT_SOURCE_DIR}/common/tests/test_cc_path_programs.py ${program}
                $<TARGET_FILE:mahoqc-${program}> $<TARGET_FILE:test_${program}_faults> ${mode}
                ${MAHOQC_ENABLE_BINARY128} ${MAHOQC_ENABLE_MPFR})
            set_tests_properties(${name} PROPERTIES LABELS "M11;cc;scf_gradient;apps")
        endforeach()
    endforeach()
    # The bond lengths of F2 with CCSD and CCSD(T), cc-pVDZ, binary64, against printed ones
    # (docs/verification/cc-gradients.md, "Published values"): half a minute in an optimized build, eight
    # minutes with sanitizers.
    if(MAHOQC_ENABLE_LONG_TESTS AND CMAKE_BUILD_TYPE MATCHES "^(Release|RelWithDebInfo)$" AND NOT MAHOQC_ENABLE_SANITIZERS)
        add_test(NAME cc-published-values-f2 COMMAND Python3::Interpreter
            ${CMAKE_SOURCE_DIR}/tools/reference/cc-published-values.py $<TARGET_FILE_DIR:mahoqc-optimize> - f2 --jobs 2)
        set_tests_properties(cc-published-values-f2 PROPERTIES LABELS "M11;cc;scf_gradient;apps;long" PROCESSORS 2 TIMEOUT 3600)
    endif()
    if(MAHOQC_ENABLE_MPFR)
        # MODE CASE: energies and gradients along a line, seconds in an optimized build and minutes with
        # sanitizers; one row of a Hessian against second differences of energies.
        set(checks)
        if(CMAKE_BUILD_TYPE MATCHES "^(Release|RelWithDebInfo)$" AND NOT MAHOQC_ENABLE_SANITIZERS)
            list(APPEND checks "line water")
        endif()
        if(MAHOQC_ENABLE_LONG_TESTS)
            list(APPEND checks "hessian nh2")
        endif()
        foreach(case IN LISTS checks)
            separate_arguments(arguments UNIX_COMMAND "${case}")
            string(REPLACE " " "-" name "cc-path-checks-${case}")
            set(labels "M11;cc;scf_gradient;apps")
            if(case MATCHES "^hessian")
                list(APPEND labels long)
            endif()
            add_test(NAME ${name} COMMAND Python3::Interpreter
                ${CMAKE_SOURCE_DIR}/tools/reference/cc-path-checks.py $<TARGET_FILE_DIR:mahoqc-cc> - ${arguments} --jobs 4)
            set_tests_properties(${name} PROPERTIES LABELS "${labels}" PROCESSORS 4 TIMEOUT 3600)
        endforeach()
    endif()
endif()
mahoqc_isolate_directory_tests()
