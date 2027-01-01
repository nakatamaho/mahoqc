cmake_minimum_required(VERSION 3.25)

# Set before project(), which would enter -O3. A value given by the user stays.
set(CMAKE_CXX_FLAGS_RELEASE "-O2 -DNDEBUG" CACHE STRING "Flags of the C++ compiler in Release builds")

project(
    MahoQC
    DESCRIPTION "Equation-first, source-independent quantum chemistry program"
    LANGUAGES CXX
)

# The milestone of the source tree: mNNN-dev in development, mNNN once closed.
# The version text is the UTC date of the commit followed by this text
# (docs/design/input-output-schema.md, "Version text"). The closing commit of a
# milestone changes this one line; it is stated nowhere else.
set(MAHOQC_MILESTONE m011-dev)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# The compilation database is an input of tools/check-compile-flags.py.
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Floating-point contraction is disabled for every target. A fused multiply-add
# occurs only where the code requests one. See docs/design/scalar-types.md.
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-ffp-contract=off)
else()
    message(FATAL_ERROR "No rule to disable floating-point contraction for ${CMAKE_CXX_COMPILER_ID}")
endif()

option(MAHOQC_ENABLE_SANITIZERS "Build with AddressSanitizer and UndefinedBehaviorSanitizer" OFF)
if(MAHOQC_ENABLE_SANITIZERS)
    # Without -fno-sanitize-recover an undefined-behaviour report does not fail a test.
    add_compile_options(-fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer)
    add_link_options(-fsanitize=address,undefined)
    # Sanitizer builds check element indices whatever the build type; see
    # docs/design/linear-algebra.md, "Access".
    add_compile_definitions(MAHOQC_SANITIZERS)
endif()

# No build runs without optimization unless it is asked for: with sanitizers the tests take 0.6 of the
# time at -O1, with the same reports. Set -O0 only to search for an error in a debugger.
set(MAHOQC_DEBUG_OPTIMIZATION "-O1" CACHE STRING "Optimization of a build of type Debug or of no type")
if(NOT CMAKE_BUILD_TYPE OR CMAKE_BUILD_TYPE STREQUAL "Debug")
    add_compile_options(${MAHOQC_DEBUG_OPTIMIZATION})
endif()

enable_testing()

# Every test is isolated from MAHOQC_BASIS_DATA_DIR of the environment
# (cmake/MahoqcTestEnvironment.cmake); each CMakeLists.txt that adds tests
# calls mahoqc_isolate_directory_tests() at its end.
include(${CMAKE_SOURCE_DIR}/cmake/MahoqcTestEnvironment.cmake)

# The build tree has the layout of an installed tree: the executables in
# <build>/<bindir>/ and the basis-set data in <build>/<datadir>/mahoqc/basis/bse/,
# so that one rule finds the data from the executable in both
# (docs/design/basis.md, "Data directory" and "Finding the data directory").
# The relative data path is computed once here from the install directories,
# which must be relative and without "..", and the MahoQC libraries must be
# static (cmake/MahoqcInstallDirs.cmake).
include(GNUInstallDirs)
include(${CMAKE_SOURCE_DIR}/cmake/MahoqcInstallDirs.cmake)
mahoqc_relative_data_path("${CMAKE_INSTALL_BINDIR}" "${CMAKE_INSTALL_DATADIR}"
                          "${BUILD_SHARED_LIBS}" MAHOQC_RELATIVE_DATA_PATH)
set(MAHOQC_BASIS_DATA_SOURCE_DIRECTORY ${CMAKE_SOURCE_DIR}/modules/basis/data/bse)
set(MAHOQC_BASIS_DATA_INSTALL_DIRECTORY ${CMAKE_INSTALL_DATADIR}/mahoqc/basis/bse)
set(MAHOQC_BASIS_DATA_BUILD_DIRECTORY ${CMAKE_BINARY_DIR}/${MAHOQC_BASIS_DATA_INSTALL_DIRECTORY})
set(MAHOQC_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/${CMAKE_INSTALL_BINDIR})

# Long checks (docs/verification/README.md, "Test run time"): tests that take
# minutes to most of an hour, and 46 selected M10 tests with 256 bits, labelled
# `long`, are registered only when this option is ON, so that a plain `ctest`
# stays fast. The former are run before pushes and at milestone checkpoints, the
# 46 weekly and at milestone closure, with `ctest -L long` in a build configured
# with -DMAHOQC_ENABLE_LONG_TESTS=ON. The two scheduled CI jobs run those of the
# default types and those of M10 with MPFR, not the others of the wide types.
option(MAHOQC_ENABLE_LONG_TESTS "Register the long checks (CTest label long)" OFF)

# Scalar types. binary32 and binary64 are always built; the other two need
# MPLAPACK. See docs/design/scalar-types.md and docs/design/architecture.md.
option(MAHOQC_ENABLE_BINARY128 "Build the binary128 scalar type (GCC only)" OFF)
option(MAHOQC_ENABLE_MPFR "Build the mpfr scalar type" OFF)
# The source revision of the MPLAPACK build in use, recorded in the provenance
# of every output document. See docs/design/architecture.md.
set(MAHOQC_MPLAPACK_REVISION "unknown" CACHE STRING "Source revision of the MPLAPACK build in use")

add_library(mahoqc_scalar_types INTERFACE)
if(MAHOQC_ENABLE_BINARY128)
    if(NOT CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        message(FATAL_ERROR "MAHOQC_ENABLE_BINARY128 requires GCC")
    endif()
    target_compile_definitions(mahoqc_scalar_types INTERFACE MAHOQC_ENABLE_BINARY128)
endif()
if(MAHOQC_ENABLE_MPFR)
    # MPLAPACK provides the gmpfrxx_mkII headers it was built with and owns the
    # default-context provider that gmpfrxx_mkII needs in external-provider mode.
    find_package(mplapack REQUIRED COMPONENTS mpfr)
    target_link_libraries(mahoqc_scalar_types INTERFACE mplapack::mplapack_mpfr)
    target_compile_definitions(mahoqc_scalar_types INTERFACE
        MAHOQC_ENABLE_MPFR
        GMPXX_MKII_DEFAULT_CONTEXT_MODE=GMPXX_MKII_DEFAULT_CONTEXT_EXTERNAL_PROVIDER
    )
    if(MAHOQC_ENABLE_BINARY128)
        target_compile_definitions(mahoqc_scalar_types INTERFACE MPFR_WANT_FLOAT128)
    endif()
endif()

add_library(mahoqc_warnings INTERFACE)
target_compile_options(mahoqc_warnings INTERFACE -Wall -Wextra -Wpedantic -Wconversion -Wshadow -Werror)

# Modules, in dependency order. A module is added when its milestone starts.
# See docs/design/architecture.md.
add_subdirectory(modules/core)
add_subdirectory(modules/linalg)
add_subdirectory(modules/io)
add_subdirectory(modules/system)
add_subdirectory(modules/basis)
add_subdirectory(modules/gausslet)
add_subdirectory(modules/gausslet_product)
add_subdirectory(modules/integrals)
add_subdirectory(modules/scf)
add_subdirectory(modules/gausslet_scf)
add_subdirectory(modules/symmetry)
add_subdirectory(modules/optimization)
add_subdirectory(modules/frequencies)
add_subdirectory(modules/scf_gradient)
add_subdirectory(modules/rdm)
add_subdirectory(modules/posthf)
add_subdirectory(modules/gausslet_mp2)
add_subdirectory(modules/ci)
add_subdirectory(modules/cc)
add_subdirectory(modules/gausslet_cc)
add_subdirectory(modules/response_gradient)

# The basis-set data directory: a mirror of the source directory in the build
# tree (cmake/MahoqcDataMirror.cmake), and installed after any earlier
# installed copy is removed, so that no file of an earlier installation stays
# behind (docs/design/basis.md, "Data directory").
include(${CMAKE_SOURCE_DIR}/cmake/MahoqcDataMirror.cmake)
mahoqc_mirror_directory(mahoqc_basis_data ${MAHOQC_BASIS_DATA_SOURCE_DIRECTORY}
                        ${MAHOQC_BASIS_DATA_BUILD_DIRECTORY})
install(CODE "file(REMOVE_RECURSE \"\$ENV{DESTDIR}\${CMAKE_INSTALL_PREFIX}/${MAHOQC_BASIS_DATA_INSTALL_DIRECTORY}\")")
install(DIRECTORY ${MAHOQC_BASIS_DATA_SOURCE_DIRECTORY}/
        DESTINATION ${MAHOQC_BASIS_DATA_INSTALL_DIRECTORY})

set(isotope_source ${CMAKE_SOURCE_DIR}/modules/system/data/isotopes)
set(isotope_directory ${CMAKE_INSTALL_DATADIR}/mahoqc/isotopes)
mahoqc_mirror_directory(mahoqc_isotope_data ${isotope_source} ${CMAKE_BINARY_DIR}/${isotope_directory})
install(CODE "file(REMOVE_RECURSE \"\$ENV{DESTDIR}\${CMAKE_INSTALL_PREFIX}/${isotope_directory}\")")
install(DIRECTORY ${isotope_source}/ DESTINATION ${isotope_directory})

# The executables, one per module that performs a calculation. See
# docs/design/architecture.md and apps/README.md.
add_subdirectory(apps)

# One test per sample under samples/, validating its input with the io reader.
# It needs no Python. See cmake/MahoqcSamples.cmake.
include(${CMAKE_SOURCE_DIR}/cmake/MahoqcSamples.cmake)
mahoqc_add_sample_tests(SYMMETRY_CAPABLE
    scf-rhf-water-restart scf-rhf-water-sto3g scf-rohf-li-sto3g scf-uhf-oh-sto3g
    sym-detect-methane sym-rhf-ammonia sym-rohf-oxygen-counts sym-uhf-oh-off
    freq-rhf-water-sto3g freq-uhf-oh-sto3g
    MP2_CAPABLE mp2-water-all mp2-water-frozen mp2-oh-uhf mp2-methane-blocks
        mp2-nh2-rohf mp2-nh2-rohf-frozen
    CI_CAPABLE ci-cisd-water ci-cis-water ci-casci-water ci-fci-water ci-ohrohf-cisd
        ci-fci-o2-singlet ci-fcidump
        density-fci-water density-casci-water density-cisd-water-order4
    CC_CAPABLE cc-water-rhf cc-water-frozen cc-nh2-uhf cc-nh2-rohf
    CC_GRADIENT_CAPABLE cc-grad-water cc-grad-nh2-density
    MP2_GRADIENT_CAPABLE mp2-grad-water mp2-grad-nh2-density
    MP2_OPTIMIZE_CAPABLE mp2-opt-water
    MP2_FREQUENCIES_CAPABLE mp2-freq-water
    CC_OPTIMIZE_CAPABLE cc-opt-water
    CC_FREQUENCIES_CAPABLE cc-freq-water
    GAUSSLET_CAPABLE gausslet-he gausslet-lih gausslet-he-small
    GAUSSLET_MP2_CAPABLE gausslet-he-mp2 gausslet-lih-mp2
    GAUSSLET_CC_CAPABLE gausslet-he-cc gausslet-lih-cc)

# The check of the install directories in script mode, without configuring
# the project (cmake/MahoqcInstallDirs.cmake; docs/verification/basis.md,
# "Data directory and reading"): the defaults and a deeper bindir pass with
# their relative data paths; an absolute bindir or datadir, a component "..",
# and shared libraries fail with their messages.
add_test(NAME install-dirs-default
    COMMAND ${CMAKE_COMMAND} -DMAHOQC_CHECK_BINDIR=bin -DMAHOQC_CHECK_DATADIR=share
            -DMAHOQC_CHECK_EXPECTED=../share/mahoqc/basis/bse
            -P ${CMAKE_SOURCE_DIR}/cmake/MahoqcInstallDirs.cmake)
add_test(NAME install-dirs-deeper-bindir
    COMMAND ${CMAKE_COMMAND} -DMAHOQC_CHECK_BINDIR=bin/x86_64 -DMAHOQC_CHECK_DATADIR=share
            -DMAHOQC_CHECK_EXPECTED=../../share/mahoqc/basis/bse
            -P ${CMAKE_SOURCE_DIR}/cmake/MahoqcInstallDirs.cmake)
# mahoqc_add_install_dirs_failure(<name> <message> <definition>...): the script
# with the definitions must fail with the message.
function(mahoqc_add_install_dirs_failure name message)
    add_test(NAME install-dirs-${name}
        COMMAND ${CMAKE_COMMAND} "-DMAHOQC_EXPECTED_REGEX=${message}"
                -P ${CMAKE_SOURCE_DIR}/cmake/MahoqcExpectFailure.cmake --
                ${CMAKE_COMMAND} ${ARGN} -P ${CMAKE_SOURCE_DIR}/cmake/MahoqcInstallDirs.cmake)
    set_tests_properties(install-dirs-${name} PROPERTIES LABELS "M2;basis")
endfunction()
mahoqc_add_install_dirs_failure(absolute-bindir "CMAKE_INSTALL_BINDIR must be a relative path"
    -DMAHOQC_CHECK_BINDIR=/usr/bin -DMAHOQC_CHECK_DATADIR=share)
mahoqc_add_install_dirs_failure(absolute-datadir "CMAKE_INSTALL_DATADIR must be a relative path"
    -DMAHOQC_CHECK_BINDIR=bin -DMAHOQC_CHECK_DATADIR=/usr/share)
mahoqc_add_install_dirs_failure(parent-component "CMAKE_INSTALL_BINDIR must not have a component"
    -DMAHOQC_CHECK_BINDIR=bin/../tools -DMAHOQC_CHECK_DATADIR=share)
mahoqc_add_install_dirs_failure(parent-component-datadir "CMAKE_INSTALL_DATADIR must not have a component"
    -DMAHOQC_CHECK_BINDIR=bin -DMAHOQC_CHECK_DATADIR=..)
mahoqc_add_install_dirs_failure(shared-libraries "BUILD_SHARED_LIBS is not supported"
    -DMAHOQC_CHECK_BINDIR=bin -DMAHOQC_CHECK_DATADIR=share -DMAHOQC_CHECK_SHARED_LIBS=ON)
set_tests_properties(install-dirs-default install-dirs-deeper-bindir PROPERTIES LABELS "M2;basis")

# Python is a development tool only. MahoQC builds without it; the repository
# checks and the regression harness are registered when an interpreter exists.
find_package(Python3 COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    set(gausslet_checker ${CMAKE_SOURCE_DIR}/tools/symbolic/isolate_gausslet.py
        ${CMAKE_SOURCE_DIR}/modules/gausslet/tests/isolators.json)
    add_test(NAME gausslet-isolators COMMAND Python3::Interpreter ${gausslet_checker})
    if(MAHOQC_ENABLE_MPFR)
        set(gausslet_replay ${gausslet_checker} --probe $<TARGET_FILE:test_gausslet_discovery>)
        add_test(NAME gausslet-replay COMMAND Python3::Interpreter ${gausslet_replay})
        if(MAHOQC_ENABLE_LONG_TESTS)
            add_test(NAME gausslet-v1-reproduction-long COMMAND Python3::Interpreter ${gausslet_replay} --long)
            set_tests_properties(gausslet-v1-reproduction-long PROPERTIES LABELS long)
        endif()
    endif()
    set(gausslet_precisions 24 53)
    if(MAHOQC_ENABLE_BINARY128)
        list(APPEND gausslet_precisions 113)
    endif()
    if(MAHOQC_ENABLE_MPFR)
        list(APPEND gausslet_precisions 256)
    endif()
    set(gausslet_bank ${CMAKE_SOURCE_DIR}/tools/symbolic/refine_gausslet.py
        ${CMAKE_SOURCE_DIR}/modules/gausslet/tests/isolators.json
        $<TARGET_FILE:test_gausslet_bank> --precisions ${gausslet_precisions})
    foreach(bank W220 W212 W432)
        add_test(NAME gausslet-bank-${bank} COMMAND Python3::Interpreter ${gausslet_bank} --bank ${bank})
    endforeach()
    if(MAHOQC_ENABLE_LONG_TESTS)
        add_test(NAME gausslet-bank-long COMMAND Python3::Interpreter ${gausslet_bank} --long)
        set_tests_properties(gausslet-bank-long PROPERTIES LABELS long)
    endif()
    # The stored line data of G4: record and form, and the same numbers from a new preparation.
    add_test(NAME gausslet-line-data COMMAND Python3::Interpreter
             ${CMAKE_SOURCE_DIR}/tools/check-gausslet-line.py)
    set_tests_properties(gausslet-line-data PROPERTIES LABELS "G4;gausslet")
    set(gausslet_verifier ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_gausslet.py
        $<TARGET_FILE:test_gausslet> --precisions ${gausslet_precisions})
    add_test(NAME gausslet-circuit COMMAND Python3::Interpreter ${gausslet_verifier})
    if(MAHOQC_ENABLE_LONG_TESTS)
        add_test(NAME gausslet-circuit-long COMMAND Python3::Interpreter ${gausslet_verifier} --long)
        set_tests_properties(gausslet-circuit-long PROPERTIES LABELS long)
    endif()
    # Tests that far exceed the default time with sanitizers: there they are
    # long tests (owner decision 2026-12-23), otherwise default tests.
    function(add_gausslet_heavy_test name)
        if(MAHOQC_ENABLE_SANITIZERS AND NOT MAHOQC_ENABLE_LONG_TESTS)
            return()
        endif()
        add_test(NAME ${name} COMMAND Python3::Interpreter ${ARGN})
        if(MAHOQC_ENABLE_SANITIZERS)
            set_tests_properties(${name} PROPERTIES LABELS long)
        endif()
    endfunction()
    foreach(bits ${gausslet_precisions})
        add_test(NAME gausslet-map-${bits}
                 COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/map_gausslet.py
                         $<TARGET_FILE:test_gausslet_map> --precisions ${bits})
        set(arguments ${CMAKE_SOURCE_DIR}/tools/symbolic/integrate_gausslet.py
            $<TARGET_FILE:test_gausslet_coulomb_sum> --precisions ${bits})
        if(bits EQUAL 256)
            add_gausslet_heavy_test(gausslet-coulomb-sum-${bits} ${arguments})
        else()
            add_test(NAME gausslet-coulomb-sum-${bits} COMMAND Python3::Interpreter ${arguments})
        endif()
    endforeach()
    # One-body integrals. The line data come from the public path of G0; binary32
    # is prepared in binary64 and shares them. `kind` is default, heavy or long.
    set(gausslet_integrals ${CMAKE_SOURCE_DIR}/tools/symbolic/integrate_gausslet.py)
    function(add_gausslet_integral_test kind bits name)
        if(NOT MAHOQC_ENABLE_LONG_TESTS AND
           (kind STREQUAL long OR (kind STREQUAL heavy AND MAHOQC_ENABLE_SANITIZERS)))
            return()
        endif()
        set(data ${bits})
        if(bits EQUAL 24)
            set(data 53)
        endif()
        set(name gausslet-one-body-${bits}-${name})
        add_test(NAME ${name} COMMAND Python3::Interpreter ${gausslet_integrals}
                 $<TARGET_FILE:test_gausslet_one_body> --precisions ${bits}
                 --line ${CMAKE_BINARY_DIR}/gausslet-line-${data}.txt ${ARGN})
        set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED gausslet_line_${data})
        if(kind STREQUAL long)
            set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT 3600)
        elseif(kind STREQUAL heavy AND MAHOQC_ENABLE_SANITIZERS)
            set_tests_properties(${name} PROPERTIES LABELS long)
        endif()
    endfunction()
    foreach(bits ${gausslet_precisions})
        if(NOT bits EQUAL 24)
            set(arguments --precisions ${bits} --prepare ${CMAKE_BINARY_DIR}/gausslet-line-${bits}.txt
                --isolators ${CMAKE_SOURCE_DIR}/modules/gausslet/tests/isolators.json)
            if(MAHOQC_ENABLE_MPFR)
                list(APPEND arguments --line-probe $<TARGET_FILE:test_gausslet_line>)
            endif()
            add_test(NAME gausslet-one-body-line-${bits}
                     COMMAND Python3::Interpreter ${gausslet_integrals} ${arguments})
            set_tests_properties(gausslet-one-body-line-${bits} PROPERTIES
                                 FIXTURES_SETUP gausslet_line_${bits})
            if(MAHOQC_ENABLE_MPFR) # the reference preparation of the other builds has other cuts
                add_test(NAME gausslet-line-again-${bits} COMMAND Python3::Interpreter
                         ${CMAKE_SOURCE_DIR}/tools/convert-gausslet-line.py compare
                         --precision ${bits} --text ${CMAKE_BINARY_DIR}/gausslet-line-${bits}.txt)
                set_tests_properties(gausslet-line-again-${bits} PROPERTIES
                                     LABELS "G4;gausslet" FIXTURES_REQUIRED gausslet_line_${bits})
            endif()
        endif()
        # binary64 covers the method; the other types cover their arithmetic only.
        if(bits EQUAL 53)
            foreach(group small energy invariants tails)
                add_gausslet_integral_test(default 53 ${group} --groups ${group})
            endforeach()
            add_gausslet_integral_test(default 53 contracts
                                       --groups records charges lost malformed decisions)
            add_gausslet_integral_test(default 53 errors --groups misses amplitudes)
            foreach(group refusals analytic)
                add_gausslet_integral_test(heavy 53 ${group} --groups ${group})
            endforeach()
            foreach(group one pair shifted three uniform steep others repeat second terms)
                add_gausslet_integral_test(long 53 ${group} --groups ${group})
            endforeach()
        elseif(bits EQUAL 24)
            foreach(group small energy)
                add_gausslet_integral_test(default 24 ${group} --groups ${group})
            endforeach()
            add_gausslet_integral_test(default 24 contracts --groups records decisions)
            add_gausslet_integral_test(default 24 errors --groups misses amplitudes ranges)
        else()
            set(kind heavy)
            if(bits EQUAL 256)
                set(kind long)
            endif()
            add_gausslet_integral_test(default ${bits} decisions --groups decisions)
            foreach(group tiny records amplitudes)
                add_gausslet_integral_test(${kind} ${bits} ${group} --groups ${group})
            endforeach()
            foreach(group small energy)
                add_gausslet_integral_test(long ${bits} ${group} --groups ${group})
            endforeach()
            if(bits EQUAL 113)
                add_gausslet_integral_test(heavy 113 ranges --groups ranges)
            endif()
        endif()
    endforeach()
    if(NOT MAHOQC_ENABLE_SANITIZERS) # the same code on more maps, too slow there
        foreach(sweep oscillator soft delta)
            add_gausslet_integral_test(long 53 sweep-${sweep} --sweep ${sweep})
        endforeach()
    endif()
    # Pair factors. Their panels are stored, with the command that made them in
    # the checker. The terms of the sum always come from binary64.
    add_test(NAME gausslet-pair-line-53 COMMAND Python3::Interpreter ${gausslet_integrals}
             --precisions 53 --prepare ${CMAKE_BINARY_DIR}/gausslet-line-53-two.txt
             --banks W652 W432 --isolators ${CMAKE_SOURCE_DIR}/modules/gausslet/tests/isolators.json)
    set_tests_properties(gausslet-pair-line-53 PROPERTIES FIXTURES_SETUP gausslet_line_two)
    function(add_gausslet_pair_test kind bits name)
        if(NOT MAHOQC_ENABLE_LONG_TESTS AND
           (kind STREQUAL long OR (kind STREQUAL heavy AND MAHOQC_ENABLE_SANITIZERS)))
            return()
        endif()
        set(data ${bits})
        if(bits EQUAL 24)
            set(data 53)
        endif()
        set(line ${CMAKE_BINARY_DIR}/gausslet-line-${data}.txt)
        set(fixtures gausslet_line_${data} gausslet_line_53)
        if(name STREQUAL two-stages)
            set(line ${CMAKE_BINARY_DIR}/gausslet-line-53-two.txt)
            set(fixtures gausslet_line_two gausslet_line_53)
        endif()
        set(name gausslet-pair-${bits}-${name})
        add_test(NAME ${name} COMMAND Python3::Interpreter
                 ${CMAKE_SOURCE_DIR}/tools/symbolic/pair_gausslet.py
                 $<TARGET_FILE:test_gausslet_pair> --precisions ${bits} --line ${line}
                 --binary64 ${CMAKE_BINARY_DIR}/gausslet-line-53.txt
                 --stored ${CMAKE_SOURCE_DIR}/modules/gausslet/tests/pair_panels.json ${ARGN})
        set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED "${fixtures}")
        if(kind STREQUAL long)
            set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT 7200)
        elseif(kind STREQUAL heavy AND MAHOQC_ENABLE_SANITIZERS)
            set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT 7200)
        endif()
    endfunction()
    add_gausslet_pair_test(default 53 formulas --groups formulas)
    foreach(group exchange displacements series tails halo records)
        add_gausslet_pair_test(heavy 53 ${group} --groups ${group})
    endforeach()
    add_gausslet_pair_test(heavy 53 two-stages --groups exchange)
    add_gausslet_pair_test(heavy 53 outer-steps --groups outer_steps)
    add_gausslet_pair_test(heavy 53 ordinary-steps --groups ordinary_steps)
    add_gausslet_pair_test(heavy 53 values --groups panels outer_region symmetric)
    foreach(group invariants lost refusals)
        add_gausslet_pair_test(heavy 53 ${group} --groups ${group})
    endforeach()
    add_gausslet_pair_test(heavy 24 values --groups panels)
    add_gausslet_pair_test(heavy 24 refusals --groups refusals)
    if(MAHOQC_ENABLE_BINARY128)
        add_gausslet_pair_test(heavy 113 formulas --groups formulas)
    endif()
    if(MAHOQC_ENABLE_MPFR)
        add_gausslet_pair_test(long 256 formulas --groups formulas)
    endif()
    foreach(bits ${gausslet_precisions})
        if(bits GREATER 53)
            foreach(index 0 63 93)
                add_gausslet_pair_test(long ${bits} term-${index} --groups panels --indices ${index})
            endforeach()
            add_gausslet_pair_test(long ${bits} term-62 --groups retried)
        endif()
    endforeach()
    if(NOT MAHOQC_ENABLE_SANITIZERS) # all terms of the sum
        foreach(system he9 he21 be43 lih76)
            add_gausslet_pair_test(long 53 ${system} --system ${system})
        endforeach()
    endif()
    # Closure of G1: three banks on the rows of the promotion table that belong to
    # it, in binary64. The planned failure of W872 is an expected outcome.
    set(gausslet_compare ${CMAKE_SOURCE_DIR}/tools/symbolic/compare_gausslet.py)
    foreach(bank W432 W652 W872)
        set(line ${CMAKE_BINARY_DIR}/gausslet-line-53.txt)
        set(fixture gausslet_line_53)
        if(NOT bank STREQUAL W652) # the line of the integral tests
            set(line ${CMAKE_BINARY_DIR}/gausslet-line-53-${bank}.txt)
            set(fixture gausslet_line_${bank})
            set(arguments --precisions 53 --prepare ${line} --banks ${bank}
                --isolators ${CMAKE_SOURCE_DIR}/modules/gausslet/tests/isolators.json)
            if(MAHOQC_ENABLE_MPFR)
                list(APPEND arguments --line-probe $<TARGET_FILE:test_gausslet_line>)
            endif()
            add_test(NAME gausslet-closure-line-${bank}
                     COMMAND Python3::Interpreter ${gausslet_integrals} ${arguments})
            set_tests_properties(gausslet-closure-line-${bank} PROPERTIES FIXTURES_SETUP ${fixture})
        endif()
        set(arguments ${gausslet_compare} --bank ${bank} --line ${line})
        add_test(NAME gausslet-closure-locality-${bank} COMMAND Python3::Interpreter ${arguments}
                 --locality --isolators ${CMAKE_SOURCE_DIR}/modules/gausslet/tests/isolators.json)
        set_tests_properties(gausslet-closure-locality-${bank} PROPERTIES
                             FIXTURES_REQUIRED ${fixture})
        if(MAHOQC_ENABLE_LONG_TESTS)
            add_test(NAME gausslet-closure-weights-${bank} COMMAND Python3::Interpreter ${arguments}
                     --probe $<TARGET_FILE:test_gausslet_one_body>
                     --weights he be h2-along h2-across lih-along lih-across)
            set_tests_properties(gausslet-closure-weights-${bank} PROPERTIES
                                 FIXTURES_REQUIRED ${fixture} LABELS long TIMEOUT 3600)
        endif()
        if(bank STREQUAL W652) # the sum does not depend on the bank
            add_test(NAME gausslet-closure-terms COMMAND Python3::Interpreter ${arguments}
                     --probe $<TARGET_FILE:test_gausslet_one_body> --terms)
            set_tests_properties(gausslet-closure-terms PROPERTIES FIXTURES_REQUIRED ${fixture})
        endif()
    endforeach()
    add_test(NAME symbolic-mapped-gausslet
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_mapped_gausslet.py)
    set_tests_properties(symbolic-mapped-gausslet PROPERTIES LABELS symbolic SKIP_RETURN_CODE 77)
    # Product basis and one-body operator (G2). The panels of the three axes run in
    # one process each. `heavy` is long with sanitizers, `slow` in every Debug build.
    add_test(NAME symbolic-product-gausslet
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_product_gausslet.py)
    set_tests_properties(symbolic-product-gausslet PROPERTIES LABELS symbolic SKIP_RETURN_CODE 77)
    add_test(NAME gausslet-product-two-centers
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/solve_two_centers.py)
    get_target_property(gausslet_product_links mahoqc_gausslet_product INTERFACE_LINK_LIBRARIES)
    add_test(NAME gausslet-product-boundaries COMMAND Python3::Interpreter
             ${CMAKE_SOURCE_DIR}/modules/gausslet_product/tests/check_module_boundaries.py
             ${CMAKE_SOURCE_DIR} ${gausslet_product_links})
    function(add_gausslet_product_test kind bits name processes)
        set(minutes FALSE)
        if(kind STREQUAL long OR (kind STREQUAL slow AND CMAKE_BUILD_TYPE STREQUAL Debug) OR
           (NOT kind STREQUAL default AND MAHOQC_ENABLE_SANITIZERS))
            set(minutes TRUE)
        endif()
        if(minutes AND NOT MAHOQC_ENABLE_LONG_TESTS)
            return()
        endif()
        set(data ${bits})
        if(bits EQUAL 24)
            set(data 53)
        endif()
        set(checker product_gausslet.py)
        set(arguments --groups ${ARGN})
        if(name MATCHES "^interaction-")
            set(checker interact_gausslet.py)
            list(APPEND arguments --stored ${CMAKE_SOURCE_DIR}/modules/gausslet/tests/pair_panels.json)
        endif()
        set(probe test_gausslet_product)
        if(name MATCHES "^export-")
            set(checker export_gausslet.py)
            set(probe test_gausslet_export)
        endif()
        set(name gausslet-product-${bits}-${name})
        add_test(NAME ${name} COMMAND Python3::Interpreter
                 ${CMAKE_SOURCE_DIR}/tools/symbolic/${checker}
                 $<TARGET_FILE:${probe}> --precision ${bits}
                 --line ${CMAKE_BINARY_DIR}/gausslet-line-${data}.txt ${arguments})
        set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED gausslet_line_${data}
                             PROCESSORS ${processes})
        if(minutes)
            set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT 1800)
        endif()
        if(MAHOQC_ENABLE_SANITIZERS) # complete stacks of every MPFR number take most of the time
            set_tests_properties(${name} PROPERTIES ENVIRONMENT ASAN_OPTIONS=malloc_context_size=1)
        endif()
    endfunction()
    foreach(bits 24 53)
        add_gausslet_product_test(default ${bits} elements 3 elements)
        add_gausslet_product_test(default ${bits} actions 1 atom actions underflow)
        # Several preparations each.
        add_gausslet_product_test(heavy ${bits} groups 1 groups injected lost)
        foreach(group linear invariances translations)
            add_gausslet_product_test(heavy ${bits} ${group} 1 ${group})
        endforeach()
        add_gausslet_product_test(default ${bits} centers 1 centers)
        add_gausslet_product_test(default ${bits} refusals 1 refusals cores)
    endforeach()
    add_gausslet_product_test(default 24 hydrogen 1 hydrogen)
    foreach(group merged three)
        add_gausslet_product_test(heavy 53 ${group} 3 ${group})
    endforeach()
    foreach(group full near distant)
        add_gausslet_product_test(long 53 ${group} 3 ${group})
    endforeach()
    foreach(system 1 2 4)
        add_gausslet_product_test(heavy 53 energy-${system} 1 energy_${system})
    endforeach()
    foreach(system h2 h2_2 lih)
        string(REPLACE "_" "-" name energy-${system})
        add_gausslet_product_test(slow 53 ${name} 1 energy_${system})
    endforeach()
    add_gausslet_product_test(heavy 53 energy-axes 3 energy_axes)
    foreach(bits ${gausslet_precisions})
        if(bits GREATER 53)
            set(kind default)
            if(bits EQUAL 256)
                set(kind heavy)
            endif()
            add_gausslet_product_test(${kind} ${bits} centers 1 centers)
            if(bits EQUAL 256) # three bases, and exact numbers with exponents of 2^30
                set(kind long)
            endif()
            add_gausslet_product_test(${kind} ${bits} injected 1 injected)
            # With sanitizers MPFR would need more than an hour for the elements and the
            # action, and more than 20 minutes for the numbers at the end of its range;
            # there one atom and the declared errors cover it.
            if(NOT (bits EQUAL 256 AND MAHOQC_ENABLE_SANITIZERS))
                add_gausslet_product_test(${kind} ${bits} lost 1 lost)
                add_gausslet_product_test(long ${bits} elements 3 elements)
                add_gausslet_product_test(long ${bits} actions 1 actions)
            endif()
            add_gausslet_product_test(long ${bits} refusals 1 refusals)
            add_gausslet_product_test(${kind} ${bits} cores 1 cores)
        endif()
    endforeach()
    # The interaction (part B). The sums of six and three terms are given by the tests.
    foreach(bits 24 53)
        foreach(group elements actions objects constant ratios refusals)
            add_gausslet_product_test(heavy ${bits} interaction-${group} 1 ${group})
        endforeach()
        add_gausslet_product_test(default ${bits} interaction-declared 1 weights products declared lost
                                  dense order)
        add_gausslet_product_test(default ${bits} interaction-underflow 1 underflow)
    endforeach()
    add_gausslet_product_test(heavy 24 interaction-close 1 close)
    add_gausslet_product_test(long 53 interaction-real 3 real)
    if(NOT MAHOQC_ENABLE_SANITIZERS) # all 95 terms
        foreach(group near wide)
            add_gausslet_product_test(long 53 interaction-${group} 3 ${group})
        endforeach()
        foreach(system helium hydrogen beryllium lithium)
            add_gausslet_product_test(long 53 interaction-${system} 1 ${system}_density)
        endforeach()
    endif()
    foreach(bits ${gausslet_precisions})
        if(bits GREATER 53)
            add_gausslet_product_test(long ${bits} interaction-declared 1 weights declared)
            # With sanitizers MPFR would need more than an hour for three terms. There it
            # runs on declared factors only, without the numbers at the end of its range.
            if(NOT (bits EQUAL 256 AND MAHOQC_ENABLE_SANITIZERS))
                foreach(group elements actions objects products ratios refusals lost dense order)
                    add_gausslet_product_test(long ${bits} interaction-${group} 1 ${group})
                endforeach()
            endif()
        endif()
    endforeach()
    if(MAHOQC_ENABLE_BINARY128)
        add_gausslet_product_test(heavy 113 atom 1 atom)
        add_gausslet_product_test(long 113 interaction-underflow 1 underflow)
    endif()
    if(MAHOQC_ENABLE_MPFR)
        add_gausslet_product_test(long 256 atom 1 atom)
    endif()
    # The export and the rebuild in a process that has the data only (part D).
    foreach(bits ${gausslet_precisions})
        set(kind default)
        set(rebuild default)
        set(more heavy) # damaged data sets
        set(real slow)  # integrals
        if(bits GREATER 53)
            set(more long)
            set(real long)
        endif()
        if(bits EQUAL 256)
            set(kind heavy)
            set(rebuild long)
        endif()
        # Four functions: the round trip that runs in every build, with MPFR not under sanitizers.
        add_gausslet_product_test(${kind} ${bits} export-short 1 short)
        add_gausslet_product_test(${rebuild} ${bits} export-rebuild 1 rebuild)
        add_gausslet_product_test(${kind} ${bits} export-objects 1 objects)
        add_gausslet_product_test(${kind} ${bits} export-requests 1 exports)
        if(NOT (bits EQUAL 256 AND MAHOQC_ENABLE_SANITIZERS)) # as in part B
            add_gausslet_product_test(${more} ${bits} export-refusals 3 refusals)
            add_gausslet_product_test(${real} ${bits} export-real 1 real)
            if(bits EQUAL 53) # half a minute on a loaded host
                set(real long)
            endif()
            add_gausslet_product_test(${real} ${bits} export-extremes 3 extremes)
        endif()
    endforeach()
    # Rows of the promotion table (part D) for the candidate, and for W432 as information.
    # Six energies for each system, so they are long and run without sanitizers.
    set(gausslet_promote ${CMAKE_SOURCE_DIR}/tools/symbolic/promote_gausslet.py)
    add_test(NAME gausslet-product-promotion-rules
             COMMAND Python3::Interpreter ${gausslet_promote} --run rules)
    foreach(bank W652 W432)
        set(line ${CMAKE_BINARY_DIR}/gausslet-line-53.txt)
        set(fixture gausslet_line_53)
        if(NOT bank STREQUAL W652)
            set(line ${CMAKE_BINARY_DIR}/gausslet-line-53-${bank}.txt)
            set(fixture gausslet_line_${bank})
        endif()
        string(TOLOWER ${bank} label)
        foreach(run functions 1 4 h2)
            if(run STREQUAL functions AND NOT bank STREQUAL W652) # does not depend on the bank
                continue()
            endif()
            if(NOT run STREQUAL functions AND
               (MAHOQC_ENABLE_SANITIZERS OR NOT MAHOQC_ENABLE_LONG_TESTS))
                continue()
            endif()
            set(name gausslet-product-promotion-${label}-${run})
            if(run STREQUAL functions)
                set(name gausslet-product-promotion-functions)
            endif()
            add_test(NAME ${name} COMMAND Python3::Interpreter ${gausslet_promote}
                     --probe $<TARGET_FILE:test_gausslet_product> --line ${line} --bank ${bank}
                     --run ${run})
            set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED ${fixture})
            if(NOT run STREQUAL functions)
                set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT 1800)
            endif()
        endforeach()
    endforeach()
    # The error of the diagonal rule by complete integrals (part C). The default test runs in
    # every build. The measurements need binary128 and the speed of a Release build; each is one
    # process with one thread, or panels in several processes. The records of the tests belong to
    # one run: `begin` starts it and runs again with every selection that needs a record.
    function(add_gausslet_complete_test name group processes)
        set(wide 53)
        if(MAHOQC_ENABLE_BINARY128)
            set(wide 113)
        endif()
        set(name gausslet-complete-${name})
        add_test(NAME ${name} COMMAND Python3::Interpreter
                 ${CMAKE_SOURCE_DIR}/tools/symbolic/complete_gausslet.py
                 $<TARGET_FILE:test_gausslet_complete>
                 --line ${CMAKE_BINARY_DIR}/gausslet-line-53.txt
                 --stored ${CMAKE_SOURCE_DIR}/modules/gausslet/tests/pair_panels.json
                 --records ${CMAKE_BINARY_DIR}/gausslet-complete --workers ${processes}
                 --wide ${wide} --groups ${group})
        set(fixtures gausslet_line_53 ${ARGN})
        if(NOT group STREQUAL begin)
            list(APPEND fixtures gausslet_complete_run)
        endif()
        set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED "${fixtures}"
                             PROCESSORS ${processes} ENVIRONMENT OPENBLAS_NUM_THREADS=1)
        if(NOT group MATCHES "^(begin|small|rules|rule)$")
            set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT 1800)
        endif()
    endfunction()
    add_gausslet_complete_test(begin begin 1)
    set_tests_properties(gausslet-complete-begin PROPERTIES FIXTURES_SETUP gausslet_complete_run)
    add_gausslet_complete_test(small small 1)
    add_gausslet_complete_test(rules rules 1)
    if(MAHOQC_ENABLE_LONG_TESTS OR NOT MAHOQC_ENABLE_SANITIZERS) # with pair factors of production
        add_gausslet_complete_test(rule rule 1)
        if(MAHOQC_ENABLE_SANITIZERS)
            set_tests_properties(gausslet-complete-rule PROPERTIES LABELS long TIMEOUT 1800)
        endif()
    endif()
    if(MAHOQC_ENABLE_LONG_TESTS AND MAHOQC_ENABLE_BINARY128 AND NOT MAHOQC_ENABLE_SANITIZERS AND
       CMAKE_BUILD_TYPE STREQUAL Release)
        add_gausslet_complete_test(two two 1)
        # Small sets: S has one map, G three different ones.
        foreach(set S G)
            string(TOLOWER ${set} label)
            add_gausslet_complete_test(contraction-${label} contraction:${set} 1)
            add_gausslet_complete_test(cuts-${label} cuts:${set} 1)
            set(axes 0)
            if(set STREQUAL G)
                set(axes 0 1 2)
            endif()
            foreach(axis ${axes})
                set(name panels-${label}-${axis})
                add_gausslet_complete_test(${name} panels:${set}:${axis} 4)
                set_tests_properties(gausslet-complete-${name} PROPERTIES
                                     FIXTURES_SETUP gausslet_panels_${set} COST 900)
            endforeach()
            add_gausslet_complete_test(pairs-${label} pairs:${set} 1 gausslet_panels_${set})
        endforeach()
        # What every total needs besides its own integrals, nodes and samples.
        set_tests_properties(
            gausslet-complete-small gausslet-complete-rules gausslet-complete-rule
            gausslet-complete-contraction-s gausslet-complete-contraction-g gausslet-complete-cuts-s gausslet-complete-cuts-g
            gausslet-complete-pairs-s gausslet-complete-pairs-g
            PROPERTIES FIXTURES_SETUP gausslet_complete_checks)
        foreach(system He H2 Be LiH)
            string(TOLOWER ${system} label)
            set(axes 0)
            if(system MATCHES H2|LiH)
                set(axes 0 2)
            endif()
            set(integrals sum)
            if(system MATCHES Be|LiH)
                set(integrals sum 0,0 0,1 1,1)
            endif()
            foreach(strength 0.28 0.35)
                string(REPLACE "0." "0" size ${strength})
                set(fixture gausslet_share_${label}_${size})
                add_gausslet_complete_test(nodes-${label}-${size} nodes:${system}:${strength} 1)
                # Those of G3 need nodes and samples, but not the integrals.
                set(rules gausslet_complete_rules_${label}_${size})
                set_tests_properties(gausslet-complete-nodes-${label}-${size} PROPERTIES
                                     FIXTURES_SETUP "${fixture};${rules}")
                foreach(axis ${axes})
                    set(name sample-${label}-${size}-${axis})
                    add_gausslet_complete_test(${name} sample:${system}:${strength}:${axis} 4)
                    set_tests_properties(gausslet-complete-${name} PROPERTIES
                                         FIXTURES_SETUP "${fixture};${rules}" COST 500)
                endforeach()
                # Each integral by the two rules, with the sum of absolute terms and the samples
                # of the density as a third piece. The test of the total joins them.
                foreach(integral ${integrals})
                    string(REPLACE "," "" suffix ${integral})
                    foreach(piece steps panels sizes)
                        set(name share-${label}-${size}-${suffix}-${piece})
                        add_gausslet_complete_test(
                            ${name} share:${system}:${strength}:${integral}:${piece} 1)
                        set_tests_properties(gausslet-complete-${name} PROPERTIES
                                             FIXTURES_SETUP ${fixture} COST 1000)
                    endforeach()
                endforeach()
                add_gausslet_complete_test(total-${label}-${size} total:${system}:${strength} 1
                                           ${fixture} gausslet_complete_checks)
            endforeach()
        endforeach()
    endif()
    # Closed-shell determinant in the product basis (G3, part A) and the solver (part B, names
    # that begin with `solver`). `heavy` is long with sanitizers, `slow` in every Debug build.
    add_test(NAME symbolic-gausslet-rhf
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_gausslet_rhf.py)
    set_tests_properties(symbolic-gausslet-rhf PROPERTIES LABELS symbolic SKIP_RETURN_CODE 77)
    get_target_property(gausslet_scf_links mahoqc_gausslet_scf INTERFACE_LINK_LIBRARIES)
    get_target_property(charges_links test_gausslet_reference_charges LINK_LIBRARIES)
    get_target_property(projection_links test_gausslet_reference_projection LINK_LIBRARIES)
    add_test(NAME gausslet-rhf-boundaries COMMAND Python3::Interpreter
             ${CMAKE_SOURCE_DIR}/modules/gausslet_scf/tests/check_module_boundaries.py
             ${CMAKE_SOURCE_DIR} ${gausslet_scf_links} --program ${charges_links}
             --program ${projection_links})
    function(add_gausslet_rhf_test kind bits name)
        set(minutes FALSE)
        if(kind STREQUAL long OR (kind STREQUAL slow AND CMAKE_BUILD_TYPE STREQUAL Debug) OR
           (kind STREQUAL heavy AND MAHOQC_ENABLE_SANITIZERS))
            set(minutes TRUE)
        endif()
        if(minutes AND NOT MAHOQC_ENABLE_LONG_TESTS)
            return()
        endif()
        set(data ${bits})
        if(bits EQUAL 24)
            set(data 53)
        endif()
        set(checker determinant_gausslet.py)
        set(others --product $<TARGET_FILE:test_gausslet_product>
            --complete $<TARGET_FILE:test_gausslet_complete> --records ${CMAKE_BINARY_DIR})
        if(name MATCHES "^solver")
            set(checker solve_gausslet.py)
            set(others)
        endif()
        set(name gausslet-rhf-${bits}-${name})
        add_test(NAME ${name} COMMAND Python3::Interpreter
                 ${CMAKE_SOURCE_DIR}/tools/symbolic/${checker}
                 $<TARGET_FILE:test_gausslet_scf> --precision ${bits}
                 --line ${CMAKE_BINARY_DIR}/gausslet-line-${data}.txt ${others} --groups ${ARGN})
        set_tests_properties(${name} PROPERTIES FIXTURES_REQUIRED gausslet_line_${data})
        if(minutes)
            set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT 1800)
        endif()
        if(MAHOQC_ENABLE_SANITIZERS) # as for the product basis
            set_tests_properties(${name} PROPERTIES ENVIRONMENT ASAN_OPTIONS=malloc_context_size=1)
        endif()
    endfunction()
    foreach(bits ${gausslet_precisions})
        set(declared default) # D4, declared factors
        set(prepared heavy)   # D1 and D2, factors of production
        if(bits EQUAL 53)
            set(prepared slow)
        elseif(bits GREATER 53)
            set(declared long)
            set(prepared long)
        endif()
        foreach(group values derivative fields spin)
            add_gausslet_rhf_test(${declared} ${bits} ${group}-d4 ${group}:D4)
        endforeach()
        add_gausslet_rhf_test(${declared} ${bits} tiny tiny)
        add_gausslet_rhf_test(${declared} ${bits} rounding edge scales counts hidden)
        add_gausslet_rhf_test(${declared} ${bits} sums norms below defects products)
        add_gausslet_rhf_test(${declared} ${bits} nuclei near nuclei)
        add_gausslet_rhf_test(${declared} ${bits} refusals refusals early)
        # With sanitizers MPFR runs on declared factors only, as in part B of the product basis.
        if(NOT (bits EQUAL 256 AND MAHOQC_ENABLE_SANITIZERS))
            add_gausslet_rhf_test(${declared} ${bits} unprepared unprepared)
            add_gausslet_rhf_test(${prepared} ${bits} values-d1 values:D1)
            foreach(group values derivative fields)
                add_gausslet_rhf_test(${prepared} ${bits} ${group}-d2 ${group}:D2)
            endforeach()
            if(bits LESS 113) # the wide types repeat neither the elements of V nor D1 elsewhere
                foreach(test derivative:D1 fields:D1 spin:D1 spin:D2)
                    string(REPLACE ":" "-" name ${test})
                    string(TOLOWER ${name} name)
                    add_gausslet_rhf_test(${prepared} ${bits} ${name} ${test})
                endforeach()
            endif()
        endif()
    endforeach()
    # Neutral hydrogen in full size. With sanitizers the preparation takes most of the time and
    # is divided: each process forms the factors of every fourth term, `control` joins them.
    foreach(strength 0.35 0.28)
        string(REPLACE "0." "0" size ${strength})
        if(MAHOQC_ENABLE_SANITIZERS AND MAHOQC_ENABLE_LONG_TESTS)
            foreach(piece 0 1 2 3)
                add_gausslet_rhf_test(long 53 piece-${size}-${piece} piece:${strength}:${piece}:4)
                set_tests_properties(gausslet-rhf-53-piece-${size}-${piece} PROPERTIES
                                     FIXTURES_SETUP gausslet_rhf_pieces_${size} COST 1000)
            endforeach()
            add_gausslet_rhf_test(long 53 control-${size} control:${strength}:4)
            set_tests_properties(gausslet-rhf-53-control-${size} PROPERTIES FIXTURES_REQUIRED
                                 "gausslet_line_53;gausslet_rhf_pieces_${size}")
        elseif(NOT MAHOQC_ENABLE_SANITIZERS)
            add_gausslet_rhf_test(long 53 control-${size} control:${strength})
            if(MAHOQC_ENABLE_BINARY128 AND CMAKE_BUILD_TYPE STREQUAL Release)
                add_gausslet_rhf_test(long 53 complete-${size} complete:${strength})
            endif()
        endif()
    endforeach()
    # Second-order energy with gausslets (G5, parts A and B): exact algebra, dependencies, and the space
    # with its energy and the step in the whole basis against the dense programs, each set with an export
    # of its own from mahoqc-gausslet-scf. The tests of the step have names with "step-".
    add_test(NAME symbolic-gausslet-mp2
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_gausslet_mp2.py)
    set_tests_properties(symbolic-gausslet-mp2 PROPERTIES LABELS "G5;gausslet;symbolic" SKIP_RETURN_CODE 77)
    get_target_property(gausslet_mp2_links mahoqc_gausslet_mp2 INTERFACE_LINK_LIBRARIES)
    add_test(NAME gausslet-mp2-boundaries COMMAND Python3::Interpreter
             ${CMAKE_SOURCE_DIR}/modules/gausslet_mp2/tests/check_module_boundaries.py
             ${CMAKE_SOURCE_DIR} ${gausslet_mp2_links})
    set_tests_properties(gausslet-mp2-boundaries PROPERTIES LABELS "G5;gausslet")
    # Part D: the judgement on made-up numbers, and both reference programs for Be, which need NumPy.
    add_test(NAME gausslet-mp2-measure-rules COMMAND Python3::Interpreter
             ${CMAKE_SOURCE_DIR}/tools/reference/measure-gausslet-mp2.py rules)
    add_test(NAME gausslet-mp2-reference-programs COMMAND Python3::Interpreter
             ${CMAKE_SOURCE_DIR}/tools/reference/measure-gausslet-mp2.py small)
    set_tests_properties(gausslet-mp2-measure-rules gausslet-mp2-reference-programs PROPERTIES
                         LABELS "G5;gausslet" SKIP_RETURN_CODE 77)
    # default, heavy (long with sanitizers) or long
    function(add_gausslet_mp2_test kind bits name)
        set(is_long FALSE)
        if(kind STREQUAL long OR (kind STREQUAL heavy AND MAHOQC_ENABLE_SANITIZERS))
            set(is_long TRUE)
        endif()
        if(is_long AND NOT MAHOQC_ENABLE_LONG_TESTS)
            return()
        endif()
        set(checker mp2_gausslet.py)
        if(name MATCHES "^step-")
            set(checker mp2_gausslet_step.py)
        endif()
        set(name gausslet-mp2-${bits}-${name})
        add_test(NAME ${name} COMMAND Python3::Interpreter
                 ${CMAKE_SOURCE_DIR}/tools/symbolic/${checker} ${ARGN} --bits ${bits}
                 --program $<TARGET_FILE:mahoqc-gausslet-scf> --probe $<TARGET_FILE:test_gausslet_mp2>
                 --mp2 $<TARGET_FILE:mahoqc-mp2>)
        set(labels G5 gausslet)
        if(is_long)
            list(APPEND labels long)
            set_tests_properties(${name} PROPERTIES TIMEOUT 3600)
        endif()
        set_tests_properties(${name} PROPERTIES LABELS "${labels}")
        if(MAHOQC_ENABLE_SANITIZERS) # as for the product basis
            set_tests_properties(${name} PROPERTIES ENVIRONMENT ASAN_OPTIONS=malloc_context_size=1)
        endif()
    endfunction()
    foreach(bits ${gausslet_precisions})
        set(first heavy) # the set with the shortest time
        set(more heavy)
        if(bits GREATER 53)
            set(more long)
        endif()
        if(bits EQUAL 256)
            set(first long)
        endif()
        add_gausslet_mp2_test(${first} ${bits} set-s3 set S3)
        foreach(set S8 S8n S1 S2 S4)
            string(TOLOWER ${set} name)
            add_gausslet_mp2_test(${more} ${bits} set-${name} set ${set})
        endforeach()
        foreach(set S3 S8n)
            string(TOLOWER ${set} name)
            add_gausslet_mp2_test(${more} ${bits} whole-${name} whole ${set})
        endforeach()
        add_gausslet_mp2_test(${more} ${bits} limits limits)
        # S3w has a negative occupied level, or with a constant in F a positive one.
        add_gausslet_mp2_test(${more} ${bits} step-s3w step S3w)
        add_gausslet_mp2_test(${more} ${bits} step-s3w-shifted step S3w 2)
        add_gausslet_mp2_test(${more} ${bits} step-s8n step S8n)
        add_gausslet_mp2_test(${more} ${bits} step-frozen frozen S8n)
        add_gausslet_mp2_test(${more} ${bits} step-refusals refusals)
    endforeach()
    add_gausslet_mp2_test(long 53 step-s3 step S3)
    add_gausslet_mp2_test(heavy 53 step-far far)
    add_gausslet_mp2_test(heavy 53 step-scatter scatter)
    # He at the strength 0.35 with the functions of a Gaussian basis, against mahoqc-mp2.
    add_gausslet_mp2_test(long 53 same same)
    # The same He with one step against the energy of the whole basis.
    add_gausslet_mp2_test(long 53 step-blocks blocks)
    # Coupled cluster with gausslets (G6, part A): derivations, dependencies, and the module against the
    # dense program. The probe has its own exports from mahoqc-gausslet-scf.
    add_test(NAME symbolic-gausslet-cc
             COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_gausslet_cc.py)
    set_tests_properties(symbolic-gausslet-cc PROPERTIES LABELS "G6;gausslet;symbolic" SKIP_RETURN_CODE 77)
    get_target_property(gausslet_cc_links mahoqc_gausslet_cc INTERFACE_LINK_LIBRARIES)
    add_test(NAME gausslet-cc-boundaries COMMAND Python3::Interpreter
             ${CMAKE_SOURCE_DIR}/modules/gausslet_cc/tests/check_module_boundaries.py
             ${CMAKE_SOURCE_DIR} ${gausslet_cc_links})
    set_tests_properties(gausslet-cc-boundaries PROPERTIES LABELS "G6;gausslet")
    # Part C: the judgement on made-up numbers; the reference programs, which need NumPy, in small sets.
    add_test(NAME gausslet-cc-measure-rules COMMAND Python3::Interpreter
             ${CMAKE_SOURCE_DIR}/tools/reference/measure-gausslet-cc.py rules)
    add_test(NAME gausslet-cc-two-electrons COMMAND Python3::Interpreter
             ${CMAKE_SOURCE_DIR}/tools/reference/two-electron-reference.py small)
    set(gausslet_cc_reference_tests gausslet-cc-measure-rules gausslet-cc-two-electrons)
    if(NOT MAHOQC_ENABLE_SANITIZERS) # the programs under test have sanitizer tests of their own
        add_test(NAME gausslet-cc-whole-basis COMMAND Python3::Interpreter
                 ${CMAKE_SOURCE_DIR}/tools/symbolic/cc_gausslet_blocks.py test --programs
                 $<TARGET_FILE_DIR:mahoqc-gausslet-cc>)
        list(APPEND gausslet_cc_reference_tests gausslet-cc-whole-basis)
    endif()
    set_tests_properties(${gausslet_cc_reference_tests} PROPERTIES
                         LABELS "G6;gausslet" SKIP_RETURN_CODE 77)
    # default, heavy (long with sanitizers) or long
    function(add_gausslet_cc_test kind bits name)
        set(is_long FALSE)
        if(kind STREQUAL long OR (kind STREQUAL heavy AND MAHOQC_ENABLE_SANITIZERS))
            set(is_long TRUE)
        endif()
        if(is_long AND NOT MAHOQC_ENABLE_LONG_TESTS)
            return()
        endif()
        set(name gausslet-cc-${bits}-${name})
        add_test(NAME ${name} COMMAND Python3::Interpreter
                 ${CMAKE_SOURCE_DIR}/tools/symbolic/cc_gausslet.py ${ARGN} --bits ${bits}
                 --program $<TARGET_FILE:mahoqc-gausslet-scf> --probe $<TARGET_FILE:test_gausslet_cc>)
        set(labels G6 gausslet)
        if(is_long)
            list(APPEND labels long)
            set_tests_properties(${name} PROPERTIES TIMEOUT 3600)
        endif()
        set_tests_properties(${name} PROPERTIES LABELS "${labels}")
        if(MAHOQC_ENABLE_SANITIZERS) # as for the product basis
            set_tests_properties(${name} PROPERTIES ENVIRONMENT ASAN_OPTIONS=malloc_context_size=1)
        endif()
    endfunction()
    foreach(bits ${gausslet_precisions})
        set(kind heavy)
        if(bits GREATER 53)
            set(kind long)
        endif()
        add_gausslet_cc_test(${kind} ${bits} energy-s3 energy S3)
        add_gausslet_cc_test(${kind} ${bits} energy-s8n energy S8n)
        foreach(set S1 S2 S4) # exports and potentials of thousands of functions
            string(TOLOWER ${set} name)
            if(bits LESS 256) # there they take more than five minutes
                add_gausslet_cc_test(long ${bits} energy-${name} energy ${set})
            endif()
        endforeach()
        add_gausslet_cc_test(${kind} ${bits} residual-s3w residual S3w)
        add_gausslet_cc_test(${kind} ${bits} residual-s8n residual S8n)
        add_gausslet_cc_test(${kind} ${bits} amplitudes-s8n amplitudes S8n)
        add_gausslet_cc_test(${kind} ${bits} special special)
    endforeach()
    add_gausslet_cc_test(heavy 53 scatter scatter)
    add_gausslet_cc_test(long 53 far far)
    # He at the strength 0.5 against recorded values of the whole basis: check 1 of the plan.
    add_gausslet_cc_test(long 53 he he)
    # The solver on small sets: D4 has declared factors, D1 and D2 those of production.
    add_gausslet_rhf_test(default 53 solver-stages stages)
    foreach(bits ${gausslet_precisions})
        set(declared default)
        set(prepared heavy)
        if(bits EQUAL 53)
            set(prepared slow)
        elseif(bits GREATER 53)
            set(declared long)
            set(prepared long)
        endif()
        add_gausslet_rhf_test(${declared} ${bits} solver-dense-d4 dense:D4)
        add_gausslet_rhf_test(${declared} ${bits} solver-inside-d4 inside:D4)
        add_gausslet_rhf_test(${declared} ${bits} solver-outcomes outcomes)
        add_gausslet_rhf_test(${declared} ${bits} solver-starts starts scaled free)
        add_gausslet_rhf_test(${declared} ${bits} solver-limits rises overflow withheld)
        if(NOT MAHOQC_ENABLE_SANITIZERS) # which do not count the bytes in use
            add_gausslet_rhf_test(${declared} ${bits} solver-memory memory)
        endif()
        add_gausslet_rhf_test(${declared} ${bits} solver-refusals refusals)
        set(kind default)
        if(bits EQUAL 256) # with sanitizers the queries take nearly 15 seconds
            set(kind heavy)
        endif()
        add_gausslet_rhf_test(${kind} ${bits} solver-workspace workspace)
        if(bits LESS 113)
            # What depends on rounding, once more with a request for other kernels. OpenBLAS built
            # for several processors can follow it. Other back ends ignore it, and an unknown name
            # gives the usual kernels: a pass alone does not show that a second one was tested.
            add_gausslet_rhf_test(default ${bits} solver-kernel outcomes)
            add_gausslet_rhf_test(default ${bits} solver-kernel-scale scaled rises)
            add_gausslet_rhf_test(default ${bits} solver-kernel-d4 dense:D4)
            foreach(name solver-kernel solver-kernel-scale solver-kernel-d4)
                set_property(TEST gausslet-rhf-${bits}-${name} APPEND PROPERTY
                             ENVIRONMENT OPENBLAS_CORETYPE=Nehalem)
            endforeach()
        endif()
        if(bits GREATER 53) # orthonormality is out of reach only with plain sums in the back end
            add_gausslet_rhf_test(long ${bits} solver-tilted tilted)
        endif()
        if(NOT (bits EQUAL 256 AND MAHOQC_ENABLE_SANITIZERS)) # as for the determinant
            foreach(set 1 2)
                set(kind ${prepared})
                if(bits EQUAL 24 AND set EQUAL 2) # 15 seconds in a Debug build
                    set(kind slow)
                endif()
                add_gausslet_rhf_test(${kind} ${bits} solver-dense-d${set} dense:D${set})
                add_gausslet_rhf_test(${prepared} ${bits} solver-functions-d${set}
                                      start_functions:D${set})
            endforeach()
            add_gausslet_rhf_test(${prepared} ${bits} solver-inside-d2 inside:D2)
        endif()
        if(bits LESS 113)
            foreach(set 1 2 4)
                add_gausslet_rhf_test(long ${bits} solver-sixty-d${set} dense:D${set}:60)
            endforeach()
        endif()
    endforeach()
    foreach(set 1 2 4)
        add_gausslet_rhf_test(long 53 solver-minima-d${set} minima:D${set})
    endforeach()
    add_gausslet_rhf_test(slow 53 solver-second second) # as in the full systems
    add_gausslet_rhf_test(default 53 solver-saddles saddles)
    # The four systems in full size, binary64: each start in one process, then the choice between
    # the solutions, then other positions, orders and starts. Their records belong to the probe and
    # its data; `solver-begin` removes those of others. The names of part E begin with `share`. With sanitizers only the solver runs in full
    # size, with a short sum.
    function(add_gausslet_energy_test name group)
        set(name gausslet-rhf-${name})
        set(fine)
        if(MAHOQC_ENABLE_BINARY128)
            set(fine --fine-line ${CMAKE_BINARY_DIR}/gausslet-line-113.txt)
        endif()
        set(program energies_gausslet.py)
        set(records ${fine} --records ${CMAKE_BINARY_DIR}/gausslet-energies)
        if(group MATCHES "^(rules|small)$") # in a folder of their own
            set(program energies_rules_gausslet.py)
            set(records)
        endif()
        add_test(NAME ${name} COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/${program}
                 $<TARGET_FILE:test_gausslet_scf> --line ${CMAKE_BINARY_DIR}/gausslet-line-53.txt
                 ${records} --group ${group})
        set_tests_properties(${name} PROPERTIES ENVIRONMENT OPENBLAS_NUM_THREADS=1
                             FIXTURES_REQUIRED gausslet_line_53)
        if(MAHOQC_ENABLE_BINARY128) # its content is a part of the run
            set_property(TEST ${name} APPEND PROPERTY FIXTURES_REQUIRED gausslet_line_113)
        endif()
        if(MAHOQC_ENABLE_SANITIZERS) # as for the product basis
            set_property(TEST ${name} APPEND PROPERTY ENVIRONMENT ASAN_OPTIONS=malloc_context_size=1)
        endif()
        if(NOT group MATCHES "^(rules|small)$" OR
           (group STREQUAL small AND CMAKE_BUILD_TYPE STREQUAL Debug))
            set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT 1800)
        endif()
        if(NOT group MATCHES "^(begin|rules|small)$")
            set_property(TEST ${name} APPEND PROPERTY FIXTURES_REQUIRED gausslet_energies_run)
        endif()
        foreach(property ${ARGN}) # NAME=VALUE
            string(REPLACE "=" ";" property ${property})
            set_property(TEST ${name} APPEND PROPERTY ${property})
        endforeach()
    endfunction()
    add_gausslet_energy_test(share-conditions rules)
    if(MAHOQC_ENABLE_LONG_TESTS OR NOT CMAKE_BUILD_TYPE STREQUAL Debug)
        add_gausslet_energy_test(share-small small)
    endif()
    set(gausslet_measured FALSE) # the measurements of parts D and E, as in part C of G2
    if(MAHOQC_ENABLE_LONG_TESTS AND MAHOQC_ENABLE_BINARY128 AND NOT MAHOQC_ENABLE_SANITIZERS AND
       CMAKE_BUILD_TYPE STREQUAL Release)
        set(gausslet_measured TRUE)
    endif()
    if(MAHOQC_ENABLE_SANITIZERS)
        add_gausslet_rhf_test(long 53 solver-larger larger)
    elseif(MAHOQC_ENABLE_LONG_TESTS)
        add_gausslet_energy_test(53-solver-begin begin FIXTURES_SETUP=gausslet_energies_run)
        foreach(system He H2 Be LiH)
            string(TOLOWER ${system} label)
            set(starts S1 S2)
            if(system STREQUAL Be) # five draws, all of them run
                list(APPEND starts S3.5 S3.6 S3.7 S3.8 S3.9)
            elseif(system STREQUAL LiH)
                list(APPEND starts S3)
            endif()
            list(JOIN starts "," all)
            foreach(strength 0.28 0.35)
                string(REPLACE "0." "0" size ${strength})
                set(energy gausslet_rhf_${label}_${size})
                foreach(start ${starts})
                    string(TOLOWER ${start} number)
                    string(REPLACE "." "-" number ${number})
                    add_gausslet_energy_test(53-solver-${label}-${size}-${number}
                                             start:${system}:${strength}:${start} COST=1000
                                             FIXTURES_SETUP=${energy})
                endforeach()
                add_gausslet_energy_test(53-solver-${label}-${size}-choice
                                         choice:${system}:${strength}:${all} COST=900
                                         FIXTURES_REQUIRED=${energy}
                                         FIXTURES_SETUP=${energy}_choice)
                if(NOT gausslet_measured)
                    continue()
                endif()
                # The further energies of part E (S1 and S2), with the curvature of the point.
                set(energies finer margin spacing)
                if(strength STREQUAL 0.28)
                    list(APPEND energies tolerance range node halo window transfer joint)
                endif()
                foreach(other ${energies})
                    set(solutions ${energy}_${other})
                    set(needed)
                    if(other STREQUAL joint) # the arrays, compared with those of the point
                        set(needed FIXTURES_REQUIRED=${energy} FIXTURES_REQUIRED=${energy}_pieces)
                    endif()
                    foreach(start S1 S2)
                        string(TOLOWER ${start} number)
                        add_gausslet_energy_test(share-start-${label}-${size}-${other}-${number}
                                                 start:${system}:${strength}:${start}:${other}
                                                 COST=1000 FIXTURES_SETUP=${solutions} ${needed})
                    endforeach()
                    add_gausslet_energy_test(share-choice-${label}-${size}-${other}
                                             choice:${system}:${strength}:S1,S2:${other} COST=900
                                             FIXTURES_REQUIRED=${solutions}
                                             FIXTURES_REQUIRED=${energy}
                                             FIXTURES_REQUIRED=${energy}_choice ${needed}
                                             FIXTURES_SETUP=gausslet_energies)
                endforeach()
                set_property(TEST gausslet-rhf-53-solver-${label}-${size}-choice APPEND PROPERTY
                             FIXTURES_SETUP gausslet_energies)
            endforeach()
            if(NOT gausslet_measured)
                continue()
            endif()
            # The finer preparation in binary128: so many processes, each with every so many-th term
            # of the sum, by the time of one term (two axes for the molecules).
            set(pieces 8)
            if(system STREQUAL H2)
                set(pieces 20)
            elseif(system STREQUAL LiH)
                set(pieces 24)
            endif()
            math(EXPR last "${pieces} - 1")
            foreach(piece RANGE ${last})
                add_gausslet_energy_test(share-piece-${label}-${piece}
                                         piece:${system}:0.28:${piece} COST=3000
                                         FIXTURES_SETUP=gausslet_rhf_${label}_028_pieces)
            endforeach()
            add_gausslet_energy_test(share-screen-${label} screen:${system})
        endforeach()
        foreach(case x y order translation rotation reflection)
            set(system lih)
            if(case STREQUAL reflection)
                set(system h2)
            endif()
            add_gausslet_energy_test(53-solver-${case} variant:${case}
                                     FIXTURES_REQUIRED=gausslet_rhf_${system}_035
                                     FIXTURES_REQUIRED=gausslet_rhf_${system}_035_choice)
        endforeach()
        add_gausslet_energy_test(53-solver-repeat repeat PROCESSORS=4
                                 FIXTURES_REQUIRED=gausslet_rhf_h2_035
                                 FIXTURES_REQUIRED=gausslet_rhf_h2_035_choice)
    endif()
    # The error of the diagonal rule and the relaxation for the orbitals of part B (part D), with
    # the programs of part C of G2. The measurements need binary128 and a Release build, as there.
    # They take the evidence for the rules from the records of G2. The starts of part B and the
    # choice are made again here by its program, so that they have records of the same run.
    # `begin` removes the records of other probes.
    function(add_gausslet_diagonal_test name group)
        set(wide 53)
        if(MAHOQC_ENABLE_BINARY128)
            set(wide 113)
        endif()
        set(name gausslet-rhf-diagonal-${name})
        add_test(NAME ${name} COMMAND Python3::Interpreter
                 ${CMAKE_SOURCE_DIR}/tools/symbolic/relax_gausslet.py
                 $<TARGET_FILE:test_gausslet_complete> --open $<TARGET_FILE:test_gausslet_open>
                 --scf $<TARGET_FILE:test_gausslet_scf>
                 --line ${CMAKE_BINARY_DIR}/gausslet-line-53.txt
                 --stored ${CMAKE_SOURCE_DIR}/modules/gausslet/tests/pair_panels.json
                 --records ${CMAKE_BINARY_DIR}/gausslet-diagonal
                 --previous ${CMAKE_BINARY_DIR}/gausslet-complete --wide ${wide} --group ${group})
        set(fixtures gausslet_line_53)
        if(NOT group STREQUAL begin)
            list(APPEND fixtures gausslet_diagonal_run)
        endif()
        set_tests_properties(${name} PROPERTIES ENVIRONMENT OPENBLAS_NUM_THREADS=1
                             FIXTURES_REQUIRED "${fixtures}")
        if(MAHOQC_ENABLE_SANITIZERS) # as for the product basis
            set_property(TEST ${name} APPEND PROPERTY ENVIRONMENT ASAN_OPTIONS=malloc_context_size=1)
        endif()
        if(NOT group MATCHES "^(begin|rules|small:[DG])$")
            set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT 1800)
        endif()
        foreach(property ${ARGN}) # NAME=VALUE
            string(REPLACE "=" ";" property ${property})
            set_property(TEST ${name} APPEND PROPERTY ${property})
        endforeach()
    endfunction()
    add_gausslet_diagonal_test(begin begin FIXTURES_SETUP=gausslet_diagonal_run)
    add_gausslet_diagonal_test(rules rules FIXTURES_SETUP=gausslet_diagonal_checks)
    add_gausslet_diagonal_test(small-d small:D FIXTURES_SETUP=gausslet_diagonal_checks)
    add_gausslet_diagonal_test(small-g small:G FIXTURES_SETUP=gausslet_diagonal_checks)
    if(MAHOQC_ENABLE_LONG_TESTS AND MAHOQC_ENABLE_BINARY128 AND NOT MAHOQC_ENABLE_SANITIZERS AND
       CMAKE_BUILD_TYPE STREQUAL Release)
        # The set of 18 functions against the panels of G2, and the minimum for 1 and 2 orbitals.
        foreach(group elements minimum:1 minimum:2)
            string(REPLACE ":" "-" name ${group})
            add_gausslet_diagonal_test(${name} ${group} COST=400
                                       FIXTURES_SETUP=gausslet_diagonal_checks
                                       FIXTURES_REQUIRED=gausslet_complete_checks)
        endforeach()
        foreach(system He H2 Be LiH)
            string(TOLOWER ${system} label)
            set(integrals sum)
            set(products 00)
            set(starts S1 S2)
            if(system MATCHES Be|LiH)
                set(integrals sum 00 01 11)
                set(products 00 01 11)
            endif()
            if(system STREQUAL Be)
                list(APPEND starts S3.5 S3.6 S3.7 S3.8 S3.9)
            elseif(system STREQUAL LiH)
                list(APPEND starts S3)
            endif()
            foreach(strength 0.28 0.35)
                string(REPLACE "0." "0" size ${strength})
                set(orbitals gausslet_diagonal_orbitals_${label}_${size})
                set(records gausslet_diagonal_${label}_${size})
                set(solutions gausslet_diagonal_starts_${label}_${size})
                foreach(start ${starts})
                    string(TOLOWER ${start} number)
                    string(REPLACE "." "-" number ${number})
                    add_gausslet_diagonal_test(start-${label}-${size}-${number}
                                               start:${system}:${strength}:${start} COST=2000
                                               FIXTURES_SETUP=${solutions})
                endforeach()
                add_gausslet_diagonal_test(choice-${label}-${size} choice:${system}:${strength}
                                           COST=2000 FIXTURES_REQUIRED=${solutions}
                                           FIXTURES_SETUP=${orbitals}_choice)
                add_gausslet_diagonal_test(orbitals-${label}-${size} orbitals:${system}:${strength}
                                           COST=2000 FIXTURES_REQUIRED=${solutions}
                                           FIXTURES_REQUIRED=${orbitals}_choice
                                           FIXTURES_SETUP=${orbitals})
                foreach(integral ${integrals})
                    foreach(piece steps coarse panels sizes samples)
                        add_gausslet_diagonal_test(
                            share-${label}-${size}-${integral}-${piece}
                            share:${system}:${strength}:${integral}:${piece} COST=1000
                            FIXTURES_REQUIRED=${orbitals} FIXTURES_SETUP=${records})
                    endforeach()
                endforeach()
                set(runs)
                foreach(product ${products})
                    list(APPEND runs ${product}:fine:0)
                    if(system STREQUAL LiH AND strength STREQUAL 0.28) # half of the terms each
                        list(APPEND runs ${product}:fine:1)
                    endif()
                endforeach()
                if(system STREQUAL He AND strength STREQUAL 0.28)
                    list(APPEND runs 00:coarse:0)
                endif()
                foreach(run ${runs})
                    string(REPLACE ":" "-" name open-${label}-${size}-${run})
                    add_gausslet_diagonal_test(${name} open:${system}:${strength}:${run} COST=1000
                                               FIXTURES_REQUIRED=${orbitals}
                                               FIXTURES_SETUP=${records})
                endforeach()
                add_gausslet_diagonal_test(total-${label}-${size} total:${system}:${strength}
                                           FIXTURES_SETUP=gausslet_diagonal_totals
                                           FIXTURES_REQUIRED=${orbitals}
                                           FIXTURES_REQUIRED=${records}
                                           FIXTURES_REQUIRED=gausslet_diagonal_checks
                                           FIXTURES_REQUIRED=gausslet_complete_checks
                                           FIXTURES_REQUIRED=gausslet_complete_rules_${label}_${size})
            endforeach()
        endforeach()
    endif()
    # Reference energies of the physical problem (part C): route 1 with the sizes of the plan and
    # with every change of them, route 2 with its three sizes, one process each. Every run leaves a
    # record. `accept` needs all records of a system and evaluates every check of the plan again.
    function(add_gausslet_reference_test kind name group)
        if(kind STREQUAL long AND NOT MAHOQC_ENABLE_LONG_TESTS)
            return()
        endif()
        set(name gausslet-rhf-reference-${name})
        add_test(NAME ${name} COMMAND Python3::Interpreter
                 ${CMAKE_SOURCE_DIR}/tools/symbolic/reference_gausslet.py
                 --route1 $<TARGET_FILE:test_gausslet_reference_charges>
                 --route2 $<TARGET_FILE:test_gausslet_reference_projection>
                 --scf $<TARGET_FILE:mahoqc-scf>
                 --records ${CMAKE_BINARY_DIR}/gausslet-reference ${group})
        set(environment OPENBLAS_NUM_THREADS=1)
        if(MAHOQC_ENABLE_SANITIZERS) # as for the product basis
            list(APPEND environment ASAN_OPTIONS=malloc_context_size=1)
        endif()
        set_tests_properties(${name} PROPERTIES ENVIRONMENT "${environment}")
        if(kind STREQUAL long)
            set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT 1800)
        endif()
        foreach(property ${ARGN}) # NAME=VALUE
            string(REPLACE "=" ";" property ${property})
            set_property(TEST ${name} APPEND PROPERTY ${property})
        endforeach()
    endfunction()
    add_gausslet_reference_test(default rules rules)
    foreach(system He Be H2 LiH)
        string(TOLOWER ${system} label)
        add_gausslet_reference_test(default rules-${label} rules:${system})
    endforeach()
    add_gausslet_reference_test(default refusals refusals:H2)
    add_gausslet_reference_test(default refusals-2 refusals:H2:2)
    foreach(system He Be H2 LiH)
        string(TOLOWER ${system} label)
        set(changes halved radial-up radial-down decay-up decay-down order-up order-down outer-up
                    outer-down together-up together-down)
        set(checks changes published one-electron)
        set(records gausslet_reference_${label})
        add_gausslet_reference_test(default integrals-${label} integrals:${system}:1:53
                                    FIXTURES_SETUP=${records}_integrals)
        add_gausslet_reference_test(default integrals-${label}-2 integrals:${system}:2
                                    FIXTURES_SETUP=${records}_integrals)
        add_gausslet_reference_test(long second-${label}-base second:${system} COST=600
                                    FIXTURES_SETUP=${records}_2 FIXTURES_SETUP=${records}_2_base)
        foreach(run smaller nodes)
            add_gausslet_reference_test(long second-${label}-${run} second:${system}:${run}
                                        COST=600 FIXTURES_SETUP=${records}_2)
        endforeach()
        add_gausslet_reference_test(long one-electron-${label}-2 one-electron:${system}:2
                                    FIXTURES_REQUIRED=${records}_2_base)
        if(system MATCHES "^(He|Be)$")
            add_gausslet_reference_test(default gaussian-${label} gaussian:${system}
                                        FIXTURES_SETUP=${records}_gaussian)
            if(NOT MAHOQC_ENABLE_BINARY128) # their solutions need it
                continue()
            endif()
            add_gausslet_reference_test(default integrals-${label}-113 integrals:${system}:1:113
                                        FIXTURES_SETUP=${records}_integrals)
            list(APPEND checks virial)
        else()
            # LiH needs 1.42 GiB, with sanitizers 2.0, above the limit of the plan for one test. It
            # does not run there (owner decision, 2026-12-29).
            if(NOT (system STREQUAL LiH AND MAHOQC_ENABLE_SANITIZERS))
                add_gausslet_reference_test(long gaussian-${label} gaussian:${system} COST=500
                                            FIXTURES_SETUP=${records}_gaussian)
            endif()
            list(APPEND changes angular-up angular-down nodes-up nodes-down largest-up largest-down)
        endif()
        set(cost 10)
        if(system STREQUAL LiH)
            set(cost 500)
        endif()
        add_gausslet_reference_test(long solve-${label}-base solve:${system} COST=${cost}
                                    FIXTURES_SETUP=${records} FIXTURES_SETUP=${records}_base)
        foreach(change ${changes})
            add_gausslet_reference_test(long solve-${label}-${change} solve:${system}:${change}
                                        COST=${cost} FIXTURES_SETUP=${records})
        endforeach()
        foreach(check ${checks})
            set(needed ${records})
            if(check STREQUAL one-electron)
                set(needed ${records}_base)
            endif()
            add_gausslet_reference_test(long ${check}-${label} ${check}:${system}
                                        FIXTURES_REQUIRED=${needed})
        endforeach()
        set(needed FIXTURES_REQUIRED=${records} FIXTURES_REQUIRED=${records}_2
                   FIXTURES_REQUIRED=${records}_integrals)
        if(system STREQUAL LiH AND MAHOQC_ENABLE_SANITIZERS) # accepts nothing
            add_gausslet_reference_test(long compare-${label} compare:${system} ${needed})
        else()
            add_gausslet_reference_test(long accept-${label} accept:${system} ${needed}
                                        FIXTURES_REQUIRED=${records}_gaussian
                                        FIXTURES_SETUP=gausslet_reference_accepted)
        endif()
    endforeach()
    # The shares of the error (part E). `table` is the only place where an energy of the gausslet
    # line meets a reference energy. It reads the records of the energies above, of part D and of
    # part C by the programs that wrote them.
    function(add_gausslet_share_test name group)
        set(name gausslet-rhf-share-${name})
        add_test(NAME ${name} COMMAND Python3::Interpreter
                 ${CMAKE_SOURCE_DIR}/tools/symbolic/share_gausslet.py
                 --scf $<TARGET_FILE:test_gausslet_scf>
                 --complete $<TARGET_FILE:test_gausslet_complete>
                 --open $<TARGET_FILE:test_gausslet_open>
                 --route1 $<TARGET_FILE:test_gausslet_reference_charges>
                 --route2 $<TARGET_FILE:test_gausslet_reference_projection>
                 --program $<TARGET_FILE:mahoqc-scf>
                 --line ${CMAKE_BINARY_DIR}/gausslet-line-53.txt
                 --fine-line ${CMAKE_BINARY_DIR}/gausslet-line-113.txt
                 --stored ${CMAKE_SOURCE_DIR}/modules/gausslet/tests/pair_panels.json
                 --energies ${CMAKE_BINARY_DIR}/gausslet-energies
                 --relaxed ${CMAKE_BINARY_DIR}/gausslet-diagonal
                 --previous ${CMAKE_BINARY_DIR}/gausslet-complete
                 --reference ${CMAKE_BINARY_DIR}/gausslet-reference
                 --records ${CMAKE_BINARY_DIR}/gausslet-shares --group ${group})
        set_tests_properties(${name} PROPERTIES ENVIRONMENT OPENBLAS_NUM_THREADS=1
                             FIXTURES_REQUIRED gausslet_line_53)
        if(NOT group STREQUAL "rules")
            set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT 1800)
        endif()
        foreach(property ${ARGN}) # NAME=VALUE
            string(REPLACE "=" ";" property ${property})
            set_property(TEST ${name} APPEND PROPERTY ${property})
        endforeach()
    endfunction()
    add_gausslet_share_test(rules rules FIXTURES_SETUP=gausslet_share_rules)
    if(gausslet_measured)
        add_gausslet_share_test(begin begin FIXTURES_SETUP=gausslet_share_run)
        foreach(system He H2 Be LiH)
            string(TOLOWER ${system} label)
            add_gausslet_share_test(metric-${label} metric:${system} COST=500
                                    FIXTURES_REQUIRED=gausslet_share_run
                                    FIXTURES_REQUIRED=gausslet_diagonal_run
                                    FIXTURES_REQUIRED=gausslet_diagonal_orbitals_${label}_028
                                    FIXTURES_REQUIRED=gausslet_diagonal_orbitals_${label}_028_choice
                                    FIXTURES_REQUIRED=gausslet_diagonal_starts_${label}_028
                                    FIXTURES_SETUP=gausslet_share_metric)
        endforeach()
        add_gausslet_share_test(table table FIXTURES_REQUIRED=gausslet_share_run
                                FIXTURES_REQUIRED=gausslet_share_rules
                                FIXTURES_REQUIRED=gausslet_share_metric
                                FIXTURES_REQUIRED=gausslet_energies_run
                                FIXTURES_REQUIRED=gausslet_energies
                                FIXTURES_REQUIRED=gausslet_diagonal_totals
                                FIXTURES_REQUIRED=gausslet_reference_accepted)
    endif()
    set(gausslet_line ${CMAKE_SOURCE_DIR}/tools/symbolic/orthogonalize_gausslet.py
        ${CMAKE_SOURCE_DIR}/modules/gausslet/tests/isolators.json
        $<TARGET_FILE:test_gausslet_line> --precisions)
    add_test(NAME gausslet-line-contracts
             COMMAND Python3::Interpreter ${gausslet_line} ${gausslet_precisions} --contracts)
    if(MAHOQC_ENABLE_MPFR)
        # One precision each to keep the tests short.
        foreach(line "W212" "W432 W432" "W872 W652 W432")
            string(REPLACE " " "-" name gausslet-line-${line})
            separate_arguments(line)
            list(LENGTH line stages)
            foreach(bits ${gausslet_precisions})
                set(arguments ${gausslet_line} ${bits} --line ${line})
                if(bits EQUAL 256 OR (stages EQUAL 2 AND bits EQUAL 113) OR
                   (stages EQUAL 3 AND NOT bits EQUAL 24))
                    add_gausslet_heavy_test(${name}-${bits} ${arguments})
                else()
                    add_test(NAME ${name}-${bits} COMMAND Python3::Interpreter ${arguments})
                endif()
            endforeach()
        endforeach()
        if(MAHOQC_ENABLE_LONG_TESTS)
            foreach(ratio 3/4 1 5/4)
                foreach(group single wide mixed high)
                    string(REPLACE "/" "-" name gausslet-line-long-${ratio}-${group})
                    add_test(NAME ${name} COMMAND Python3::Interpreter ${gausslet_line}
                             ${gausslet_precisions} --long ${ratio} --group ${group})
                    set_tests_properties(${name} PROPERTIES LABELS long TIMEOUT 7200)
                endforeach()
            endforeach()
        endif()
    endif()
    set(gausslet_measure ${CMAKE_SOURCE_DIR}/tools/symbolic/measure_gausslet.py
        ${CMAKE_SOURCE_DIR}/modules/gausslet/tests/isolators.json
        $<TARGET_FILE:test_gausslet_measure>)
    if(MAHOQC_ENABLE_MPFR)
        list(APPEND gausslet_measure --line-probe $<TARGET_FILE:test_gausslet_line>)
    endif()
    foreach(bits ${gausslet_precisions})
        set(parts operations)
        if(NOT bits EQUAL 24) # too short for the brackets of single charges
            list(APPEND parts components)
        endif()
        set(arguments ${gausslet_measure} --precisions ${bits} --contracts)
        if(bits EQUAL 256)
            add_gausslet_heavy_test(gausslet-measure-contracts-${bits} ${arguments} basic)
            add_gausslet_heavy_test(gausslet-measure-contracts-${bits}-operations
                                    ${arguments} ${parts})
        else()
            add_test(NAME gausslet-measure-contracts-${bits}
                     COMMAND Python3::Interpreter ${arguments} basic)
            add_test(NAME gausslet-measure-contracts-${bits}-operations
                     COMMAND Python3::Interpreter ${arguments} ${parts})
        endif()
    endforeach()
    # Every charged error term, moved inside its declared size.
    foreach(part truncations values records smooth locality)
        add_test(NAME gausslet-measure-contracts-53-${part} COMMAND Python3::Interpreter
                 ${gausslet_measure} --precisions 53 --contracts ${part})
    endforeach()
    set(gausslet_wide ${gausslet_precisions})
    list(REMOVE_ITEM gausslet_wide 24 53)
    if(MAHOQC_ENABLE_MPFR)
        # Refusals of a line that exceeds its budgets, and resolved small
        # defects: both need the guarded preparation of part C.
        add_test(NAME gausslet-measure-contracts-53-refusals COMMAND Python3::Interpreter
                 ${gausslet_measure} --precisions 53 --contracts refusals)
        foreach(ratio 3/4 1 5/4)
            string(REPLACE "/" "-" name gausslet-measure-guard-${ratio})
            add_gausslet_heavy_test(${name} ${gausslet_measure} --guard --ratio ${ratio})
        endforeach()
        list(APPEND gausslet_wide 512) # repeats the goal of 256 bits
    endif()
    foreach(line W212 W432)
        foreach(bits 24 53)
            add_test(NAME gausslet-measure-${line}-${bits} COMMAND Python3::Interpreter
                     ${gausslet_measure} --precisions ${bits} --line ${line})
        endforeach()
        # One group each to keep the tests short; neighboring precisions from
        # 113 on are compared directly.
        if(gausslet_wide)
            foreach(group values records fit smooth locality)
                set(name gausslet-measure-${line}-${group})
                set(arguments ${gausslet_measure} --precisions ${gausslet_wide} --line ${line}
                    --groups ${group})
                if(MAHOQC_ENABLE_MPFR)
                    add_gausslet_heavy_test(${name} ${arguments})
                else()
                    add_test(NAME ${name} COMMAND Python3::Interpreter ${arguments})
                endif()
            endforeach()
        endif()
    endforeach()
    if(MAHOQC_ENABLE_LONG_TESTS AND MAHOQC_ENABLE_MPFR)
        # The whole grid: every line, width, precision and spacing, and the
        # 256-bit goal at 512 and 1024 bits, one group in one test. Then the
        # references of every case at twice the bits and half the mesh.
        foreach(ratio 3/4 1 5/4)
            foreach(line "W212" "W220" "W432" "W440" "W652" "TypeI6" "W660" "W872" "W432 W432"
                    "W432 W652" "W652 W432" "W872 W652 W432" "W432 W652 W872")
                string(REGEX REPLACE "[ /]" "-" name "gausslet-measure-long-${ratio}-${line}")
                separate_arguments(line)
                foreach(group values records fit smooth locality)
                    add_test(NAME ${name}-${group} COMMAND Python3::Interpreter
                             ${gausslet_measure} --precisions ${gausslet_precisions} 512 1024
                             --full --ratio ${ratio} --line ${line} --groups ${group})
                    set_tests_properties(${name}-${group} PROPERTIES LABELS long TIMEOUT 1800)
                endforeach()
                add_test(NAME ${name}-reference COMMAND Python3::Interpreter ${gausslet_measure}
                         --reference --ratio ${ratio} --line ${line})
                set_tests_properties(${name}-reference PROPERTIES LABELS long TIMEOUT 1800)
            endforeach()
        endforeach()
    endif()
    if(MAHOQC_ENABLE_SANITIZERS)
        # Recursive sums give each MPFR allocation its own call stack. Complete
        # stacks took 12 GiB and most of the time; the checks are the same.
        get_property(measure_tests DIRECTORY PROPERTY TESTS)
        list(FILTER measure_tests INCLUDE REGEX "^gausslet-measure-")
        set_tests_properties(${measure_tests} PROPERTIES
                             ENVIRONMENT ASAN_OPTIONS=malloc_context_size=1)
    endif()
    execute_process(COMMAND "${Python3_EXECUTABLE}" -c "from mpmath import mp"
                    RESULT_VARIABLE mpmath_status ERROR_QUIET)
    if(NOT mpmath_status STREQUAL "0")
        message(WARNING "Registered M4 tests require mpmath, unavailable in ${Python3_EXECUTABLE}. "
                        "Install mpmath or configure with -DPython3_EXECUTABLE=/path/to/python3. "
                        "These tests will fail, not skip, without it.")
    endif()
    add_test(
        NAME repository-policy
        COMMAND ${CMAKE_SOURCE_DIR}/tools/check-repository-policy.sh
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    add_test(
        NAME doc-link-checker-tests
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_doc_links.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    add_test(
        NAME scalar-rules-checker-tests
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_scalar_rules.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    add_test(
        NAME scalar-rules
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/check-scalar-rules.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    add_test(
        NAME compile-flags
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/check-compile-flags.py ${CMAKE_BINARY_DIR}
    )
    # The symbolic and exact verification of the derivations of the system
    # module (docs/verification/system.md, "Mathematical correctness"). It
    # needs SymPy and exits with status 77, reported as skipped, without it.
    add_test(
        NAME symbolic-system
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_system.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    set_tests_properties(symbolic-system PROPERTIES LABELS "M1;system;symbolic" SKIP_RETURN_CODE 77)
    # The symbolic verification of the derivations of milestone M2
    # (docs/verification/basis.md and docs/verification/integrals.md,
    # "Mathematical correctness"); skipped without SymPy (or mpmath).
    add_test(
        NAME symbolic-gaussian-basis
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_gaussian_basis.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    set_tests_properties(symbolic-gaussian-basis PROPERTIES LABELS "M2;basis;symbolic" SKIP_RETURN_CODE 77)
    add_test(
        NAME symbolic-boys
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_boys.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    # It runs its five transformations in three worker processes (WORKERS there).
    set_tests_properties(symbolic-boys PROPERTIES LABELS "M2;integrals;symbolic" SKIP_RETURN_CODE 77
                         PROCESSORS 3)
    add_test(
        NAME symbolic-hermite
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_hermite.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    set_tests_properties(symbolic-hermite PROPERTIES LABELS "M2;integrals;symbolic" SKIP_RETURN_CODE 77)
    add_test(
        NAME symbolic-integrals
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_integrals.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    set_tests_properties(symbolic-integrals PROPERTIES LABELS "M2;integrals;symbolic" SKIP_RETURN_CODE 77)
    add_test(NAME symbolic-rhf
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_rhf.py)
    set_tests_properties(symbolic-rhf PROPERTIES LABELS "M3;scf;symbolic" SKIP_RETURN_CODE 77)
    add_test(NAME symbolic-uhf
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_uhf.py)
    set_tests_properties(symbolic-uhf PROPERTIES LABELS "M3;scf;symbolic" SKIP_RETURN_CODE 77)
    add_test(NAME symbolic-rohf
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_rohf.py)
    set_tests_properties(symbolic-rohf PROPERTIES LABELS "M3;scf;symbolic" SKIP_RETURN_CODE 77)
    # The metric step after M9: rounding errors of the retained frame and of
    # the actions in it (SCF-TR-001 to 006, SYM-TR-001 to 003).
    add_test(NAME symbolic-metric
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_metric.py)
    set_tests_properties(symbolic-metric PROPERTIES LABELS "M3;M4;scf;symmetry;symbolic"
                         SKIP_RETURN_CODE 77)
    # The symbolic verification of the derivative integrals of milestone M5
    # part A (docs/verification/gradients.md, "Mathematical correctness").
    add_test(NAME symbolic-derivative-integrals
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_derivative_integrals.py)
    set_tests_properties(symbolic-derivative-integrals PROPERTIES LABELS "M5;integrals;symbolic"
                         SKIP_RETURN_CODE 77)
    # The symbolic verification of the Hartree-Fock gradient derivation of
    # milestone M5 part B (GRD-TR-001 to GRD-TR-003).
    add_test(NAME symbolic-hf-gradient
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_hf_gradient.py)
    set_tests_properties(symbolic-hf-gradient PROPERTIES LABELS "M5;scf_gradient;symbolic"
                         SKIP_RETURN_CODE 77)
    # The symbolic verification of the trust-region BFGS derivation of
    # milestone M5 part C (OPT-TR-001 to OPT-TR-005).
    add_test(NAME symbolic-frequencies COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_frequencies.py)
    set_tests_properties(symbolic-frequencies PROPERTIES LABELS "M5;frequencies;symbolic" SKIP_RETURN_CODE 77)
    add_test(NAME isotope-data COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/check-isotope-data.py)
    set_tests_properties(isotope-data PROPERTIES LABELS "M5;system;frequencies")
    add_test(NAME symbolic-optimization
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_optimization.py)
    set_tests_properties(symbolic-optimization PROPERTIES LABELS "M5;optimization;symbolic"
                         SKIP_RETURN_CODE 77)
    # Occupied-first quarter transformations (M6 part A, MP2-TR-003).
    add_test(NAME symbolic-mp2-transform
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_mp2.py)
    set_tests_properties(symbolic-mp2-transform PROPERTIES LABELS "M6;posthf;symbolic"
                         SKIP_RETURN_CODE 77)
    # Second-order energy of an ROHF determinant (M10 part A0, MP2-TR-005 to 012).
    add_test(NAME symbolic-rohf-mp2
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_rohf_mp2.py)
    set_tests_properties(symbolic-rohf-mp2 PROPERTIES LABELS "M10;posthf;symbolic")
    # Unrelaxed densities of the second-order energy (M10 part A, MPG-TR-001 to 008).
    add_test(NAME symbolic-mp2-densities
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_mp2_densities.py)
    set_tests_properties(symbolic-mp2-densities PROPERTIES LABELS "M10;posthf;symbolic")
    # Density matrices of orders one and two as derivatives of the energy (M10 part D, MPG-TR-009 to 016).
    add_test(NAME symbolic-mp2-density-matrices
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_mp2_density_matrices.py)
    set_tests_properties(symbolic-mp2-density-matrices PROPERTIES LABELS "M10;posthf;symbolic")
    # Orbital response and energy-weighted density (M10 part B, RSP-TR-001 to 008).
    add_test(NAME symbolic-orbital-response
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_orbital_response.py)
    set_tests_properties(symbolic-orbital-response PROPERTIES LABELS "M10;response_gradient;symbolic")
    # Orbital response of an ROHF determinant (M10 part B2, RSP-TR-009 to 017).
    # Four tests, because of the run time: the equations at a stationary determinant, those at a residual and for a
    # closed shell, and the derivative for a coordinate (RSP-TR-013) with up to five and with six orbitals.
    foreach(part response residual derivative derivative-six)
        add_test(NAME symbolic-rohf-${part}
            COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_rohf_response.py ${part})
        set_tests_properties(symbolic-rohf-${part} PROPERTIES LABELS "M10;response_gradient;symbolic")
    endforeach()
    # Gradient over basis functions (M10 part C, RSP-TR-018 to 023): the weights and their sums; families of
    # determinants, torque and forces.
    foreach(part weights families)
        add_test(NAME symbolic-correlated-${part}
            COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_correlated_gradient.py ${part})
        set_tests_properties(symbolic-correlated-${part} PROPERTIES LABELS "M10;response_gradient;scf_gradient;symbolic")
    endforeach()
    # Correlated energies along a path of geometries (M10 part E, PTH-TR-001 to 005).
    add_test(NAME symbolic-correlated-paths
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_correlated_paths.py)
    set_tests_properties(symbolic-correlated-paths PROPERTIES LABELS "M10;scf_gradient;symbolic")
    # Multipliers and densities of CCSD (M11 part A, CCG-TR-001 to 007).
    add_test(NAME symbolic-cc-multipliers
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_cc_multipliers.py)
    set_tests_properties(symbolic-cc-multipliers PROPERTIES LABELS "M11;cc;symbolic")
    # Contributions of the triples correction to a derivative (M11 part A, CCG-TR-008 to 012).
    add_test(NAME symbolic-cc-triples-gradient
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_cc_triples_gradient.py)
    set_tests_properties(symbolic-cc-triples-gradient PROPERTIES LABELS "M11;cc;symbolic")
    # Response, gradient and density matrices of coupled cluster (M11 part A, CCG-TR-013 to 020). Three tests,
    # because of the run time: response and total derivative; matrices and weights; corrected energy.
    add_test(NAME symbolic-cc-gradient-derivative
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_cc_gradient.py --only 13 14)
    add_test(NAME symbolic-cc-gradient-matrices
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_cc_gradient.py --only 15 17 18 19 20)
    add_test(NAME symbolic-cc-gradient-energy
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_cc_gradient.py --only 16)
    set_tests_properties(symbolic-cc-gradient-derivative symbolic-cc-gradient-matrices symbolic-cc-gradient-energy
                         PROPERTIES LABELS "M11;cc;response_gradient;symbolic")
    # Linear solver by minimum residuals (M10 part B, MNR-TR-001 to 006).
    add_test(NAME symbolic-minimum-residuals
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_minimum_residuals.py)
    set_tests_properties(symbolic-minimum-residuals PROPERTIES LABELS "M10;linalg;symbolic")
    # The exact verification of the M7 derivation except the angular-momentum
    # transformations (docs/verification/ci.md, "Mathematical checks"); the
    # long variant extends the exhaustive multiplet counts to ten open shells.
    add_test(NAME symbolic-ci
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_ci.py)
    set_tests_properties(symbolic-ci PROPERTIES LABELS "M7;ci;symbolic" SKIP_RETURN_CODE 77)
    if(MAHOQC_ENABLE_LONG_TESTS)
        add_test(NAME symbolic-ci-long
            COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_ci.py --long)
        set_tests_properties(symbolic-ci-long PROPERTIES LABELS "M7;ci;symbolic;long"
                             SKIP_RETURN_CODE 77 TIMEOUT 3600)
    endif()
    # The independent integral oracles of milestone M2 and their cross-checks
    # (docs/verification/integrals.md, "Independent oracles"): the quick mode
    # (two worker processes, a few minutes) and the full mode (six worker
    # processes, most of an hour); skipped without SymPy or mpmath. They check
    # the oracles, which the test generator also cross-checks on every value it
    # writes. Both are long checks, registered only with
    # MAHOQC_ENABLE_LONG_TESTS and labelled `long`.
    if(MAHOQC_ENABLE_LONG_TESTS)
        add_test(
            NAME integral-oracles-selfcheck
            COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/reference/integral-oracles.py
                    --self-check --quick --jobs 2
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        )
        set_tests_properties(integral-oracles-selfcheck PROPERTIES
            LABELS "M2;integrals;oracle;long" SKIP_RETURN_CODE 77 PROCESSORS 2 TIMEOUT 3600)
        add_test(
            NAME integral-oracles-selfcheck-full
            COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/reference/integral-oracles.py
                    --self-check --jobs 6
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        )
        set_tests_properties(integral-oracles-selfcheck-full PROPERTIES
            LABELS "M2;integrals;oracle;long" SKIP_RETURN_CODE 77 PROCESSORS 6 TIMEOUT 10800)
        # The test of the Boys function on the full grid of the plan
        # (docs/verification/integrals.md, "Boys function references"): the
        # generator writes the references of the full grid into the build tree
        # (about 30 to 45 minutes on six processors), then integrals_test_boys reads
        # them. The data file of the default test holds the representative
        # grid, a subset of the full grid. Skipped without mpmath.
        set(mahoqc_boys_full_grid ${CMAKE_BINARY_DIR}/boys-references-full-grid.txt)
        add_test(
            NAME integrals-boys-full-grid-references
            COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/reference/boys-test-values.py
                    --data --full --output ${mahoqc_boys_full_grid}
            WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
        )
        set_tests_properties(integrals-boys-full-grid-references PROPERTIES
            LABELS "M2;integrals;long" SKIP_RETURN_CODE 77 PROCESSORS 6 TIMEOUT 10800
            FIXTURES_SETUP mahoqc_boys_full_grid)
        add_test(NAME integrals-boys-full-grid
                 COMMAND integrals_test_boys ${mahoqc_boys_full_grid})
        set_tests_properties(integrals-boys-full-grid PROPERTIES
            LABELS "M2;integrals;long" TIMEOUT 3600 FIXTURES_REQUIRED mahoqc_boys_full_grid
            REQUIRED_FILES ${mahoqc_boys_full_grid})
    endif()
    # The data tests of the basis-set data and its provenance records
    # (docs/verification/basis.md, "Data files"): the data directory of the
    # source tree and the valid fixture, and a copy of the fixture made at test
    # time with one digit of an exponent changed, which must fail with the
    # SHA-256 message (cmake/MahoqcExpectFailure.cmake checks the status and
    # the message).
    add_test(
        NAME basis-data-records
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/check-basis-data.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    add_test(
        NAME basis-data-records-valid-fixture
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/check-basis-data.py
                ${CMAKE_SOURCE_DIR}/tests/fixtures/basis-data/valid
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    set(mahoqc_basis_modified_copy ${CMAKE_BINARY_DIR}/basis-data-modified-copy)
    add_test(
        NAME basis-data-records-modified-copy-setup
        COMMAND ${CMAKE_COMMAND}
                -DSOURCE=${CMAKE_SOURCE_DIR}/tests/fixtures/basis-data/valid
                -DDESTINATION=${mahoqc_basis_modified_copy}
                -P ${CMAKE_SOURCE_DIR}/tests/fixtures/basis-data/make-modified-copy.cmake
    )
    set_tests_properties(basis-data-records-modified-copy-setup PROPERTIES
        FIXTURES_SETUP mahoqc_basis_modified_copy)
    add_test(
        NAME basis-data-records-modified-copy
        COMMAND ${CMAKE_COMMAND}
                "-DMAHOQC_EXPECTED_REGEX=the SHA-256 of test-set.json is"
                -P ${CMAKE_SOURCE_DIR}/cmake/MahoqcExpectFailure.cmake --
                $<TARGET_FILE:Python3::Interpreter> ${CMAKE_SOURCE_DIR}/tools/check-basis-data.py
                ${mahoqc_basis_modified_copy}
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    set_tests_properties(basis-data-records-modified-copy PROPERTIES
        FIXTURES_REQUIRED mahoqc_basis_modified_copy)
    set_tests_properties(basis-data-records basis-data-records-valid-fixture
                         basis-data-records-modified-copy-setup basis-data-records-modified-copy
                         PROPERTIES LABELS "M2;basis")
    # The import tool, without the network (docs/verification/basis.md, "Data
    # directory and reading", import tool).
    add_test(
        NAME basis-import-tool-tests
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_import_basis_set.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    set_tests_properties(basis-import-tool-tests PROPERTIES LABELS "M2;basis")
    # The installation: the data directory next to the installed executables,
    # a moved installed tree, a second installation over an earlier one, and
    # the mirror of the build-tree copy in a scratch project of the copy step
    # (docs/verification/basis.md, "Data directory and reading").
    add_test(
        NAME basis-data-installation
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_basis_data_installation.py
                --cmake ${CMAKE_COMMAND} --build-dir ${CMAKE_BINARY_DIR}
                --source-dir ${CMAKE_SOURCE_DIR}
                --bindir ${CMAKE_INSTALL_BINDIR} --datadir ${CMAKE_INSTALL_DATADIR}
                --generator ${CMAKE_GENERATOR}
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    set_tests_properties(basis-data-installation PROPERTIES LABELS "M2;basis")
    # Every registered test has MAHOQC_BASIS_DATA_DIR in its
    # ENVIRONMENT_MODIFICATION (cmake/MahoqcTestEnvironment.cmake).
    add_test(
        NAME basis-data-environment
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_ctest_environment.py
                ${CMAKE_CTEST_COMMAND} ${CMAKE_BINARY_DIR}
    )
    set_tests_properties(basis-data-environment PROPERTIES LABELS "M2;basis")
    add_test(
        NAME manual-checker-tests
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_check_manual.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    # The validators of tools/blackbox, without the program with which they
    # compare and without NumPy: faults planted in what is compared, and no text
    # of a foreign exception in an output.
    add_test(
        NAME blackbox-validator-tests
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_blackbox_validators.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    # What the comparisons of optimization and frequencies with MP2 refuse: states, noise, logs
    # and kept runs that are not complete.
    add_test(
        NAME mp2-path-tools-tests
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_mp2_path_tools.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    set_tests_properties(blackbox-validator-tests mp2-path-tools-tests PROPERTIES LABELS "M10")
    # The version text and the source revision of the build, on scratch Git
    # repositories; skipped without Git.
    add_test(
        NAME source-revision-tests
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_source_revision.py
                ${CMAKE_COMMAND} ${CMAKE_SOURCE_DIR}/cmake/source_revision.cmake
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    set_tests_properties(source-revision-tests PROPERTIES LABELS "M0;io" SKIP_RETURN_CODE 77)
    add_test(
        NAME markdown-math-checker-tests
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_markdown_math.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    # The regression harness: its tools, the files under regressions/, and one
    # test per case and scalar type. See docs/design/regression-harness.md.
    # This block stays after every add_subdirectory, so that the executables
    # the cases name exist as targets.
    add_test(
        NAME regression-tools-tests
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_regression_tools.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    # The test runs its groups in four worker processes (WORKERS there).
    set_tests_properties(regression-tools-tests PROPERTIES PROCESSORS 4)
    add_test(
        NAME regression-files
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/check-regression-files.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    # Label-based runs (ctest -L regression) include the check of the files.
    set_tests_properties(regression-files PROPERTIES LABELS regression)
    # The naming and layout of the samples under samples/. Their inputs are
    # validated by the tests sample:<sample> (cmake/MahoqcSamples.cmake).
    add_test(
        NAME samples-files
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/check-samples.py
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    set_tests_properties(samples-files PROPERTIES LABELS samples)
    # The CTest registration of cmake/MahoqcRegression.cmake, checked in
    # throwaway projects configured with this CMake.
    add_test(
        NAME regression-cmake-tests
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tests/test_regression_cmake.py
                ${CMAKE_COMMAND} ${CMAKE_CTEST_COMMAND}
        WORKING_DIRECTORY ${CMAKE_SOURCE_DIR}
    )
    include(${CMAKE_SOURCE_DIR}/cmake/MahoqcRegression.cmake)
    mahoqc_add_regression_tests()
else()
    message(WARNING "Python 3 not found: the repository checks and the regression "
                    "suite are not registered. A milestone cannot be verified with this build.")
endif()

# Every test of this directory is isolated from MAHOQC_BASIS_DATA_DIR
# (cmake/MahoqcTestEnvironment.cmake).
mahoqc_isolate_directory_tests()
