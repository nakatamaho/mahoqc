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
set(MAHOQC_MILESTONE m023-dev)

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
add_subdirectory(modules/integrals)
add_subdirectory(modules/scf)
add_subdirectory(modules/symmetry)
add_subdirectory(modules/optimization)
add_subdirectory(modules/frequencies)
add_subdirectory(modules/scf_gradient)
add_subdirectory(modules/nddo)
add_subdirectory(modules/rdm)
add_subdirectory(modules/posthf)
add_subdirectory(modules/ci)
add_subdirectory(modules/cc)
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

# The parameter sets of the nddo module (docs/design/nddo.md, "Parameter sets").
set(nddo_source ${CMAKE_SOURCE_DIR}/modules/nddo/data)
set(nddo_directory ${CMAKE_INSTALL_DATADIR}/mahoqc/nddo)
mahoqc_mirror_directory(mahoqc_nddo_data ${nddo_source} ${CMAKE_BINARY_DIR}/${nddo_directory})
install(CODE "file(REMOVE_RECURSE \"\$ENV{DESTDIR}\${CMAKE_INSTALL_PREFIX}/${nddo_directory}\")")
install(DIRECTORY ${nddo_source}/ DESTINATION ${nddo_directory})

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
    CC_FREQUENCIES_CAPABLE cc-freq-water)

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
    # Averaged atoms and the start from their densities (M23 part 1, ATD-TR-001 to 011).
    add_test(NAME symbolic-averaged-atom
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_averaged_atom.py)
    add_test(NAME symbolic-density-start
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_density_start.py)
    set_tests_properties(symbolic-averaged-atom symbolic-density-start PROPERTIES LABELS "M23;scf;symbolic")
    # Coulomb and exchange matrices from unique quartets, ordered sums, range test
    # (M23 part 2, SCF-TR-007 to 010, ERI-TR-004 and 005).
    add_test(NAME symbolic-direct-fock
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_direct_fock.py)
    set_tests_properties(symbolic-direct-fock PROPERTIES LABELS "M23;scf;integrals;symbolic")
    # Linear solver by minimum residuals (M10 part B, MNR-TR-001 to 006).
    add_test(NAME symbolic-minimum-residuals
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_minimum_residuals.py)
    set_tests_properties(symbolic-minimum-residuals PROPERTIES LABELS "M10;linalg;symbolic")
    # The exact verification of the M14 derivations for elements without d
    # orbitals (docs/verification/nddo.md, "Exact programs"); the last two
    # need the standard library only.
    add_test(NAME symbolic-slater-overlap
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_slater_overlap.py)
    add_test(NAME symbolic-nddo-integrals
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_nddo_integrals.py)
    add_test(NAME symbolic-nddo-fock
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_nddo_fock.py)
    add_test(NAME symbolic-nddo-one-center
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_nddo_one_center.py)
    set_tests_properties(symbolic-slater-overlap symbolic-nddo-integrals PROPERTIES
        LABELS "M14;nddo;symbolic" SKIP_RETURN_CODE 77)
    set_tests_properties(symbolic-nddo-fock symbolic-nddo-one-center PROPERTIES LABELS "M14;nddo;symbolic")
    add_test(NAME symbolic-scf-level-shift
        COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/symbolic/verify_scf_level_shift.py)
    set_tests_properties(symbolic-scf-level-shift PROPERTIES LABELS "M14;scf;symbolic" SKIP_RETURN_CODE 77)
    # The list of printed values (docs/verification/nddo.md, "Cases").
    add_test(NAME nddo-cases COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/check-nddo-cases.py)
    # The parameter files and their records; planted faults (docs/design/nddo.md, "Parameter sets").
    add_test(NAME nddo-data COMMAND Python3::Interpreter ${CMAKE_SOURCE_DIR}/tools/check-nddo-data.py --self-test)
    set_tests_properties(nddo-cases nddo-data PROPERTIES LABELS "M14;nddo")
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
