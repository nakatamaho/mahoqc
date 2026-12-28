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
add_subdirectory(ci)
add_subdirectory(cc)
add_subdirectory(fcidump)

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
# The gradient of second order for a converged determinant (common/mp2_gradient.hpp), with the
# comparisons and molecules of the tests of its modules.
add_executable(test_mp2_gradient common/tests/test_mp2_gradient.cpp)
target_include_directories(test_mp2_gradient PRIVATE
    ${CMAKE_SOURCE_DIR}/modules/scf_gradient/src ${CMAKE_SOURCE_DIR}/modules/scf_gradient/tests
    ${CMAKE_SOURCE_DIR}/modules/response_gradient/src ${CMAKE_SOURCE_DIR}/modules/response_gradient/tests
    ${CMAKE_SOURCE_DIR}/modules/posthf/src ${CMAKE_SOURCE_DIR}/modules/posthf/tests)
target_link_libraries(test_mp2_gradient PRIVATE
    mahoqc::posthf mahoqc::response_gradient mahoqc::scf_gradient mahoqc::io mahoqc_warnings)
# The test counts the calls of the eigensolver of binary64 and the conversions of a limit in posthf.
target_link_options(test_mp2_gradient PRIVATE
    "LINKER:--wrap=_ZN6mahoqc6posthf6detail12memory_bytesEl"
    "LINKER:--wrap=_ZN6mahoqc6linalg15symmetric_eigenENS0_15BasicMatrixViewIdEENS0_15BasicVectorViewIdEE")
set(mp2_gradient_types binary)
if(MAHOQC_ENABLE_MPFR)
    list(APPEND mp2_gradient_types 256 512)
endif()
foreach(type IN LISTS mp2_gradient_types)
    set(modes limits frozen symmetry)
    if(type STREQUAL "binary")
        list(APPEND modes molecules invariance)
    else()
        # Each reference apart, for the time with sanitizers.
        list(APPEND modes molecules:rhf molecules:uhf molecules:rohf)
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
mahoqc_isolate_directory_tests()
