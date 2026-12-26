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
mahoqc_isolate_directory_tests()
