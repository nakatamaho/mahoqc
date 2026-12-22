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
add_subdirectory(fcidump)
