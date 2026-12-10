# A copy of a source directory in the build tree that mirrors it. See
# docs/design/basis.md, "Data directory" ("Copies").
#
# mahoqc_mirror_directory(<target> <source_directory> <destination_directory>)
# adds the target <target>, built by default, that removes
# <destination_directory> and copies <source_directory> into it again
# whenever a file of the source directory is added, removed, or changed, so
# that a file removed from the source does not survive in the copy.
#
# The files of the source directory are listed with CONFIGURE_DEPENDS, so
# that an added or removed file reconfigures; the list is written to a
# manifest that changes only when the list changes, and the copy depends on
# the manifest and on every file. The module needs no compiler, so that its
# test can configure a scratch project that uses only it.

function(mahoqc_mirror_directory target source_directory destination_directory)
    file(GLOB_RECURSE files LIST_DIRECTORIES false CONFIGURE_DEPENDS "${source_directory}/*")
    list(SORT files)
    set(manifest "${CMAKE_CURRENT_BINARY_DIR}/${target}.manifest")
    string(REPLACE ";" "\n" manifest_text "${files}")
    file(CONFIGURE OUTPUT "${manifest}" CONTENT "${manifest_text}\n")
    set(stamp "${CMAKE_CURRENT_BINARY_DIR}/${target}.stamp")
    add_custom_command(
        OUTPUT "${stamp}"
        COMMAND ${CMAKE_COMMAND} -E rm -rf "${destination_directory}"
        COMMAND ${CMAKE_COMMAND} -E copy_directory "${source_directory}" "${destination_directory}"
        COMMAND ${CMAKE_COMMAND} -E touch "${stamp}"
        DEPENDS "${manifest}" ${files}
        COMMENT "Copying ${source_directory} to ${destination_directory}"
        VERBATIM
    )
    add_custom_target(${target} ALL DEPENDS "${stamp}")
endfunction()
