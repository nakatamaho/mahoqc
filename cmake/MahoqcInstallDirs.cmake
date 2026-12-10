# The install directories of MahoQC and the relative data path. See
# docs/design/basis.md, "Data directory" and "Finding the data directory",
# and docs/design/architecture.md.
#
# mahoqc_relative_data_path(<bindir> <datadir> <shared_libs> <output_variable>)
# checks that <bindir> and <datadir> (CMAKE_INSTALL_BINDIR and
# CMAKE_INSTALL_DATADIR) are relative paths without a component "..", so that
# an installed tree can be moved as a whole, and that <shared_libs>
# (BUILD_SHARED_LIBS) is false, because the MahoQC libraries are static. It
# stops with FATAL_ERROR and a message naming the variable otherwise. It sets
# <output_variable> to the path from <bindir> to <datadir>/mahoqc/basis/bse,
# by default "../share/mahoqc/basis/bse": the relative data path that the
# executables pass to the basis module.
#
# The file can be run as a script, which the tests use without configuring
# the project:
#
#   cmake -DMAHOQC_CHECK_BINDIR=<bindir> -DMAHOQC_CHECK_DATADIR=<datadir>
#         [-DMAHOQC_CHECK_SHARED_LIBS=<bool>] [-DMAHOQC_CHECK_EXPECTED=<path>]
#         -P MahoqcInstallDirs.cmake
#
# It prints "relative data path: <path>" and, when MAHOQC_CHECK_EXPECTED is
# given, fails unless the path equals it.

function(mahoqc_check_install_directory variable value)
    if(IS_ABSOLUTE "${value}")
        message(FATAL_ERROR "${variable} must be a relative path so that the installed tree can "
                            "be moved; it is \"${value}\"")
    endif()
    string(REPLACE "\\" "/" components "${value}")
    string(REPLACE "/" ";" components "${components}")
    foreach(component IN LISTS components)
        if(component STREQUAL "..")
            message(FATAL_ERROR "${variable} must not have a component \"..\" so that the "
                                "installed tree can be moved; it is \"${value}\"")
        endif()
    endforeach()
endfunction()

function(mahoqc_relative_data_path bindir datadir shared_libs output_variable)
    mahoqc_check_install_directory(CMAKE_INSTALL_BINDIR "${bindir}")
    mahoqc_check_install_directory(CMAKE_INSTALL_DATADIR "${datadir}")
    if(shared_libs)
        message(FATAL_ERROR "BUILD_SHARED_LIBS is not supported: the MahoQC libraries are static, "
                            "so that a moved installation needs no MahoQC library path")
    endif()
    # Any absolute root serves: only the relation of the two directories counts.
    set(root "/mahoqc-install-prefix")
    file(RELATIVE_PATH relative "${root}/${bindir}" "${root}/${datadir}/mahoqc/basis/bse")
    set(${output_variable} "${relative}" PARENT_SCOPE)
endfunction()

if(CMAKE_SCRIPT_MODE_FILE AND DEFINED MAHOQC_CHECK_BINDIR)
    if(NOT DEFINED MAHOQC_CHECK_SHARED_LIBS)
        set(MAHOQC_CHECK_SHARED_LIBS OFF)
    endif()
    mahoqc_relative_data_path("${MAHOQC_CHECK_BINDIR}" "${MAHOQC_CHECK_DATADIR}"
                              "${MAHOQC_CHECK_SHARED_LIBS}" mahoqc_check_result)
    message("relative data path: ${mahoqc_check_result}")
    if(DEFINED MAHOQC_CHECK_EXPECTED AND NOT mahoqc_check_result STREQUAL MAHOQC_CHECK_EXPECTED)
        message(FATAL_ERROR "relative data path \"${mahoqc_check_result}\", expected "
                            "\"${MAHOQC_CHECK_EXPECTED}\"")
    endif()
endif()
