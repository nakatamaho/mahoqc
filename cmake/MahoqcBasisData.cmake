# Embedding of the basis-set data into the basis library. See
# docs/design/basis.md, "Basis-set data", "Location".
#
# mahoqc_generate_basis_data(<data_dir> <output_file>) reads <data_dir>/index.json,
# which maps each MahoQC name of a basis set to a plain file name <stem>.json,
# and for each entry the file and its provenance record <stem>.provenance.json.
# It checks that the record names the basis set and the file, and that the
# SHA-256 of the file equals the record; a mismatch fails the configuration.
# It then writes a C++ source file that defines mahoqc::basis::embedded_basis_sets()
# with the bytes of each file, its SHA-256, and the bse_name and bse_version of
# its record. The output is rewritten only when its content changes.
#
# The file can also be run as a script, which the tests use to check that a
# modified file fails:
#
#   cmake -DMAHOQC_BASIS_DATA_DIR=<dir> -DMAHOQC_BASIS_DATA_OUTPUT=<file> -P MahoqcBasisData.cmake

# A string as the body of a C++ string literal.
function(mahoqc_basis_data_cpp_string text output_variable)
    string(REPLACE "\\" "\\\\" text "${text}")
    string(REPLACE "\"" "\\\"" text "${text}")
    set(${output_variable} "${text}" PARENT_SCOPE)
endfunction()

# The member `key` of the JSON text `json`, which must be a string.
function(mahoqc_basis_data_string json key context output_variable)
    string(JSON type ERROR_VARIABLE error TYPE "${json}" "${key}")
    if(error OR NOT type STREQUAL "STRING")
        message(FATAL_ERROR "Basis-set data: ${context} has no string member \"${key}\"")
    endif()
    string(JSON value GET "${json}" "${key}")
    set(${output_variable} "${value}" PARENT_SCOPE)
endfunction()

function(mahoqc_generate_basis_data data_dir output_file)
    set(index_path "${data_dir}/index.json")
    if(NOT EXISTS "${index_path}")
        message(FATAL_ERROR "Basis-set data: ${index_path} does not exist")
    endif()
    file(READ "${index_path}" index_text)
    string(JSON index_type ERROR_VARIABLE error TYPE "${index_text}")
    if(error OR NOT index_type STREQUAL "OBJECT")
        message(FATAL_ERROR "Basis-set data: ${index_path} is not a JSON object")
    endif()
    string(JSON count LENGTH "${index_text}")

    set(depends "${index_path}")
    set(arrays "")
    set(entries "")
    if(count GREATER 0)
        math(EXPR last "${count} - 1")
        foreach(position RANGE 0 ${last})
            string(JSON name MEMBER "${index_text}" ${position})
            mahoqc_basis_data_string("${index_text}" "${name}" "index.json" file_name)
            if(NOT file_name MATCHES "^[A-Za-z0-9_-][A-Za-z0-9_.-]*\\.json$")
                message(FATAL_ERROR "Basis-set data: \"${file_name}\" of \"${name}\" is not a plain "
                                    "file name ending in .json")
            endif()
            string(REGEX REPLACE "\\.json$" "" stem "${file_name}")
            set(file_path "${data_dir}/${file_name}")
            set(record_path "${data_dir}/${stem}.provenance.json")
            foreach(path IN ITEMS "${file_path}" "${record_path}")
                if(NOT EXISTS "${path}")
                    message(FATAL_ERROR "Basis-set data: ${path} does not exist")
                endif()
            endforeach()
            list(APPEND depends "${file_path}" "${record_path}")

            file(READ "${record_path}" record)
            mahoqc_basis_data_string("${record}" name "${record_path}" record_name)
            mahoqc_basis_data_string("${record}" file "${record_path}" record_file)
            mahoqc_basis_data_string("${record}" sha256 "${record_path}" record_sha256)
            mahoqc_basis_data_string("${record}" bse_name "${record_path}" bse_name)
            mahoqc_basis_data_string("${record}" bse_version "${record_path}" bse_version)
            if(NOT record_name STREQUAL name)
                message(FATAL_ERROR "Basis-set data: ${record_path} names \"${record_name}\", "
                                    "index.json \"${name}\"")
            endif()
            if(NOT record_file STREQUAL file_name)
                message(FATAL_ERROR "Basis-set data: ${record_path} names the file "
                                    "\"${record_file}\", index.json \"${file_name}\"")
            endif()
            file(SHA256 "${file_path}" actual_sha256)
            string(TOLOWER "${record_sha256}" expected_sha256)
            if(NOT actual_sha256 STREQUAL expected_sha256)
                message(FATAL_ERROR "Basis-set data: the SHA-256 of ${file_path} is "
                                    "${actual_sha256}; its provenance record states "
                                    "${expected_sha256}")
            endif()

            file(READ "${file_path}" hex HEX)
            string(LENGTH "${hex}" hex_length)
            if(hex_length EQUAL 0)
                message(FATAL_ERROR "Basis-set data: ${file_path} is empty")
            endif()
            string(REGEX REPLACE "([0-9a-f][0-9a-f])" "0x\\1," bytes "${hex}")
            string(APPEND arrays "const unsigned char bytes_${position}[] = {${bytes}};\n")

            foreach(variable IN ITEMS name file_name bse_name bse_version actual_sha256)
                mahoqc_basis_data_cpp_string("${${variable}}" literal_${variable})
            endforeach()
            string(APPEND entries
                "    BasisSetData{\"${literal_name}\", \"${literal_file_name}\", "
                "\"${literal_bse_name}\", \"${literal_bse_version}\", "
                "\"${literal_actual_sha256}\", std::span<const unsigned char>(bytes_${position})},\n")
        endforeach()
    endif()

    set(content "// Generated by cmake/MahoqcBasisData.cmake from ${data_dir}; do not edit.
// The basis-set data of this build (docs/design/basis.md, \"Basis-set data\").

#include \"mahoqc/basis/basis_data.hpp\"

#include <array>
#include <span>

namespace mahoqc::basis {

namespace {

${arrays}
const std::array<BasisSetData, ${count}> library{
${entries}};

} // namespace

std::span<const BasisSetData> embedded_basis_sets() noexcept { return library; }

} // namespace mahoqc::basis
")
    set(existing "")
    if(EXISTS "${output_file}")
        file(READ "${output_file}" existing)
    endif()
    if(NOT existing STREQUAL content)
        file(WRITE "${output_file}" "${content}")
    endif()
    if(NOT CMAKE_SCRIPT_MODE_FILE)
        set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${depends})
    endif()
endfunction()

if(CMAKE_SCRIPT_MODE_FILE AND DEFINED MAHOQC_BASIS_DATA_DIR)
    mahoqc_generate_basis_data("${MAHOQC_BASIS_DATA_DIR}" "${MAHOQC_BASIS_DATA_OUTPUT}")
endif()
