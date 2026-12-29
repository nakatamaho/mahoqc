# Writes a C++ source with the bytes of the line data of the gausslets (apps/common/gausslet_line.hpp).
#
#   cmake -DMAHOQC_EMBED_OUTPUT=<source> "-DMAHOQC_EMBED_FILES=<file>;..." -P MahoqcEmbedFiles.cmake
#
# The files are read as bytes, so the digest that a program forms is that of the file.
set(arrays "")
set(entries "")
set(number 0)
foreach(path IN LISTS MAHOQC_EMBED_FILES)
    get_filename_component(name "${path}" NAME)
    file(READ "${path}" bytes HEX)
    string(LENGTH "${bytes}" digits)
    if(digits EQUAL 0)
        message(FATAL_ERROR "No bytes to embed in ${path}")
    endif()
    math(EXPR size "${digits} / 2")
    string(REGEX REPLACE "([0-9a-f][0-9a-f])" "0x\\1," bytes "${bytes}")
    string(APPEND arrays "constexpr unsigned char bytes_${number}[${size}] = {${bytes}};\n")
    string(APPEND entries "    {\"${name}\", {bytes_${number}, ${size}}},\n")
    math(EXPR number "${number} + 1")
endforeach()
file(WRITE "${MAHOQC_EMBED_OUTPUT}"
"// Written by cmake/MahoqcEmbedFiles.cmake.
#include \"gausslet_line.hpp\"

namespace mahoqc::app {
namespace {
${arrays}constexpr GaussletLineFile files[] = {
${entries}};
} // namespace

std::span<const GaussletLineFile> gausslet_line_files() noexcept { return files; }
} // namespace mahoqc::app
")
