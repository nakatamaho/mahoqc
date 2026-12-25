// `--version` of every executable: the only output that is not JSON
// (docs/design/runtime-model.md, "The option --version").
#pragma once

#include "mahoqc/io/output.hpp"

#include <iostream>
#include <optional>
#include <string>
#include <string_view>

namespace mahoqc::app {

// "<program> <version text> (<revision>)" with the first seven digits of the commit;
// `revision` is that of io::source_revision().
inline std::string version_line(std::string_view program, std::string_view version,
                                std::string_view revision) {
    constexpr std::string_view modified = "-modified";
    std::string shown(revision.substr(0, 7)); // "unknown" has seven letters
    if (revision.ends_with(modified)) {
        shown += modified;
    }
    return std::string(program) + ' ' + std::string(version) + " (" + shown + ')';
}

// The exit status if `--version` is the only argument, after the line is written.
// Every main program calls this first, before it reads anything.
inline std::optional<int> answer_version(int argc, char** argv, std::string_view program) {
    if (argc != 2 || std::string_view(argv[1]) != "--version") {
        return std::nullopt;
    }
    std::cout << version_line(program, io::mahoqc_version(), io::source_revision()) << std::endl;
    if (!std::cout) {
        std::cerr << program << ": cannot write the version\n";
        return 1;
    }
    return 0;
}

} // namespace mahoqc::app
