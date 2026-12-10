#ifndef MAHOQC_BASIS_DATA_DIRECTORY_HPP
#define MAHOQC_BASIS_DATA_DIRECTORY_HPP

// The basis-set data directory read at run time: where it is found, how one
// basis set is read from it and checked against its provenance record, and
// the record of the data used, which the executable writes to the output.
// See docs/design/basis.md, "Data directory", "Finding the data directory",
// "Reading a basis set", and "Output record".
//
// Library code of basis does not read the environment: the executable reads
// MAHOQC_BASIS_DATA_DIR and /proc/self/exe and passes them, with the relative
// data path configured for it, in a DataLocation.

#include "mahoqc/basis/basis_data.hpp"

#include <cstddef>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::basis {

// The environment variable of rule 1 of "Finding the data directory".
inline constexpr std::string_view data_directory_variable = "MAHOQC_BASIS_DATA_DIR";

// The size limits of "Reading a basis set", in bytes.
inline constexpr std::size_t index_size_limit = std::size_t{1} << 20;
inline constexpr std::size_t provenance_record_size_limit = std::size_t{1} << 20;
inline constexpr std::size_t data_file_size_limit = std::size_t{1} << 26;

// Where the data directory comes from, as the executable knows it.
struct DataLocation {
    // The value of MAHOQC_BASIS_DATA_DIR, when the variable is set (possibly
    // empty).
    std::optional<std::string> environment_value;
    // The path of the running executable as read from /proc/self/exe, when it
    // could be read; it is used only when it is absolute and does not end in
    // " (deleted)".
    std::optional<std::string> executable_path;
    // The relative data path configured for the executable, for example
    // "../share/mahoqc/basis/bse".
    std::string relative_data_path;
};

enum class DataDirectorySource { environment, executable };

// "environment" or "executable", the values of run.data_directory.source.
std::string_view source_name(DataDirectorySource source) noexcept;

// The data directory determined by the rule, and which rule gave it.
struct DataDirectory {
    std::string path;
    DataDirectorySource source = DataDirectorySource::environment;

    friend bool operator==(const DataDirectory&, const DataDirectory&) = default;
};

// One data file read and verified (step 5 of "Reading a basis set"): the
// entry of provenance.data_files.
struct DataFileUse {
    std::string kind; // "basis_set"
    std::string name; // MahoQC name
    std::string file; // file name in the data directory
    std::string sha256;
    std::string bse_name;
    std::string bse_version;

    friend bool operator==(const DataFileUse&, const DataFileUse&) = default;
};

// The data-use record, owned by the caller and filled as reading proceeds,
// also when reading fails ("Output record", "After a failure"): the
// directory as soon as the rule has determined it, and every file whose
// SHA-256 check passed, in the order read.
struct DataUse {
    std::optional<DataDirectory> directory;
    std::vector<DataFileUse> files;
};

// Applies the rule of "Finding the data directory" to `location`, without
// reading the environment or the file system. Throws io_failure at
// "basis.name" when the variable is set but empty or not absolute, or when
// it is not set and the location of the executable is unknown.
DataDirectory find_data_directory(const DataLocation& location);

// The path of a file of the directory: the directory path followed by "/"
// (unless it already ends in "/") and the file name.
std::string data_path(std::string_view directory, std::string_view file_name);

// Reads a whole regular file of at most `limit` bytes (docs/design/basis.md,
// "Reading a file"): opened without blocking and following symbolic links,
// checked to be a regular file on the open descriptor, and read up to the
// limit plus one byte. Throws io_failure at "basis.name" with the messages of
// "Reading a basis set" otherwise.
std::string read_data_file(const std::string& path, std::size_t limit);

// Steps 1 to 6 of "Reading a basis set" for the name given in the input:
// the directory, the index, the name, the provenance record, the SHA-256 of
// the data file, and the format of the file. The file is added to
// `use.files` as soon as its SHA-256 has been checked. Throws mahoqc::Error
// with the kinds and messages of that section, at "basis.name".
BasisSetFile read_basis_set(const DataDirectory& directory, std::string_view input_name,
                            DataUse& use);

} // namespace mahoqc::basis

#endif
