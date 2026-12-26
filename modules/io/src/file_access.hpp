#ifndef MAHOQC_IO_SRC_FILE_ACCESS_HPP
#define MAHOQC_IO_SRC_FILE_ACCESS_HPP

// Reading and writing whole files. Internal to the io module.

#include <cstddef>
#include <filesystem>
#include <functional>
#include <string>
#include <string_view>

#include <unistd.h>

namespace mahoqc::io::detail {

// The bytes of a regular file. Throws an Error of kind io_failure when the
// path is not a regular file or cannot be read.
std::string read_file(const std::filesystem::path& path);

// The number of calls of read_file in this process. Used by the tests to show
// that a file is read once per run (docs/verification/io.md).
std::size_t read_file_count() noexcept;

// A suffix ".partial-XXXXXXXXXXXXXXXX" of 16 random lower-case hexadecimal
// digits, appended to a final file name to form a temporary name.
std::string random_temporary_suffix();

// Writes a file under a temporary name in the same directory and publishes it at
// its final name when it is complete, so that an interrupted run does not leave
// a truncated file under the final name (docs/design/side-car-format.md,
// "Names and location").
//
// The temporary name is the final name followed by the suffix returned by
// `suffix_source`, by default random_temporary_suffix. The file is created with
// open(O_CREAT | O_EXCL | O_NOFOLLOW | O_CLOEXEC): an existing file or symbolic
// link at that name is never opened, followed, or truncated; a new suffix is
// drawn instead, up to a fixed number of attempts. Two writers of the same
// final name therefore never share a temporary file.
//
// Failures are io_failure except for exclusive publication collisions.
// A writer destroyed before commit() removes its temporary file.
class AtomicFileWriter {
  public:
    explicit AtomicFileWriter(
        std::filesystem::path path,
        const std::function<std::string()>& suffix_source = random_temporary_suffix);
    ~AtomicFileWriter();

    AtomicFileWriter(const AtomicFileWriter&) = delete;
    AtomicFileWriter& operator=(const AtomicFileWriter&) = delete;

    void write(std::string_view bytes);

    // Close the temporary file before commit(). Nothing can be written after it.
    void close();

    // Close if still open, then rename or atomically create a new link without replacement.
    // The unlink operation is injectable for failed-link cleanup tests.
    void commit(bool exclusive = false,
                const std::function<int(const char*)>& unlink_temporary = ::unlink);

    const std::filesystem::path& temporary_path() const noexcept { return temporary_; }

  private:
    [[noreturn]] void fail(const std::string& message);
    void discard() noexcept;

    std::filesystem::path path_;
    std::filesystem::path temporary_;
    int descriptor_ = -1;
    bool finished_ = false;
};

// Writes `bytes` to `path` with an AtomicFileWriter.
void write_file_atomically(const std::filesystem::path& path, std::string_view bytes);

} // namespace mahoqc::io::detail

#endif
