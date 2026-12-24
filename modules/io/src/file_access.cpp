#include "file_access.hpp"

#include "mahoqc/core/error.hpp"

#include <atomic>
#include <cerrno>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iterator>
#include <random>
#include <system_error>
#include <utility>

#include <fcntl.h>
#include <unistd.h>

namespace mahoqc::io::detail {

namespace {

std::atomic<std::size_t> read_files{0};

// The number of temporary names tried before creating the file is given up.
constexpr int temporary_name_attempts = 100;

std::string system_message(int code) { return std::generic_category().message(code); }

} // namespace

std::string read_file(const std::filesystem::path& path) {
    read_files.fetch_add(1, std::memory_order_relaxed);
    std::error_code status;
    if (!std::filesystem::is_regular_file(path, status)) {
        throw Error(ErrorKind::io_failure, "Not a readable regular file: " + path.string());
    }
    std::ifstream stream(path, std::ios::binary);
    if (!stream) {
        throw Error(ErrorKind::io_failure, "Cannot open " + path.string());
    }
    std::string bytes((std::istreambuf_iterator<char>(stream)), std::istreambuf_iterator<char>());
    if (stream.bad()) {
        throw Error(ErrorKind::io_failure, "Cannot read " + path.string());
    }
    return bytes;
}

std::size_t read_file_count() noexcept { return read_files.load(std::memory_order_relaxed); }

std::string random_temporary_suffix() {
    static constexpr std::string_view digits = "0123456789abcdef";
    std::random_device source;
    std::string suffix = ".partial-";
    for (int half = 0; half < 2; ++half) {
        std::uint32_t bits = source();
        for (int digit = 0; digit < 8; ++digit) {
            suffix += digits[bits & 0x0FU];
            bits >>= 4;
        }
    }
    return suffix;
}

AtomicFileWriter::AtomicFileWriter(std::filesystem::path path,
                                   const std::function<std::string()>& suffix_source)
    : path_(std::move(path)) {
    int last_error = 0;
    for (int attempt = 0; attempt < temporary_name_attempts; ++attempt) {
        std::filesystem::path candidate = path_;
        candidate += suffix_source();
        const int descriptor =
            ::open(candidate.c_str(), O_WRONLY | O_CREAT | O_EXCL | O_NOFOLLOW | O_CLOEXEC, 0666);
        if (descriptor >= 0) {
            descriptor_ = descriptor;
            temporary_ = std::move(candidate);
            return;
        }
        last_error = errno;
        if (last_error != EEXIST) {
            throw Error(ErrorKind::io_failure,
                        "Cannot create " + candidate.string() + ": " + system_message(last_error));
        }
    }
    throw Error(ErrorKind::io_failure, "Cannot create a temporary file for " + path_.string() +
                                           ": " + system_message(last_error));
}

AtomicFileWriter::~AtomicFileWriter() {
    if (!finished_) {
        discard();
    }
}

void AtomicFileWriter::discard() noexcept {
    if (descriptor_ >= 0) {
        ::close(descriptor_);
        descriptor_ = -1;
    }
    ::unlink(temporary_.c_str());
    finished_ = true;
}

void AtomicFileWriter::fail(const std::string& message) {
    discard();
    throw Error(ErrorKind::io_failure, message);
}

void AtomicFileWriter::write(std::string_view bytes) {
    if (finished_ || descriptor_ < 0) {
        throw Error(ErrorKind::internal_error, "io: a finished file was written to");
    }
    while (!bytes.empty()) {
        const ssize_t written = ::write(descriptor_, bytes.data(), bytes.size());
        if (written < 0) {
            const int code = errno;
            if (code == EINTR) {
                continue;
            }
            fail("Cannot write " + temporary_.string() + ": " + system_message(code));
        }
        bytes.remove_prefix(static_cast<std::size_t>(written));
    }
}

void AtomicFileWriter::close() {
    if (descriptor_ < 0) {
        return;
    }
    const int descriptor = descriptor_;
    descriptor_ = -1;
    if (::close(descriptor) != 0) {
        const int code = errno;
        fail("Cannot write " + temporary_.string() + ": " + system_message(code));
    }
}

void AtomicFileWriter::commit(bool exclusive,
                              const std::function<int(const char*)>& unlink_temporary) {
    if (finished_) {
        throw Error(ErrorKind::internal_error, "io: a finished file was committed");
    }
    close();
    if (exclusive) {
        if (::link(temporary_.c_str(), path_.c_str()) != 0) {
            const int code = errno;
            int cleanup_error;
            do {
                cleanup_error = unlink_temporary(temporary_.c_str()) == 0 ? 0 : errno;
            } while (cleanup_error == EINTR);
            finished_ = true;
            std::string detail;
            if (cleanup_error != 0) {
                detail =
                    "; cannot remove " + temporary_.string() + ": " + system_message(cleanup_error);
            }
            if (code == EEXIST) {
                throw Error(ErrorKind::invalid_input, "Target already exists" + detail, "file");
            }
            throw Error(ErrorKind::io_failure,
                        "Cannot publish " + path_.string() + ": " + system_message(code) + detail);
        }
        // Publication succeeded. Never roll back by removing the final name.
        if (::unlink(temporary_.c_str()) != 0) {
            const int code = errno;
            fail("Cannot remove " + temporary_.string() + ": " + system_message(code));
        }
    } else if (::rename(temporary_.c_str(), path_.c_str()) != 0) {
        const int code = errno;
        fail("Cannot rename " + temporary_.string() + " to " + path_.string() + ": " +
             system_message(code));
    }
    finished_ = true;
}

void write_file_atomically(const std::filesystem::path& path, std::string_view bytes) {
    AtomicFileWriter writer(path);
    writer.write(bytes);
    writer.commit();
}

} // namespace mahoqc::io::detail
