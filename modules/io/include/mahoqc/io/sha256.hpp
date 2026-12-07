#ifndef MAHOQC_IO_SHA256_HPP
#define MAHOQC_IO_SHA256_HPP

// SHA-256, the checksum of side-car files. Implemented from its published
// specification, FIPS 180-4 (docs/references/bibliography.md#fips-180-4).
// See docs/design/side-car-format.md.

#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <span>
#include <string>
#include <string_view>

namespace mahoqc::io {

// An incremental SHA-256 computation. Bytes are added with update(), in any
// number of pieces, and finish() returns the digest of all of them.
class Sha256 {
  public:
    using Digest = std::array<std::uint8_t, 32>;

    Sha256() noexcept;

    void update(std::span<const std::byte> bytes);
    void update(std::string_view bytes);

    // The digest of the bytes added so far. The object cannot be updated or
    // finished again afterwards; doing so throws an Error of kind
    // internal_error.
    Digest finish();

  private:
    void process_block(const std::uint8_t* block) noexcept;

    std::array<std::uint32_t, 8> state_;
    std::array<std::uint8_t, 64> buffer_{};
    std::size_t buffered_ = 0;
    std::uint64_t total_bytes_ = 0;
    bool finished_ = false;
};

// The digest as 64 lower-case hexadecimal digits.
std::string to_hex(const Sha256::Digest& digest);

// The digest of `bytes` as 64 lower-case hexadecimal digits.
std::string sha256_hex(std::span<const std::byte> bytes);
std::string sha256_hex(std::string_view bytes);

// The digest of the contents of a file as 64 lower-case hexadecimal digits.
// Throws an Error of kind io_failure when the file cannot be read.
std::string sha256_file_hex(const std::filesystem::path& path);

} // namespace mahoqc::io

#endif
