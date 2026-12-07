// Tests of SHA-256 (sha256.hpp) against digests computed by Python's hashlib
// (tools/reference/io-test-values.py); see docs/verification/io.md.

#include "mahoqc/io/sha256.hpp"
#include "reference_values.hpp"
#include "test_support.hpp"

#include <cstddef>
#include <fstream>
#include <string>

namespace {

using mahoqc::ErrorKind;
namespace reference = mahoqc::test::reference;

// The message of the reference values: byte j is (131 * j + 17) mod 256.
std::string message(std::size_t length) {
    std::string text(length, '\0');
    for (std::size_t index = 0; index < length; ++index) {
        text[index] = static_cast<char>((131 * index + 17) % 256);
    }
    return text;
}

void test_reference_digests() {
    for (std::size_t case_index = 0; case_index < reference::sha256_message_lengths.size();
         ++case_index) {
        const std::string text = message(reference::sha256_message_lengths[case_index]);
        const std::string_view expected = reference::sha256_digests[case_index];
        MAHOQC_CHECK(mahoqc::io::sha256_hex(text) == expected);

        // The same message added in pieces of every size from 1 to 130 bytes,
        // so that pieces end at every offset within a 64-byte block.
        for (std::size_t piece = 1; piece <= 130 && piece <= text.size() + 1; piece += 1) {
            if (text.size() > 5000 && piece % 13 != 0) {
                continue; // the long message is split in fewer ways
            }
            mahoqc::io::Sha256 hash;
            for (std::size_t start = 0; start < text.size(); start += piece) {
                hash.update(std::string_view(text).substr(start, piece));
            }
            MAHOQC_CHECK(mahoqc::io::to_hex(hash.finish()) == expected);
        }
    }
}

void test_file_and_misuse() {
    mahoqc::test::TemporaryDirectory directory;
    const std::filesystem::path path = directory.path() / "message.bin";
    const std::string text = message(reference::sha256_message_lengths[14]);
    {
        std::ofstream stream(path, std::ios::binary);
        stream.write(text.data(), static_cast<std::streamsize>(text.size()));
    }
    MAHOQC_CHECK(mahoqc::io::sha256_file_hex(path) == reference::sha256_digests[14]);
    MAHOQC_CHECK_THROWS(mahoqc::io::sha256_file_hex(directory.path() / "missing.bin"),
                        ErrorKind::io_failure);

    mahoqc::io::Sha256 hash;
    hash.update(std::string_view("abc"));
    static_cast<void>(hash.finish());
    MAHOQC_CHECK_THROWS(hash.finish(), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(hash.update(std::string_view("d")), ErrorKind::internal_error);
}

} // namespace

int main() {
    return mahoqc::test::run([] {
        test_reference_digests();
        test_file_and_misuse();
    });
}
