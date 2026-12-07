// SHA-256 from FIPS 180-4 (docs/references/bibliography.md#fips-180-4),
// sections 4.1.2 (functions), 4.2.2 (constants), 5.1.1 (padding), 5.3.3
// (initial hash value), and 6.2.2 (hash computation).
//
// The constants are not transcribed. They are computed at compile time from
// their definition: the first 32 bits of the fractional parts of the cube
// roots of the first 64 primes, and of the square roots of the first 8 primes.
// The tests compare digests with an independent implementation (Python
// hashlib, tools/reference/io-test-values.py).

#include "mahoqc/io/sha256.hpp"

#include "file_access.hpp"
#include "mahoqc/core/error.hpp"

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstring>

namespace mahoqc::io {

namespace {

__extension__ using Uint128 = unsigned __int128;

// The first `count` prime numbers.
template <std::size_t count> constexpr std::array<std::uint64_t, count> first_primes() {
    std::array<std::uint64_t, count> primes{};
    std::size_t found = 0;
    for (std::uint64_t candidate = 2; found < count; ++candidate) {
        bool is_prime = true;
        for (std::size_t index = 0; index < found && primes[index] * primes[index] <= candidate;
             ++index) {
            if (candidate % primes[index] == 0) {
                is_prime = false;
                break;
            }
        }
        if (is_prime) {
            primes[found] = candidate;
            ++found;
        }
    }
    return primes;
}

// The largest r below 2^40 with r^power <= n, for power 2 or 3, by bisection.
constexpr std::uint64_t integer_root(Uint128 n, int power) {
    std::uint64_t low = 0;
    std::uint64_t high = std::uint64_t{1} << 40;
    while (high - low > 1) {
        const std::uint64_t middle = low + (high - low) / 2;
        Uint128 raised = middle;
        for (int factor = 1; factor < power; ++factor) {
            raised *= middle;
        }
        if (raised <= n) {
            low = middle;
        } else {
            high = middle;
        }
    }
    return low;
}

// The first 32 bits of the fractional part of the root of each prime:
// floor(root(p) * 2^32) mod 2^32 = floor(root(p * 2^(32 * power))) mod 2^32.
template <std::size_t count> constexpr std::array<std::uint32_t, count> root_fractions(int power) {
    const std::array<std::uint64_t, count> primes = first_primes<count>();
    std::array<std::uint32_t, count> result{};
    for (std::size_t index = 0; index < count; ++index) {
        const Uint128 scaled = static_cast<Uint128>(primes[index]) << (32 * power);
        result[index] = static_cast<std::uint32_t>(integer_root(scaled, power));
    }
    return result;
}

constexpr std::array<std::uint32_t, 64> round_constants = root_fractions<64>(3);
constexpr std::array<std::uint32_t, 8> initial_hash = root_fractions<8>(2);

// Checks of the construction that need no transcribed value: the primes and
// the integer roots at exact and inexact arguments.
static_assert(first_primes<8>()[7] == 19 && first_primes<64>()[63] == 311);
static_assert(integer_root(27, 3) == 3 && integer_root(26, 3) == 2 && integer_root(64, 2) == 8 &&
              integer_root(63, 2) == 7);
static_assert(integer_root(Uint128{1} << 114, 3) == (std::uint64_t{1} << 38) &&
              integer_root((Uint128{1} << 114) - 1, 3) == (std::uint64_t{1} << 38) - 1);

constexpr std::uint32_t rotate_right(std::uint32_t x, int count) noexcept {
    return std::rotr(x, count);
}

std::uint32_t load_big_endian(const std::uint8_t* bytes) noexcept {
    return (std::uint32_t{bytes[0]} << 24) | (std::uint32_t{bytes[1]} << 16) |
           (std::uint32_t{bytes[2]} << 8) | std::uint32_t{bytes[3]};
}

} // namespace

Sha256::Sha256() noexcept : state_(initial_hash) {}

void Sha256::process_block(const std::uint8_t* block) noexcept {
    std::array<std::uint32_t, 64> schedule{};
    for (std::size_t t = 0; t < 16; ++t) {
        schedule[t] = load_big_endian(block + 4 * t);
    }
    for (std::size_t t = 16; t < 64; ++t) {
        const std::uint32_t s0 = rotate_right(schedule[t - 15], 7) ^
                                 rotate_right(schedule[t - 15], 18) ^ (schedule[t - 15] >> 3);
        const std::uint32_t s1 = rotate_right(schedule[t - 2], 17) ^
                                 rotate_right(schedule[t - 2], 19) ^ (schedule[t - 2] >> 10);
        schedule[t] = s1 + schedule[t - 7] + s0 + schedule[t - 16];
    }
    std::uint32_t a = state_[0];
    std::uint32_t b = state_[1];
    std::uint32_t c = state_[2];
    std::uint32_t d = state_[3];
    std::uint32_t e = state_[4];
    std::uint32_t f = state_[5];
    std::uint32_t g = state_[6];
    std::uint32_t h = state_[7];
    for (std::size_t t = 0; t < 64; ++t) {
        const std::uint32_t big_sigma1 =
            rotate_right(e, 6) ^ rotate_right(e, 11) ^ rotate_right(e, 25);
        const std::uint32_t choose = (e & f) ^ (~e & g);
        const std::uint32_t t1 = h + big_sigma1 + choose + round_constants[t] + schedule[t];
        const std::uint32_t big_sigma0 =
            rotate_right(a, 2) ^ rotate_right(a, 13) ^ rotate_right(a, 22);
        const std::uint32_t majority = (a & b) ^ (a & c) ^ (b & c);
        const std::uint32_t t2 = big_sigma0 + majority;
        h = g;
        g = f;
        f = e;
        e = d + t1;
        d = c;
        c = b;
        b = a;
        a = t1 + t2;
    }
    state_[0] += a;
    state_[1] += b;
    state_[2] += c;
    state_[3] += d;
    state_[4] += e;
    state_[5] += f;
    state_[6] += g;
    state_[7] += h;
}

void Sha256::update(std::span<const std::byte> bytes) {
    if (finished_) {
        throw Error(ErrorKind::internal_error, "io: a finished SHA-256 computation was updated");
    }
    // The message length in bits must stay below 2^64.
    constexpr std::uint64_t maximum_bytes = (std::uint64_t{1} << 61) - 1;
    if (bytes.size() > maximum_bytes - total_bytes_) {
        throw Error(ErrorKind::internal_error, "io: a SHA-256 message exceeds 2^64 - 1 bits");
    }
    total_bytes_ += bytes.size();
    const std::uint8_t* data = reinterpret_cast<const std::uint8_t*>(bytes.data());
    std::size_t remaining = bytes.size();
    if (buffered_ > 0) {
        const std::size_t taken = std::min(remaining, buffer_.size() - buffered_);
        std::memcpy(buffer_.data() + buffered_, data, taken);
        buffered_ += taken;
        data += taken;
        remaining -= taken;
        if (buffered_ < buffer_.size()) {
            return;
        }
        process_block(buffer_.data());
        buffered_ = 0;
    }
    while (remaining >= buffer_.size()) {
        process_block(data);
        data += buffer_.size();
        remaining -= buffer_.size();
    }
    if (remaining > 0) {
        std::memcpy(buffer_.data(), data, remaining);
        buffered_ = remaining;
    }
}

void Sha256::update(std::string_view bytes) {
    update(std::as_bytes(std::span<const char>(bytes.data(), bytes.size())));
}

Sha256::Digest Sha256::finish() {
    if (finished_) {
        throw Error(ErrorKind::internal_error, "io: a SHA-256 computation was finished twice");
    }
    const std::uint64_t bit_length = total_bytes_ * 8;
    // Padding: a one bit, zeros up to 56 bytes modulo 64, and the length.
    buffer_[buffered_] = 0x80;
    ++buffered_;
    if (buffered_ > 56) {
        std::fill(buffer_.begin() + static_cast<std::ptrdiff_t>(buffered_), buffer_.end(),
                  std::uint8_t{0});
        process_block(buffer_.data());
        buffered_ = 0;
    }
    std::fill(buffer_.begin() + static_cast<std::ptrdiff_t>(buffered_), buffer_.begin() + 56,
              std::uint8_t{0});
    for (std::size_t index = 0; index < 8; ++index) {
        buffer_[56 + index] = static_cast<std::uint8_t>(bit_length >> (56 - 8 * index));
    }
    process_block(buffer_.data());
    finished_ = true;

    Digest digest{};
    for (std::size_t word = 0; word < 8; ++word) {
        for (std::size_t index = 0; index < 4; ++index) {
            digest[4 * word + index] = static_cast<std::uint8_t>(state_[word] >> (24 - 8 * index));
        }
    }
    return digest;
}

std::string to_hex(const Sha256::Digest& digest) {
    static constexpr std::string_view hex_digits = "0123456789abcdef";
    std::string text;
    text.reserve(2 * digest.size());
    for (const std::uint8_t byte : digest) {
        text += hex_digits[byte >> 4];
        text += hex_digits[byte & 0x0FU];
    }
    return text;
}

std::string sha256_hex(std::span<const std::byte> bytes) {
    Sha256 hash;
    hash.update(bytes);
    return to_hex(hash.finish());
}

std::string sha256_hex(std::string_view bytes) {
    Sha256 hash;
    hash.update(bytes);
    return to_hex(hash.finish());
}

std::string sha256_file_hex(const std::filesystem::path& path) {
    return sha256_hex(detail::read_file(path));
}

} // namespace mahoqc::io
