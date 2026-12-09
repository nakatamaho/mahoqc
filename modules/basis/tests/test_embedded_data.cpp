// The data tests of docs/verification/basis.md, "Data files", for the data
// embedded into this build: for every basis set, the SHA-256 of the embedded
// bytes equals the value of its provenance record (checked once more after
// the configure-time check), the file parses, and every entry has the
// structure of docs/design/basis.md, "Source and format", with positive
// exponents and a nonzero coefficient in every column. Elements that are not
// usable in this build are listed. The provenance records themselves and the
// condition numbers of the normalization sums are checked and reported by
// tools/check-basis-data.py. The number of embedded basis sets must equal the
// number of entries of data/bse/index.json, which CMake passes as the first
// argument.

#include "mahoqc/basis/basis_data.hpp"
#include "mahoqc/io/sha256.hpp"
#include "test_support.hpp"

#include <charconv>
#include <cstddef>
#include <iostream>
#include <string>
#include <string_view>
#include <system_error>

namespace {

namespace basis = mahoqc::basis;

std::size_t expected_count = 0;

void test_embedded_sets() {
    for (const basis::BasisSetData& set : basis::embedded_basis_sets()) {
        const std::string_view bytes(reinterpret_cast<const char*>(set.bytes.data()),
                                     set.bytes.size());
        MAHOQC_CHECK(mahoqc::io::sha256_hex(bytes) == set.sha256);
        MAHOQC_CHECK(basis::find_basis_set(basis::embedded_basis_sets(), set.name) == &set);
        const basis::DataCheck check = basis::check_basis_set_data(set);
        std::cerr << set.name << " (" << set.file << "): " << check.elements << " elements, "
                  << check.shells << " shells";
        for (const std::string& element : check.unsupported_elements) {
            std::cerr << "; element " << element << " not supported";
        }
        for (const std::string& element : check.elements_without_functions) {
            std::cerr << "; element " << element << " without electron shells";
        }
        std::cerr << "\n";
        MAHOQC_CHECK(check.elements > 0 && check.shells > 0);
    }
    std::cerr << basis::embedded_basis_sets().size() << " basis sets embedded, "
              << expected_count << " in index.json\n";
    MAHOQC_CHECK(basis::embedded_basis_sets().size() == expected_count);
}

} // namespace

// Usage: basis_test_embedded_data <expected count> [--mpfr-precision <bits>].
int main(int argc, char** argv) {
    const std::string_view count = argc >= 2 ? std::string_view(argv[1]) : std::string_view();
    const std::from_chars_result parsed =
        std::from_chars(count.data(), count.data() + count.size(), expected_count);
    if (count.empty() || parsed.ec != std::errc{} || parsed.ptr != count.data() + count.size()) {
        std::cerr << "usage: " << argv[0] << " <expected count> [--mpfr-precision <bits>]\n";
        return 2;
    }
    argv[1] = argv[0];
    return mahoqc::test::run(argc - 1, argv + 1, [] { test_embedded_sets(); });
}
