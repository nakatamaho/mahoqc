// Tests of the element table (elements.hpp) against the table of GEO-DEF-001
// as the generator reads it from the formulation. See
// docs/verification/system.md, "Element table".

#include "mahoqc/system/elements.hpp"
#include "reference_values.hpp"
#include "test_support.hpp"

#include <cstddef>
#include <optional>
#include <string_view>

namespace {

using mahoqc::ErrorKind;
namespace reference = mahoqc::test::reference;

// Verifies GEO-DEF-001 and GEO-EQ-001: symbol k of the formulation table has
// atomic number k + 1, in both directions, for all 118 elements.
void test_symbols() {
    MAHOQC_CHECK(mahoqc::system::element_count == 118);
    MAHOQC_CHECK(reference::element_symbols.size() == 118);
    for (std::size_t index = 0; index < reference::element_symbols.size(); ++index) {
        const std::string_view symbol = reference::element_symbols[index];
        const int z = static_cast<int>(index) + 1;
        const std::optional<int> found = mahoqc::system::atomic_number(symbol);
        MAHOQC_CHECK(found.has_value() && *found == z);
        MAHOQC_CHECK(mahoqc::system::element_symbol(z) == symbol);
    }
}

// Strings that do not denote an element (GEO-DEF-001: exact, case-sensitive
// comparison): isotope labels, placeholders, wrong capitalization, the empty
// string, and every two-letter string of the written form that is not in the
// table.
void test_rejected() {
    for (const std::string_view symbol : reference::rejected_symbols) {
        MAHOQC_CHECK(!mahoqc::system::atomic_number(symbol).has_value());
    }
    // A symbol followed or preceded by other bytes is not a symbol.
    MAHOQC_CHECK(!mahoqc::system::atomic_number("H ").has_value());
    MAHOQC_CHECK(!mahoqc::system::atomic_number(" H").has_value());
    MAHOQC_CHECK(!mahoqc::system::atomic_number(std::string_view("H\0", 2)).has_value());
}

void test_symbol_range() {
    MAHOQC_CHECK_THROWS(mahoqc::system::element_symbol(0), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(mahoqc::system::element_symbol(119), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(mahoqc::system::element_symbol(-1), ErrorKind::internal_error);
}

} // namespace

int main(int argc, char** argv) {
    return mahoqc::test::run(argc, argv, [] {
        test_symbols();
        test_rejected();
        test_symbol_range();
    });
}
