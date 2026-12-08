#ifndef MAHOQC_SYSTEM_ELEMENTS_HPP
#define MAHOQC_SYSTEM_ELEMENTS_HPP

// The element symbols of GEO-DEF-001 and their atomic numbers. See
// docs/formulation/system/molecular-system.md, "Elements and nuclear charges",
// and docs/design/system.md, "Element table".

#include <optional>
#include <string_view>

namespace mahoqc::system {

// GEO-DEF-001. The number of elements.
inline constexpr int element_count = 118;

// The atomic number of an element symbol of GEO-DEF-001, compared exactly
// (case-sensitive), or no value when the string is not such a symbol.
std::optional<int> atomic_number(std::string_view symbol) noexcept;

// The symbol of the element with the given atomic number. Throws an Error of
// kind internal_error unless 1 <= atomic_number <= element_count.
std::string_view element_symbol(int atomic_number);

} // namespace mahoqc::system

#endif
