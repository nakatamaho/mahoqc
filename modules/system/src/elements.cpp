// The element table. See elements.hpp and docs/design/system.md, "Element
// table".

#include "mahoqc/system/elements.hpp"

#include "mahoqc/core/error.hpp"

#include <array>
#include <cstddef>
#include <string>

namespace mahoqc::system {

namespace {

// GEO-DEF-001: the 118 symbols in increasing order of atomic number, so that
// the atomic number is the position in the array plus one.
constexpr std::array<std::string_view, element_count> symbols{
    "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne", // 1-10
    "Na", "Mg", "Al", "Si", "P",  "S",  "Cl", "Ar", "K",  "Ca", // 11-20
    "Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", // 21-30
    "Ga", "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr", "Y",  "Zr", // 31-40
    "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", // 41-50
    "Sb", "Te", "I",  "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", // 51-60
    "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", // 61-70
    "Lu", "Hf", "Ta", "W",  "Re", "Os", "Ir", "Pt", "Au", "Hg", // 71-80
    "Tl", "Pb", "Bi", "Po", "At", "Rn", "Fr", "Ra", "Ac", "Th", // 81-90
    "Pa", "U",  "Np", "Pu", "Am", "Cm", "Bk", "Cf", "Es", "Fm", // 91-100
    "Md", "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", // 101-110
    "Rg", "Cn", "Nh", "Fl", "Mc", "Lv", "Ts", "Og",             // 111-118
};

} // namespace

std::optional<int> atomic_number(std::string_view symbol) noexcept {
    for (std::size_t index = 0; index < symbols.size(); ++index) {
        if (symbols[index] == symbol) {
            return static_cast<int>(index) + 1;
        }
    }
    return std::nullopt;
}

std::string_view element_symbol(int atomic_number) {
    if (atomic_number < 1 || atomic_number > element_count) {
        throw Error(ErrorKind::internal_error, "system: the atomic number " +
                                                   std::to_string(atomic_number) +
                                                   " is outside the range 1 to 118");
    }
    return symbols[static_cast<std::size_t>(atomic_number - 1)];
}

} // namespace mahoqc::system
