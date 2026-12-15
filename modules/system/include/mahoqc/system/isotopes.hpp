#pragma once
// Neutral-atom masses, docs/design/gradients.md, Isotope mass data.
#include "mahoqc/core/constants.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/index.hpp"
#include <optional>
#include "mahoqc/io/sha256.hpp"
#include "mahoqc/io/values.hpp"
#include <filesystem>
#include <fstream>
#include <map>

namespace mahoqc::system {
inline constexpr auto isotope_file = "most-abundant-isotopes.json";
inline constexpr auto isotope_digest =
    "548403ef57d066d0940ef85734703ef398aaf1f0e115edb195a825cb59eb7aa3";

template <RealScalar R> struct AtomicMass {
    R unified, electron;
    std::optional<Index> mass_number;
};

template <RealScalar R> using IsotopeTable = std::map<int, AtomicMass<R>>;

// The pinned digest authenticates the exact grammar checked by check-isotope-data.py.
template <RealScalar R> IsotopeTable<R> read_isotopes(const std::filesystem::path& directory) {
    std::ifstream file(directory / isotope_file, std::ios::binary);
    std::string bytes;
    if (!file || !std::getline(file, bytes, '\0') || !file.eof()) {
        throw Error(ErrorKind::io_failure, "Cannot read isotope masses", "frequencies.masses");
    }
    if (io::sha256_hex(bytes) != isotope_digest) {
        throw Error(ErrorKind::invalid_input, "Isotope mass SHA-256 mismatch",
                    "frequencies.masses");
    }
    const auto data = io::parse_json(bytes);
    IsotopeTable<R> table;
    const R conversion = constants::UnitConversion<R>::atomic_mass_unit_to_electron_mass();
    for (const auto& row : data.find("elements")->elements()) {
        // Append the decimal exponent before the single working-type rounding (FRQ-EQ-002).
        const R unified =
            parse_decimal<R>(io::read_string(*row.find("atomic_mass"), "atomic_mass") + "e-6");
        table.emplace(
            static_cast<int>(io::read_integer(*row.find("atomic_number"), "atomic_number")),
            AtomicMass<R>{unified, unified * conversion,
                          io::read_integer(*row.find("mass_number"), "mass_number")});
    }
    return table;
}
} // namespace mahoqc::system
