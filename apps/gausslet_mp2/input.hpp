// The section `gausslet_mp2` of mahoqc-gausslet-mp2, docs/design/gausslet-mp2.md, "Program". The
// echo gets every default.
#pragma once

#include "../common/gausslet_program.hpp"

#include "mahoqc/gausslet_mp2/remainder.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/output.hpp"
#include "mahoqc/io/values.hpp"
#include "mahoqc/system/molecule.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace mahoqc::app::gausslet_mp2_program {

using gausslet_program::brief;
using gausslet_program::Section;

inline constexpr std::string_view reference_key = "gausslet_mp2.reference";
inline constexpr std::string_view functions_key = "gausslet_mp2.functions";
inline constexpr std::string_view memory_key = "gausslet_mp2.memory_mib";
inline constexpr std::string_view space_key = "gausslet_mp2.space";

// Exactly one of `orbitals` and `occupation`.
template <RealScalar Real> struct ActiveRequest {
    std::optional<Index> orbitals;
    std::optional<Real> occupation;
    bool integrals;

    std::string key() const {
        return orbitals ? "gausslet_mp2.active.orbitals" : "gausslet_mp2.active.occupation";
    }
};

template <RealScalar Real> struct Request {
    std::string reference;
    Index occupied, frozen;
    std::vector<gausslet_mp2::FunctionShell<Real>> shells;
    Index functions;                // of all shells
    Index space;                    // of the first cut; `functions` for none
    gausslet_mp2::StepRequest step; // without vectors for the mean no step
    std::optional<ActiveRequest<Real>> active;
    Index bytes;
};

template <RealScalar Real>
std::vector<gausslet_mp2::FunctionShell<Real>> read_functions(const io::JsonValue& functions,
                                                              Index atoms) {
    const std::string location(functions_key);
    io::require_kind(functions, io::JsonKind::array, location);
    std::vector<gausslet_mp2::FunctionShell<Real>> result;
    for (const io::JsonValue& item : functions.elements()) {
        const std::string where = io::element_location(location, result.size());
        io::require_kind(item, io::JsonKind::object, where);
        io::require_known_keys(item, {"atom", "angular_momentum", "exponents"}, where);
        Section section(item, where);
        const Index atom = section.integer("atom", 0, atoms - 1);
        const Index l = section.integer("angular_momentum", 0, std::numeric_limits<Index>::max());
        if (l > basis::max_angular_momentum)
            throw Error(ErrorKind::unsupported,
                        "Angular momentum above " + std::to_string(basis::max_angular_momentum),
                        section.path("angular_momentum"));
        const io::JsonValue& exponents = section.at("exponents");
        const std::string list = section.path("exponents");
        io::require_kind(exponents, io::JsonKind::array, list);
        std::vector<Real> values;
        for (const io::JsonValue& x : exponents.elements()) {
            const std::string place = io::element_location(list, values.size());
            values.push_back(io::read_real<Real>(x, place));
            if (!(math::is_finite(values.back()) && values.back() > 0))
                io::throw_invalid_input(place, "Expected a positive number");
        }
        if (values.empty())
            io::throw_invalid_input(list, "Expected at least one exponent");
        result.push_back({atom, static_cast<int>(l), std::move(values)});
    }
    if (result.empty())
        io::throw_invalid_input(location, "Expected at least one shell of functions");
    return result;
}

// Zero, or `least` to 2^24 vectors.
inline Index read_vectors(Section& section, std::string_view key, Index least, Index fallback) {
    const Index count = section.integer(key, 0, gausslet_mp2::most_vectors, fallback);
    if (count > 0 && count < least)
        io::throw_invalid_input(section.path(key),
                                "Expected 0 or at least " + std::to_string(least) + " vectors");
    return count;
}

template <RealScalar Real>
ActiveRequest<Real> read_active(const io::JsonValue& active, io::JsonValue& echo) {
    const std::string location = "gausslet_mp2.active";
    io::require_kind(active, io::JsonKind::object, location);
    io::require_known_keys(active, {"orbitals", "occupation", "integrals"}, location);
    if ((active.find("orbitals") != nullptr) == (active.find("occupation") != nullptr))
        io::throw_invalid_input(location, "Expected exactly one of orbitals and occupation");
    Section section(active, location);
    ActiveRequest<Real> result{};
    if (active.find("orbitals") != nullptr)
        result.orbitals = section.integer("orbitals", 1, std::numeric_limits<Index>::max());
    else
        result.occupation = section.positive<Real>("occupation");
    result.integrals = section.flag("integrals", false);
    echo = std::move(section.echo);
    return result;
}

// The keys of `gausslet_mp2` with their ranges, before any file is read. The echo in `parts` is
// completed.
template <RealScalar Real>
Request<Real> read_request(const io::Input<Real>& input, const system::Molecule<Real>& molecule,
                           io::OutputParts& parts) {
    constexpr Index most = std::numeric_limits<Index>::max();
    Request<Real> request{};
    request.occupied = gausslet_program::closed_shell(molecule);
    const io::JsonValue& value = gausslet_program::required_object(input.echo, "gausslet_mp2");
    io::require_known_keys(value,
                           {"reference", "frozen_core", "functions", "space", "random_vectors",
                            "seed", "second_step_vectors", "active", "memory_mib"},
                           "gausslet_mp2");
    Section section(value, "gausslet_mp2");
    request.reference = section.text("reference");
    if (request.reference.empty() || request.reference.find('\0') != std::string::npos)
        io::throw_invalid_input(std::string(reference_key), "Expected a nonempty path");
    request.frozen = section.integer("frozen_core", 0, request.occupied - 1, 0);
    request.shells = read_functions<Real>(section.at("functions"),
                                          gausslet::detail::size(molecule.nuclei().size()));
    section.echo.add("functions", section.at("functions"));
    for (const auto& shell : request.shells)
        request.functions += (2 * Index(shell.angular_momentum) + 1) *
                             gausslet::detail::size(shell.exponents.size());
    request.space = section.integer("space", 1, most, request.functions);
    request.step.vectors = read_vectors(section, "random_vectors", 16, 128);
    request.step.seed = static_cast<std::uint64_t>(section.integer("seed", 0, most, 1));
    request.step.second_vectors =
        read_vectors(section, "second_step_vectors", 4, request.step.vectors > 0 ? 8 : 0);
    if (request.step.second_vectors > 0 && request.step.vectors == 0)
        io::throw_invalid_input("gausslet_mp2.second_step_vectors",
                                "There is no second step without random_vectors for the first");
    if (const io::JsonValue* active = value.find("active")) {
        io::JsonValue echo;
        request.active = read_active<Real>(*active, echo);
        section.echo.add("active", std::move(echo));
    }
    request.bytes = section.integer("memory_mib", 1, most / gausslet_program::mebibyte, 2048) *
                    gausslet_program::mebibyte;

    io::JsonValue echo = io::JsonValue::object();
    for (const io::JsonMember& member : input.echo.members())
        echo.add(member.key, member.key == "gausslet_mp2" ? std::move(section.echo) : member.value);
    parts.input = std::move(echo);
    parts.thresholds = io::JsonValue::object();
    return request;
}

} // namespace mahoqc::app::gausslet_mp2_program
