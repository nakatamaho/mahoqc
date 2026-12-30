// The section `gausslet_cc` of mahoqc-gausslet-cc, docs/design/gausslet-cc.md, "Program". The echo
// gets every default.
#pragma once

#include "../common/gausslet_program.hpp"

#include "mahoqc/gausslet_cc/outside.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/output.hpp"
#include "mahoqc/io/values.hpp"
#include "mahoqc/system/molecule.hpp"

#include <cstdint>
#include <limits>
#include <string>
#include <string_view>
#include <utility>

namespace mahoqc::app::gausslet_cc_program {

using gausslet_program::brief;
using gausslet_program::Section;

inline constexpr std::string_view space_key = "gausslet_cc.space";
inline constexpr std::string_view memory_key = "gausslet_cc.memory_mib";

template <RealScalar Real> struct Request {
    std::string space;
    Index occupied;
    bool triples;
    gausslet_cc::RatioRequest ratio; // without vectors nothing outside of the active space
    // The residual follows from the number of orbitals, the limit of the memory from the plan.
    cc::SolverOptions<Real> solver;
    Index bytes;
};

// The keys of `gausslet_cc` with their ranges, before any file is read. The echo in `parts` is
// completed.
template <RealScalar Real>
Request<Real> read_request(const io::Input<Real>& input, const system::Molecule<Real>& molecule,
                           io::OutputParts& parts) {
    constexpr Index most = std::numeric_limits<Index>::max();
    Request<Real> request{};
    request.occupied = gausslet_program::closed_shell(molecule);
    const io::JsonValue& value = gausslet_program::required_object(input.echo, "gausslet_cc");
    io::require_known_keys(
        value,
        {"space", "model", "random_vectors", "seed", "max_iterations", "diis_size", "memory_mib"},
        "gausslet_cc");
    Section section(value, "gausslet_cc");
    request.space = section.text("space");
    if (request.space.empty() || request.space.find('\0') != std::string::npos)
        io::throw_invalid_input(std::string(space_key), "Expected a nonempty path");
    std::string model = "ccsd";
    if (value.find("model") != nullptr)
        model = section.text("model");
    else
        section.echo.add("model", io::JsonValue::string(model));
    if (model != "ccsd" && model != "ccsd(t)")
        io::throw_invalid_input("gausslet_cc.model", "Expected ccsd or ccsd(t)");
    request.triples = model == "ccsd(t)";
    request.ratio.vectors = section.integer("random_vectors", 0, gausslet_mp2::most_vectors, 16);
    if (request.ratio.vectors > 0 && request.ratio.vectors < 8)
        io::throw_invalid_input("gausslet_cc.random_vectors", "Expected 0 or at least 8 vectors");
    request.ratio.seed = static_cast<std::uint64_t>(section.integer("seed", 0, most, 1));
    request.solver.max_iterations =
        section.integer("max_iterations", 2, most, request.solver.max_iterations);
    request.solver.diis_size = section.integer("diis_size", 0, 8, request.solver.diis_size);
    request.bytes = section.integer("memory_mib", 1, most / gausslet_program::mebibyte, 16384) *
                    gausslet_program::mebibyte;

    io::JsonValue echo = io::JsonValue::object();
    for (const io::JsonMember& member : input.echo.members())
        echo.add(member.key, member.key == "gausslet_cc" ? std::move(section.echo) : member.value);
    parts.input = std::move(echo);
    parts.thresholds = io::JsonValue::object();
    return request;
}

} // namespace mahoqc::app::gausslet_cc_program
