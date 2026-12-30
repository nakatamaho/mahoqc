// The members of `results` of mahoqc-gausslet-mp2 and its warning, docs/design/gausslet-mp2.md,
// "Program".
#pragma once

#include "input.hpp"

#include "mahoqc/gausslet_mp2/active_space.hpp"
#include "mahoqc/gausslet_mp2/remainder.hpp"
#include "mahoqc/io/output.hpp"
#include "mahoqc/io/sidecar.hpp"

#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace mahoqc::app::gausslet_mp2_program {

template <RealScalar Real> io::JsonValue hartree(const Real& x) {
    return io::quantity(x, "hartree");
}
template <RealScalar Real> io::JsonValue plain_list(const linalg::Vector<Real>& x) {
    io::JsonValue result = io::JsonValue::array();
    for (Index k = 0; k < x.size(); ++k)
        result.append(io::real_value(x(k)));
    return result;
}

// Why there is no step in the whole empty space. Empty if there is one.
enum class NoStep { none, not_requested, whole_space, vanishes };

inline std::string_view reason(NoStep why) {
    switch (why) {
    case NoStep::none:
        break;
    case NoStep::not_requested:
        return "random_vectors is 0: the energy is that of the space alone";
    case NoStep::whole_space:
        return "The space has all empty orbitals of the basis: there is nothing left for a step";
    case NoStep::vanishes:
        return "The step vanishes for all vectors that give its length";
    }
    return "";
}

// `energy` is that of the space; `step` is absent if there is none.
template <RealScalar Real>
io::JsonValue energy_record(const Real& reference, const gausslet_mp2::SpaceEnergy<Real>& energy,
                            const gausslet_mp2::StepEnergy<Real>* step, NoStep why) {
    const Real correlation = step != nullptr ? step->correlation : energy.correlation;
    io::JsonValue result = io::JsonValue::object();
    result.add("hartree_fock", hartree(reference));
    result.add("space", hartree(energy.correlation));
    result.add("step", step != nullptr ? hartree(Real(-step->first->mean)) : io::JsonValue());
    result.add("correlation", hartree(correlation));
    result.add("total", hartree(Real(reference + correlation)));
    result.add("kind", io::JsonValue::string(step != nullptr ? "one_step" : "space"));
    result.add("reason", step != nullptr ? io::JsonValue() : io::JsonValue::string(reason(why)));
    return result;
}

template <RealScalar Real>
io::JsonValue pair_records(const gausslet_mp2::SpaceEnergy<Real>& energy,
                           const gausslet_mp2::StepEnergy<Real>* step) {
    io::JsonValue result = io::JsonValue::array();
    for (std::size_t p = 0; p < energy.pairs.size(); ++p) {
        const gausslet_mp2::PairEnergy<Real>& pair = energy.pairs[p];
        io::JsonValue& item = result.append(io::JsonValue::object());
        item.add("i", io::JsonValue::integer(pair.i));
        item.add("j", io::JsonValue::integer(pair.j));
        const auto part = [&](std::string_view key, const Real& inside, const Real* change) {
            io::JsonValue& spin = item.add(key, io::JsonValue::object());
            spin.add("space", hartree(inside));
            spin.add("step", change != nullptr ? hartree(*change) : io::JsonValue());
        };
        part("singlet", pair.singlet, step != nullptr ? &step->pairs[p].singlet : nullptr);
        part("triplet", pair.triplet, step != nullptr ? &step->pairs[p].triplet : nullptr);
    }
    return result;
}

struct Counts {
    Index given;
    gausslet_mp2::LeftOut left_out;
    Index independent, kept;
};

// `occupations` are those of the natural orbitals of all independent functions.
template <RealScalar Real>
io::JsonValue space_record(const Counts& counts, const linalg::Vector<Real>& occupations) {
    io::JsonValue result = io::JsonValue::object();
    result.add("given", io::JsonValue::integer(counts.given));
    result.add("occupied", io::JsonValue::integer(counts.left_out.occupied));
    result.add("dependent", io::JsonValue::integer(counts.left_out.dependent));
    result.add("independent", io::JsonValue::integer(counts.independent));
    result.add("kept", io::JsonValue::integer(counts.kept));
    result.add("occupations", plain_list(occupations));
    return result;
}

template <RealScalar Real>
io::JsonValue step_record(const gausslet_mp2::StepEnergy<Real>& step,
                          const Request<Real>& request) {
    io::JsonValue result = io::JsonValue::object();
    result.add("lowering", hartree(step.first->mean));
    result.add("standard_deviation", hartree(step.first->deviation));
    result.add("length", io::real_value(step.length.theta));
    result.add("random_vectors", io::JsonValue::integer(request.step.vectors));
    result.add("length_vectors", io::JsonValue::integer(gausslet_mp2::length_vectors));
    result.add("seed", io::JsonValue::integer(static_cast<Index>(request.step.seed)));
    io::JsonValue& inside = result.add("residual_in_space", io::JsonValue::object());
    inside.add("largest", hartree(step.length.inside));
    inside.add("limit", hartree(step.length.inside_limit));
    io::JsonValue left;
    if (step.second) {
        left = io::JsonValue::object();
        left.add("lowering", hartree(step.second->mean));
        left.add("standard_deviation", hartree(step.second->deviation));
        left.add("magnitude", hartree(*step.left()));
        left.add("random_vectors", io::JsonValue::integer(request.step.second_vectors));
    }
    result.add("left", std::move(left));
    return result;
}

// The names of what no number of the output shows.
inline io::JsonValue not_estimated(bool space_is_judged) {
    io::JsonValue result = io::JsonValue::array();
    for (const char* name : {"basis_and_box", "diagonal_rule", "coulomb_sum", "other_solutions"})
        result.append(io::JsonValue::string(name));
    if (!space_is_judged)
        result.append(io::JsonValue::string("virtual_space"));
    return result;
}

inline constexpr std::string_view one_step_statement =
    "The correlation energy is a random number with the printed standard deviation and by itself "
    "no "
    "upper value. The deviation is that for the fixed length of the step; it does not contain how "
    "the length varies with its own vectors. The errors named in not_estimated are shown by no "
    "number of this record.";
inline constexpr std::string_view space_statement =
    "The correlation energy is that of the stated space of virtual functions and contains no "
    "random "
    "number. The errors named in not_estimated are shown by no number of this record.";

inline constexpr std::string_view order_of_integrals =
    "Functions: occupied orbitals, canonical, frozen ones first, then active virtual orbitals by "
    "level, from zero. (pq|rs) in chemists' order for p <= q, r <= s and pq <= rs with "
    "pq = q(q+1)/2+p is the number rs(rs+1)/2+pq. Every other element is one of these.";

// The active space with its files, which have temporary names until they are published.
template <RealScalar Real, RealScalar Work> struct ActiveSpace {
    gausslet_mp2::VirtualSpace<Real, Work> space;
    linalg::Vector<Real> occupations; // of all natural orbitals from which it was cut
    Real correlation;
};

template <RealScalar Real>
io::JsonValue stage(std::span<const Real> values, const std::vector<Index>& shape,
                    std::string_view unit, std::string_view quantity,
                    const io::OutputOptions& output, std::vector<io::StagedSideCar>& files) {
    const std::array<std::span<const Real>, 1> pieces{values};
    files.push_back(io::stage_side_car<Real>(pieces, shape, unit, quantity, output));
    return files.back().description();
}
template <RealScalar Real>
io::JsonValue stage(const linalg::Matrix<Real>& x, std::string_view unit, std::string_view quantity,
                    const io::OutputOptions& output, std::vector<io::StagedSideCar>& files) {
    const std::span<const Real> values(x.view().data(),
                                       static_cast<std::size_t>(x.rows() * x.columns()));
    return stage<Real>(values, {x.rows(), x.columns()}, unit, quantity, output, files);
}

template <RealScalar Real, RealScalar Work>
io::JsonValue active_record(const gausslet_mp2::Reference<Real, Work>& reference,
                            const ActiveSpace<Real, Work>& active, bool integrals,
                            const Real& repulsion, const io::OutputOptions& output,
                            std::vector<io::StagedSideCar>& files) {
    const Index occupied = reference.occupied(), size = active.space.size();
    std::vector<Real> levels;
    for (Index a = 0; a < occupied; ++a)
        levels.push_back(reference.levels()(a));
    for (Index a = 0; a < size; ++a)
        levels.push_back(active.space.levels(a));
    const std::array<Index, 1> shape{occupied + size};
    io::JsonValue result = io::JsonValue::object();
    result.add("frozen", io::JsonValue::integer(reference.frozen()));
    result.add("occupied", io::JsonValue::integer(occupied));
    result.add("active", io::JsonValue::integer(size));
    result.add("correlation", hartree(active.correlation));
    result.add("nuclear_repulsion", hartree(repulsion));
    result.add("levels", io::inline_array<Real>(levels, shape, "hartree"));
    result.add("occupations", plain_list(active.occupations));
    result.add("orbitals", stage(active.space.vectors, "dimensionless", "gausslet_active_orbitals",
                                 output, files));
    result.add("rotation", stage(reference.rotation(), "dimensionless", "gausslet_active_rotation",
                                 output, files));
    if (integrals) {
        const gausslet_mp2::ActiveHamiltonian<Real> h =
            gausslet_mp2::active_hamiltonian(reference, active.space);
        result.add("order", io::JsonValue::string(order_of_integrals));
        result.add("one_body",
                   stage(h.one_body, "hartree", "gausslet_active_one_body", output, files));
        result.add("two_body", stage<Real>(h.two_body, {gausslet::detail::size(h.two_body.size())},
                                           "hartree", "gausslet_active_two_body", output, files));
    } else {
        for (const char* key : {"order", "one_body", "two_body"})
            result.add(key, io::JsonValue());
    }
    return result;
}

// Above 5e-5 hartree.
template <RealScalar Real>
void warn_of_step(const gausslet_mp2::StepEnergy<Real>& step, std::vector<std::string>& warnings) {
    const std::optional<Real> left = step.left();
    if (left && *left > Real(1) / Real(20000))
        warnings.push_back("One step leaves about " + brief(*left) +
                           " hartree by its estimate, above 5e-05; the space of virtual functions "
                           "is too poor for one step");
}

} // namespace mahoqc::app::gausslet_mp2_program
