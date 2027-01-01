// The members of `results` of mahoqc-gausslet-cc and its warnings, docs/design/gausslet-cc.md,
// "Program".
#pragma once

#include "input.hpp"
#include "space.hpp"

#include "mahoqc/gausslet_cc/outside.hpp"
#include "mahoqc/io/output.hpp"

#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::app::gausslet_cc_program {

using gausslet_cc::Outside;

template <RealScalar Real> io::JsonValue hartree(const Real& x) {
    return io::quantity(x, "hartree");
}
template <RealScalar Real> io::JsonValue hartree(const std::optional<Real>& x) {
    return x ? hartree(*x) : io::JsonValue();
}

inline std::string_view kind(Outside outside) {
    switch (outside) {
    case Outside::computed:
        return "whole_basis";
    case Outside::nothing:
        return "whole_active";
    case Outside::left_out:
        break;
    }
    return "active_space";
}

// Why nothing is added for the functions outside, or null.
inline io::JsonValue reason(Outside outside, bool vectors) {
    switch (outside) {
    case Outside::computed:
        return {};
    case Outside::nothing:
        return io::JsonValue::string(
            "The active space has all empty orbitals of the basis: nothing is outside");
    case Outside::left_out:
        break;
    }
    return io::JsonValue::string(
        vectors ? "The run of the active space made no step in the whole basis, so there is no "
                  "second-order energy to correct with"
                : "random_vectors is 0: the energy is that of the active space alone");
}

template <RealScalar Real>
io::JsonValue energy_record(const Real& reference, const gausslet_cc::CoupledEnergy<Real>& energy,
                            bool vectors) {
    const bool none = energy.outside == Outside::left_out,
               computed = energy.outside == Outside::computed;
    io::JsonValue result = io::JsonValue::object();
    result.add("reference", hartree(reference));
    result.add("active_space", hartree(energy.active));
    result.add("outside", none ? io::JsonValue() : hartree(energy.doubles));
    result.add("singles_outside", none ? io::JsonValue() : hartree(energy.singles));
    result.add("correlation", hartree(energy.correlation));
    result.add("total", hartree(Real(reference + energy.correlation)));
    result.add("kind", io::JsonValue::string(kind(energy.outside)));
    result.add("reason", reason(energy.outside, vectors));
    result.add("outside_resolved",
               computed ? io::JsonValue::boolean(energy.resolved) : io::JsonValue());
    return result;
}

template <RealScalar Real, RealScalar Work>
io::JsonValue second_order_record(const GivenSpace<Real, Work>& given, const Real& active) {
    io::JsonValue result = io::JsonValue::object();
    const auto& whole = given.whole;
    result.add("whole_basis", whole ? hartree(whole->energy) : io::JsonValue());
    result.add("standard_deviation", whole ? hartree(whole->deviation) : io::JsonValue());
    result.add("left", hartree(given.left));
    result.add("active_space", hartree(active));
    return result;
}

template <RealScalar Real>
io::JsonValue ratio_record(const gausslet_cc::StepRatio<Real>& ratio,
                           const gausslet_cc::RatioRequest& request) {
    io::JsonValue result = io::JsonValue::object();
    result.add("value", io::real_value(ratio.value));
    result.add("standard_deviation", io::real_value(ratio.deviation));
    result.add("length", io::real_value(ratio.theta));
    result.add("length_second_order", io::real_value(ratio.theta_second));
    result.add("lowering", hartree(ratio.lowering));
    result.add("lowering_second_order", hartree(ratio.lowering_second));
    result.add("random_vectors", io::JsonValue::integer(request.vectors));
    result.add("length_vectors", io::JsonValue::integer(gausslet_cc::ratio_length_vectors));
    result.add("seed", io::JsonValue::integer(static_cast<Index>(request.seed)));
    io::JsonValue& inside = result.add("residual_in_space", io::JsonValue::object());
    inside.add("largest", hartree(ratio.inside.value));
    inside.add("limit", hartree(ratio.inside.limit));
    return result;
}

template <RealScalar Real>
io::JsonValue singles_record(const gausslet_cc::SinglesEnergy<Real>& singles) {
    io::JsonValue result = io::JsonValue::object();
    result.add("error_estimate", hartree(singles.error));
    io::JsonValue& orbitals = result.add("orbitals", io::JsonValue::array());
    for (const auto& orbital : singles.orbitals) {
        io::JsonValue& item = orbitals.append(io::JsonValue::object());
        item.add("iterations", io::JsonValue::integer(orbital.iterations));
        item.add("residual", io::real_value(orbital.residual));
        item.add("residual_limit", io::real_value(orbital.residual_limit));
    }
    return result;
}

template <RealScalar Real> io::JsonValue solver_record(const cc::Solution<Real>& ccsd) {
    io::JsonValue result = io::JsonValue::object();
    const auto& rows = ccsd.history;
    result.add("iterations", io::JsonValue::integer(gausslet::detail::size(rows.size())));
    result.add("residual", hartree(rows.back().residual));
    result.add("energy_change", hartree(rows.back().energy_change));
    io::JsonValue& history = result.add("history", io::JsonValue::array());
    for (const auto& row : rows) {
        io::JsonValue& item = history.append(io::JsonValue::object());
        item.add("iteration", io::JsonValue::integer(row.iteration));
        item.add("correlation_energy", hartree(row.correlation_energy));
        item.add("energy_change", hartree(row.energy_change));
        item.add("residual", hartree(row.residual));
        item.add("diis_pairs", io::JsonValue::integer(row.diis_pairs));
    }
    return result;
}

inline constexpr std::string_view triples_statement =
    "The triples correction belongs to the active space alone. Nothing is added for the functions "
    "outside, and no number of this record estimates what is missing.";

// `total` is that of `energy` with the correction.
template <RealScalar Real>
io::JsonValue triples_record(const cc::TriplesCorrection<Real>& triples, const Real& total) {
    io::JsonValue result = io::JsonValue::object();
    result.add("correction", hartree(triples.correction));
    result.add("connected", hartree(triples.connected));
    result.add("singles", hartree(triples.singles));
    result.add("fock", hartree(triples.fock));
    result.add("total", hartree(Real(total + triples.correction)));
    result.add("statement", io::JsonValue::string(triples_statement));
    return result;
}

template <RealScalar Real>
io::JsonValue active_record(const cc::CorrelationEnergy<Real>& energy, Index functions,
                            Index occupied, Index active) {
    io::JsonValue result = io::JsonValue::object();
    result.add("functions", io::JsonValue::integer(functions));
    result.add("occupied", io::JsonValue::integer(occupied));
    result.add("active", io::JsonValue::integer(active));
    result.add("singles", hartree(energy.singles));
    result.add("same_spin", hartree(energy.same_spin));
    result.add("opposite_spin", hartree(energy.opposite_spin));
    return result;
}

// The names of what no number of the output shows. The triples outside are zero for two electrons.
inline io::JsonValue not_estimated(Outside outside, bool step_judged, bool triples) {
    io::JsonValue result = io::JsonValue::array();
    const auto add = [&](const char* name) { result.append(io::JsonValue::string(name)); };
    for (const char* name : {"basis_and_box", "diagonal_rule", "coulomb_sum", "other_solutions"})
        add(name);
    if (outside == Outside::left_out)
        add("virtual_space");
    if (outside == Outside::computed && !step_judged)
        add("second_order_step");
    if (outside != Outside::nothing && triples)
        add("triples_outside");
    return result;
}

inline std::string statement(Outside outside) {
    std::string result;
    switch (outside) {
    case Outside::computed:
        result = "The correlation energy is a random number and no upper value. The printed "
                 "standard deviation is a first-order estimate for the lengths of the steps as "
                 "they are, and no bound. left is 6 percent of what was added to the energy of the "
                 "active space: an estimate of what the correction leaves, no bound, and not "
                 "subtracted.";
        break;
    case Outside::nothing:
        result = "The active space is the whole empty space of the basis. The correlation energy "
                 "contains no random number.";
        break;
    case Outside::left_out:
        result = "The correlation energy is that of the active space alone and contains no random "
                 "number.";
        break;
    }
    return result + " The errors named in not_estimated are shown by no number of this record.";
}

template <RealScalar Real>
void warn(const gausslet_cc::CoupledEnergy<Real>& energy, std::vector<std::string>& warnings) {
    if (energy.outside != Outside::computed)
        return;
    if (!energy.resolved)
        warnings.push_back("The second-order energy outside of the active space, " +
                           brief(energy.remainder) +
                           " hartree, is not below zero by three of its standard deviations; the "
                           "part outside is not resolved");
    if (energy.left > Real(1) / Real(5000))
        warnings.push_back("The correction for the functions outside leaves about " +
                           brief(energy.left) +
                           " hartree by its estimate, above 2e-04; the active space is too small");
}

} // namespace mahoqc::app::gausslet_cc_program
