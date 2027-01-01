// The members of `results` of mahoqc-gausslet-scf, its warnings and the text of a solution that is
// not converged, docs/design/gausslet-executable.md, "Output" and "Warnings, errors, exit status".
#pragma once

#include "../common/gausslet_line.hpp"
#include "input.hpp"

#include "mahoqc/gausslet_product/plan.hpp"
#include "mahoqc/gausslet_scf/solver.hpp"
#include "mahoqc/io/output.hpp"
#include "mahoqc/io/sidecar.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/system/elements.hpp"

#include <algorithm>
#include <array>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace mahoqc::app::gausslet_program {

template <RealScalar Real> io::JsonValue hartree(const Real& x) {
    return io::quantity(x, "hartree");
}
template <RealScalar Real> io::JsonValue hartree(const std::optional<Real>& x) {
    return x.has_value() ? hartree(*x) : io::JsonValue();
}
template <RealScalar Real>
io::JsonValue lengths(const std::vector<Real>& x, std::string_view unit = "bohr") {
    const std::array<Index, 1> shape{gausslet::detail::size(x.size())};
    return io::inline_array<Real>(x, shape, unit);
}

// GRH-EQ-002.
template <RealScalar Real>
io::JsonValue energy_record(const gausslet_scf::EnergyParts<Real>& energy) {
    io::JsonValue result = io::JsonValue::object();
    result.add("total", hartree(energy.total()));
    result.add("nuclear_repulsion", hartree(energy.nuclear));
    result.add("one_electron", hartree(energy.one_electron));
    result.add("two_electron", hartree(Real(energy.coulomb + energy.exchange)));
    result.add("kinetic", hartree(energy.kinetic));
    result.add("coulomb", hartree(energy.coulomb));
    result.add("exchange", hartree(energy.exchange));
    return result;
}

// The occupied orbitals as the solver returns them. `energies` are the eigenvalues of the symmetric
// part of the matrix among them, which is given as computed.
template <RealScalar Real>
io::JsonValue orbital_record(const linalg::Matrix<Real>& epsilon,
                             const io::JsonValue& coefficients) {
    const Index n = epsilon.rows();
    linalg::Matrix<Real> matrix(n, n);
    linalg::Vector<Real> energies(n);
    std::vector<Real> fock;
    for (Index b = 0; b < n; ++b)
        for (Index a = 0; a < n; ++a) {
            fock.push_back(epsilon(a, b));
            matrix(a, b) = epsilon(a, b) / 2 + epsilon(b, a) / 2;
        }
    linalg::symmetric_eigen(matrix.view(), energies.view());
    const std::array<Index, 1> levels{n};
    const std::array<Index, 2> square{n, n};
    io::JsonValue result = io::JsonValue::object();
    io::JsonValue& block = result.add("spatial", io::JsonValue::object());
    block.add("energies", io::inline_array<Real>({energies.data(), static_cast<std::size_t>(n)},
                                                 levels, "hartree"));
    io::JsonValue& occupations = block.add("occupations", io::JsonValue::array());
    for (Index a = 0; a < n; ++a)
        occupations.append(io::JsonValue::integer(2));
    block.add("fock", io::inline_array<Real>(fock, square, "hartree"));
    block.add("coefficients", coefficients);
    return result;
}

inline io::JsonValue applications_record(const gausslet_scf::Applications& x) {
    io::JsonValue result = io::JsonValue::object();
    result.add("one_body", io::JsonValue::integer(x.one_body));
    result.add("interaction", io::JsonValue::integer(x.interaction));
    return result;
}

template <RealScalar Real, RealScalar Work>
io::JsonValue solver_record(const gausslet_scf::ClosedShell<Real, Work>& solved) {
    io::JsonValue result = io::JsonValue::object();
    result.add("outcome", io::JsonValue::string("converged"));
    result.add("residual", hartree(solved.solution->residual));
    io::JsonValue& updates = result.add("updates", io::JsonValue::array());
    for (const gausslet_scf::ClosedShellUpdate<Real>& row : solved.history) {
        io::JsonValue& item = updates.append(io::JsonValue::object());
        item.add("vectors", io::JsonValue::integer(row.vectors));
        item.add("restarted", io::JsonValue::boolean(row.restarted));
        item.add("accepted", io::JsonValue::boolean(row.accepted));
        item.add("energy", hartree(row.energy));
        item.add("residual", hartree(row.residual));
        item.add("inside", hartree(row.inside));
        item.add("noise", hartree(row.noise));
        item.add("occupied", hartree(row.occupied));
        item.add("empty", hartree(row.empty));
    }
    io::JsonValue& applications =
        result.add("applications", applications_record(solved.applications));
    applications.add("rounding", applications_record(solved.rounding_applications));
    return result;
}

// What the run can estimate, and the names of what it cannot. No sum of both.
template <RealScalar Real, RealScalar Work>
io::JsonValue error_record(const gausslet_scf::ClosedShellSolution<Real, Work>& solution,
                           const Real& typical) {
    io::JsonValue result = io::JsonValue::object();
    const gausslet_scf::ClosedShellErrors<Work>& errors = solution.errors;
    io::JsonValue& arrays = result.add("arrays", io::JsonValue::object());
    arrays.add("kinetic", hartree(errors.kinetic));
    arrays.add("attraction", hartree(errors.attraction));
    arrays.add("metric", hartree(errors.metric));
    arrays.add("interaction", hartree(errors.interaction));
    arrays.add("weights", hartree(errors.weights));
    arrays.add("total", hartree(errors.arrays()));
    result.add("orthonormality", hartree(errors.orthonormality));
    result.add("convergence", hartree(solution.convergence));
    io::JsonValue& rounding = result.add("rounding", io::JsonValue::object());
    rounding.add("typical", hartree(typical));
    rounding.add("energy", hartree(solution.rounding.energy));
    rounding.add("residual", hartree(solution.rounding.residual));
    io::JsonValue& missing = result.add("not_estimated", io::JsonValue::array());
    for (const char* name : {"basis_and_box", "diagonal_rule", "coulomb_sum", "other_solutions"})
        missing.append(io::JsonValue::string(name));
    result.add("statement",
               io::JsonValue::string(
                   "The energy contains the errors named in not_estimated, and no number of this "
                   "record shows them. Converged means that the computed residual is small; it is "
                   "no proof of a minimum."));
    return result;
}

inline constexpr std::array<std::string_view, 3> axis_names{"x", "y", "z"};

// Of each nucleus from the nearest site that the basis has, in sites. The plan has the distance to
// the nearest integer, which is another one if the nucleus lies beyond the first or the last site.
template <RealScalar Real, RealScalar Work>
std::vector<Work> site_distances(const gausslet_product::AxisPlan<Real, Work>& axis) {
    const gausslet::CoordinateMap<Real, Work> map(axis.map);
    const Work first = math::from_integer<Work>(axis.sites.first);
    const Work last = math::from_integer<Work>(axis.sites.last);
    std::vector<Work> result = axis.distances;
    for (std::size_t a = 0; a < result.size(); ++a) {
        const Real& x = axis.projections[static_cast<std::size_t>(axis.projection[a])];
        const Work u = map.reference(math::convert<Work>(x)).value;
        if (u < first)
            result[a] = first - u;
        else if (u > last)
            result[a] = u - last;
    }
    return result;
}

template <RealScalar Real, RealScalar Work>
io::JsonValue basis_record(const gausslet_product::ProductPlan<Real, Work>& plan,
                           const GaussletLine<Work>& line) {
    io::JsonValue result = io::JsonValue::object();
    result.add("functions", io::JsonValue::integer(plan.sizes().functions));
    io::JsonValue& axes = result.add("axes", io::JsonValue::array());
    for (std::size_t i = 0; i < 3; ++i) {
        const gausslet_product::AxisPlan<Real, Work>& axis = plan.axes()[i];
        io::JsonValue& item = axes.append(io::JsonValue::object());
        item.add("axis", io::JsonValue::string(axis_names[i]));
        item.add("centers", lengths(axis.map.centers));
        item.add("cores", lengths(axis.map.cores));
        item.add("strength", io::real_value(*axis.map.strength));
        item.add("spacing", io::quantity(axis.map.spacing, "bohr"));
        io::JsonValue& sites = item.add("sites", io::JsonValue::object());
        sites.add("first", io::JsonValue::integer(axis.sites.first));
        sites.add("last", io::JsonValue::integer(axis.sites.last));
        io::JsonValue& distances = item.add("nearest_site", io::JsonValue::array());
        for (const Work& distance : site_distances(axis))
            distances.append(io::real_value(distance));
    }
    io::JsonValue& name = result.add("line", io::JsonValue::object());
    name.add("name", io::JsonValue::string(line.name));
    io::JsonValue& bank = name.add("bank", io::JsonValue::array());
    for (const std::string& filter : line.bank)
        bank.append(io::JsonValue::string(filter));
    name.add("stages", io::JsonValue::integer(line.line.expansion.stages));
    io::JsonValue& width = name.add("width", io::JsonValue::object());
    width.add("numerator", io::JsonValue::integer(line.line.expansion.width.numerator));
    width.add("denominator", io::JsonValue::integer(line.line.expansion.width.denominator));
    return result;
}

// The warnings that are known before any integral.
template <RealScalar Real, RealScalar Work>
void warn_of_plan(const system::Molecule<Real>& molecule,
                  const gausslet_product::ProductPlan<Real, Work>& plan,
                  std::vector<std::string>& warnings) {
    std::array<std::vector<Work>, 3> distances;
    for (std::size_t i = 0; i < 3; ++i)
        distances[i] = site_distances(plan.axes()[i]);
    for (std::size_t a = 0; a < molecule.nuclei().size(); ++a)
        for (std::size_t i = 0; i < 3; ++i) {
            const Work& distance = distances[i][a];
            if (distance > Work(1) / 1024)
                warnings.push_back("Nucleus " + std::to_string(a) + " is " + brief(distance) +
                                   " sites from the nearest site of axis " +
                                   std::string(axis_names[i]) +
                                   "; the shares of the error were not measured for such a basis");
        }
    std::vector<Index> heavy;
    for (const auto& nucleus : molecule.nuclei()) {
        const Index z = nucleus.atomic_number;
        if (z <= 4 || std::find(heavy.begin(), heavy.end(), z) != heavy.end())
            continue;
        heavy.push_back(z);
        warnings.push_back("Element " + std::string(system::element_symbol(static_cast<int>(z))) +
                           ": the settings were measured for charges up to 4 only");
    }
}

// Those of a converged solution. `last` is its update.
template <RealScalar Real>
void warn_of_solution(const gausslet_scf::ClosedShellUpdate<Real>& last,
                      std::vector<std::string>& warnings) {
    if (last.empty.has_value() && last.occupied.has_value() && *last.empty < *last.occupied)
        warnings.push_back("An empty level of the trial space lies below an occupied one; try "
                           "another start");
    if constexpr (scalar_traits<Real>::name == "binary32")
        warnings.push_back("binary32: the typical rounding of the energy is " + brief(*last.noise) +
                           " hartree");
    warnings.push_back("Stability of the RHF solution was not tested");
}

template <RealScalar Real, RealScalar Work>
[[noreturn]] void refuse_unconverged(const gausslet_scf::ClosedShell<Real, Work>& solved,
                                     const Real& threshold) {
    std::string text = "The solution is not converged: ";
    if (solved.outcome == gausslet_scf::Outcome::limit_reached) {
        text += "limit_reached, method.max_iterations updates were made";
    } else {
        using enum gausslet_scf::StallReason;
        text += "stalled, ";
        switch (*solved.reason) {
        case small_problem:
            text += "small_problem, the equations in the trial space were not solved";
            break;
        case orthonormality:
            text += "orthonormality, the vectors could not be made orthonormal";
            break;
        case energy_rise:
            text += "energy_rise, the energy rose beyond its rounding";
            break;
        case no_direction:
            text += "no_direction, no new trial vector is left";
            break;
        }
    }
    text += "; updates: " + std::to_string(solved.history.size());
    const gausslet_scf::ClosedShellUpdate<Real>* accepted = nullptr;
    for (const auto& row : solved.history)
        if (row.accepted)
            accepted = &row;
    if (accepted == nullptr)
        text += "; none was accepted";
    else
        text += "; residual " + brief(*accepted->residual) + " hartree with the threshold " +
                brief(threshold) + ", last accepted energy " + format_decimal(*accepted->energy) +
                " hartree";
    throw Error(ErrorKind::not_converged,
                text + ". Nothing was written; try another start or other limits");
}

} // namespace mahoqc::app::gausslet_program
