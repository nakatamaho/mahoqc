#ifndef MAHOQC_POSTHF_TESTS_BUILDER_CHECK_HPP
#define MAHOQC_POSTHF_TESTS_BUILDER_CHECK_HPP

// mp2 beside make_spin_reference, for the calls that go through with_builder: what the builder
// refuses, mp2 refuses with the same kind, text and location; what it accepts has the same
// measured values, bit for bit. mp2 with the reference of the builder then gives every number of
// mp2, or its error. docs/verification/mp2-gradients.md, "Tests of part A" and "Part D, step 2".

#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/posthf/spin_reference.hpp"

#include <algorithm>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>

namespace mahoqc::posthf::test {

// Equal numbers, zeros with the same sign. Not for a NaN.
template <RealScalar R> bool same_bits(const R& a, const R& b) {
    const auto negative = [](const R& zero) -> bool { return math::atan2(zero, R(-1)) < R(0); };
    return a == b && (!(a == R(0)) || negative(a) == negative(b));
}
template <RealScalar R> bool same_vector(const linalg::Vector<R>& a, const linalg::Vector<R>& b) {
    if (a.size() != b.size())
        return false;
    for (Index i = 0; i < a.size(); ++i)
        if (!same_bits(a(i), b(i)))
            return false;
    return true;
}
template <RealScalar R> bool same_matrix(const linalg::Matrix<R>& a, const linalg::Matrix<R>& b) {
    if (a.rows() != b.rows() || a.columns() != b.columns())
        return false;
    for (Index j = 0; j < a.columns(); ++j)
        for (Index i = 0; i < a.rows(); ++i)
            if (!same_bits(a(i, j), b(i, j)))
                return false;
    return true;
}

template <RealScalar R>
void same_values(const Mp2ReferenceValues<R>& a, const Mp2ReferenceValues<R>& b) {
    const auto spin = [](const Mp2Selection<R>& x, const Mp2Selection<R>& y) {
        return x.frozen == y.frozen && x.active_occupied == y.active_occupied &&
               x.active_virtual == y.active_virtual && x.gap == y.gap &&
               x.freeze_gap == y.freeze_gap;
    };
    bool equal = spin(a.alpha, b.alpha) && spin(a.beta, b.beta) &&
                 a.canonical_defect == b.canonical_defect && a.energy_change == b.energy_change &&
                 a.orbital_gradient == b.orbital_gradient && a.resolution == b.resolution &&
                 a.gap == b.gap && a.metric == b.metric &&
                 a.open_shell.has_value() == b.open_shell.has_value();
    if (equal && a.open_shell) {
        const Mp2OpenShell<R>&x = *a.open_shell, &y = *b.open_shell;
        equal = x.metric == y.metric && x.semicanonical_metric == y.semicanonical_metric &&
                x.stationarity == y.stationarity && x.stationarity_sum == y.stationarity_sum &&
                x.stationarity_scale == y.stationarity_scale &&
                x.stationarity_limit == y.stationarity_limit && x.reduction == y.reduction &&
                x.reduction_limit == y.reduction_limit && x.scale == y.scale &&
                x.fock_coupling == y.fock_coupling && same_vector(x.energies[0], y.energies[0]) &&
                same_vector(x.energies[1], y.energies[1]);
    }
    if (!equal)
        throw std::runtime_error("mp2 and make_spin_reference measured different values");
}

// The labels of semicanonical orbitals: in the occupied and in the virtual space the labels of
// the SCF orbitals in another order, the copies of a species by ascending level, and every
// orbital made of orbitals of its own species and, unless the species is a pair, row.
template <RealScalar R> bool labels_follow(const SpinOrbitals<R>& set, const Mp2Reference<R>& ref) {
    const auto& from = ref.result.labels[0];
    const Index n = std::ssize(from);
    const auto of = [&](const std::vector<scf::OrbitalLabel>& labels, Index p) {
        const auto& l = labels[static_cast<std::size_t>(p)];
        return std::array<Index, 3>{static_cast<Index>(l.species), l.row, l.copy};
    };
    for (Index q = 0; q < n; ++q) {
        const auto label = of(set.labels, q);
        const Index first = q < set.occupied ? 0 : set.occupied,
                    last = q < set.occupied ? set.occupied : n;
        int before = 0, after = 0;
        for (Index p = first; p < last; ++p) {
            const auto old = of(from, p), other = of(set.labels, p);
            before += old == label;
            after += other == label;
            if (other[0] == label[0] && other[1] == label[1] && other[2] < label[2] &&
                set.energies(p) > set.energies(q))
                return false;
            const bool pair = ref.adapted->blocks[static_cast<std::size_t>(label[0])].paired;
            if (!(set.rotation(p, q) == R(0)) &&
                (old[0] != label[0] || (!pair && old[1] != label[1])))
                return false;
        }
        if (before != 1 || after != 1)
            return false;
    }
    return true;
}

// The parts of a reference against the SCF result that it was made from.
template <RealScalar R> void same_parts(const SpinReference<R>& x, const Mp2Reference<R>& ref) {
    const auto check = [](bool ok, const char* what) {
        if (!ok)
            throw std::runtime_error(std::string("spin reference: ") + what);
    };
    const auto& s = ref.result;
    const Index n = s.coefficients.columns();
    const bool open = ref.options.method == scf::Method::rohf;
    const std::array<Index, 2> occupied{ref.problem.n_alpha, ref.problem.n_beta};
    const auto equal = [](const auto& a, const auto& b) {
        return std::ranges::equal(a, b, [](const auto& l, const auto& r) {
            return l.species == r.species && l.copy == r.copy && l.row == r.row;
        });
    };
    check(x.method == ref.options.method && x.spin_summed == (x.method == scf::Method::rhf) &&
              x.spins.size() == (x.spin_summed ? 1U : 2U),
          "sets");
    check(open ? same_matrix(x.common.coefficients, s.coefficients) &&
                     x.common.closed == occupied[1] && x.common.open == occupied[0] - occupied[1] &&
                     x.common.virtuals == n - occupied[0] && equal(x.common.labels, s.labels[0])
               : x.common.coefficients.rows() == 0 && x.common.labels.empty(),
          "common orbitals");
    for (std::size_t spin = 0; spin < x.spins.size(); ++spin) {
        const SpinOrbitals<R>& set = x.spins[spin];
        check(set.occupied == occupied[spin] && set.labels.size() == s.labels[0].size() &&
                  (open ? labels_follow(set, ref) : equal(set.labels, s.labels[spin])),
              "occupied orbitals and labels");
        const Index k = s.coefficients.rows();
        check(set.density.rows() == k && set.density.columns() == k && set.fock_ao.rows() == k &&
                  set.fock_ao.columns() == k,
              "shapes over the functions");
        const auto& frozen = (spin ? x.measured.beta : x.measured.alpha).frozen;
        std::vector<Index> all = set.frozen, wanted(static_cast<std::size_t>(set.occupied));
        all.insert(all.end(), set.active.begin(), set.active.end());
        std::ranges::sort(all);
        std::iota(wanted.begin(), wanted.end(), Index(0));
        check(set.frozen == frozen && all == wanted && std::ranges::is_sorted(set.active),
              "frozen and active columns");
        if (open) {
            linalg::Matrix<R> turned(s.coefficients.rows(), n);
            linalg::multiply(linalg::Transpose::none, linalg::Transpose::none, R(1),
                             x.common.coefficients, set.rotation, R(0), turned);
            check(same_matrix(turned, set.coefficients) &&
                      same_vector(set.energies, x.measured.open_shell->energies[spin]),
                  "semicanonical orbitals");
        } else {
            const auto& u = s.unrestricted;
            check(
                set.rotation.rows() == 0 &&
                    same_matrix(set.coefficients, spin ? u->coefficients_beta : s.coefficients) &&
                    same_vector(set.energies, spin ? u->orbital_energies_beta : s.orbital_energies),
                "orbitals of the SCF");
        }
        for (Index q = 0; q < set.density.columns(); ++q)
            for (Index p = 0; p < set.density.rows(); ++p) {
                const R wanted_density = open ? (spin ? s.restricted_open->density_beta
                                                      : s.restricted_open->density_alpha)(p, q)
                                         : s.unrestricted
                                             ? (spin ? s.unrestricted->density_beta
                                                     : s.unrestricted->density_alpha)(p, q)
                                             : R(s.density(p, q) / R(2));
                check(set.density(p, q) == wanted_density, "density");
            }
        linalg::Matrix<R> right(set.fock_ao.rows(), n), f(n, n);
        using enum linalg::Transpose;
        linalg::multiply(none, none, R(1), set.fock_ao, set.coefficients, R(0), right);
        linalg::multiply(transpose, none, R(1), set.coefficients, right, R(0), f);
        check(same_matrix(f, set.fock), "Fock matrix over the orbitals");
    }
}

template <RealScalar R> void same_energies(const Mp2Result<R>& a, const Mp2Result<R>& b) {
    same_values<R>(a, b);
    bool equal = true;
    for (const auto part :
         {&Mp2Result<R>::alpha_alpha, &Mp2Result<R>::beta_beta, &Mp2Result<R>::same_spin,
          &Mp2Result<R>::opposite_spin, &Mp2Result<R>::correlation, &Mp2Result<R>::total})
        equal = equal && same_bits(a.*part, b.*part);
    if (a.open_shell && b.open_shell)
        equal = equal && same_bits(a.open_shell->singles, b.open_shell->singles) &&
                same_bits(a.open_shell->spin_singles[0], b.open_shell->spin_singles[0]) &&
                same_bits(a.open_shell->spin_singles[1], b.open_shell->spin_singles[1]);
    for (const auto limit : {&Mp2Result<R>::denominator, &Mp2Result<R>::frame,
                             &Mp2Result<R>::leakage, &Mp2Result<R>::character_factor})
        equal = equal && a.*limit == b.*limit;
    equal = equal && a.plan.batch_width == b.plan.batch_width &&
            a.plan.peak_payload_bytes == b.plan.peak_payload_bytes &&
            a.candidates == b.candidates && a.forbidden == b.forbidden &&
            a.transformed == b.transformed;
    if (!equal)
        throw std::runtime_error("mp2 with a reference that exists gives other numbers");
}

template <RealScalar R>
Mp2Result<R> with_builder(const Mp2Reference<R>& ref, const Mp2Options& options = {}) {
    std::optional<SpinReference<R>> built;
    std::optional<Error> refused;
    try {
        built = make_spin_reference(ref, options.frozen_core);
    } catch (const Error& e) {
        refused = e;
    }
    std::optional<Mp2Result<R>> result, given;
    std::optional<Error> other;
    if (built) {
        try {
            given = mp2(ref, *built, options.memory_mib);
        } catch (const Error& e) {
            other = e;
        }
    }
    try {
        result = mp2(ref, options);
    } catch (const Error& e) {
        if (built && !(other && e.kind() == other->kind() && e.location() == other->location() &&
                       std::string(e.what()) == other->what()))
            throw std::runtime_error(std::string("mp2: ") + e.what() +
                                     "; with a reference: " + (other ? other->what() : "no error"));
        if (refused && (e.kind() != refused->kind() || e.location() != refused->location() ||
                        std::string(e.what()) != refused->what()))
            throw std::runtime_error(std::string("mp2: ") + e.what() +
                                     "; make_spin_reference: " + refused->what());
        throw;
    }
    if (refused)
        throw std::runtime_error(std::string("only make_spin_reference refuses: ") +
                                 refused->what());
    if (!given)
        throw std::runtime_error(std::string("only mp2 with a reference refuses: ") +
                                 other->what());
    same_energies<R>(*result, *given);
    same_values<R>(*result, built->measured);
    same_parts(*built, ref);
    return std::move(*result);
}
} // namespace mahoqc::posthf::test

#endif
