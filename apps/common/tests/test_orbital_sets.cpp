// The frozen and active sets along a path against the independent verifier: PTH-EQ-001 and
// PTH-EQ-002 for the models of orbital-sets.json, whose format is documented in
// tools/reference/mp2_gradient_paths.py. The orbitals and the lists of the file are handed over in
// a hand-made reference: the code of the program takes the columns that the lists name, carries
// both sets and measures the mixing and the overlap of the whole space. Which orbitals are frozen
// is not decided here; the tests of posthf have that. Budgets: docs/verification/mp2-gradients.md,
// "Budgets of part E".
#include "../mp2_path.hpp"

#include "density_budget.hpp"
#include "model.hpp"

#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/io/json.hpp"
#include "mahoqc/linalg/backend_control.hpp"

#include <iostream>
#include <set>

namespace {
using namespace mahoqc;
using io::JsonValue;
using linalg::Matrix;
using posthf::test::Shares;
using response_gradient::test::check;
using response_gradient::test::columns;
using response_gradient::test::integer;
using response_gradient::test::integers;
using response_gradient::test::member;
using response_gradient::test::number;
using response_gradient::test::triangle;
using scf_gradient::OrbitalSets;

template <RealScalar R> std::optional<R> optional_number(const JsonValue& value) {
    if (value.is_null())
        return std::nullopt;
    return number<R>(value.string_value());
}
// The reference of one geometry with nothing but what a run knows of the sets: orbitals, columns
// and, for ROHF, the common orbitals beside the semicanonical ones.
template <RealScalar R>
posthf::SpinReference<R> reference_of(const JsonValue& m, const char* when, Index k) {
    posthf::SpinReference<R> out;
    const std::string& method = member(m, "reference").string_value();
    out.method = method == "rhf"   ? scf::Method::rhf
                 : method == "uhf" ? scf::Method::uhf
                                   : scf::Method::rohf;
    out.spin_summed = out.method == scf::Method::rhf;
    const JsonValue& common = member(member(m, when), "common_orbitals");
    if (!common.is_null())
        out.common.coefficients = columns<R>(common, k);
    for (const JsonValue& spin : member(m, "spins").elements()) {
        posthf::SpinOrbitals<R> s;
        const JsonValue& at = member(spin, when);
        s.occupied = integer(member(spin, "occupied"));
        s.coefficients = columns<R>(member(at, "orbitals"), k);
        s.frozen = integers(member(at, "frozen"));
        for (Index i = 0; i < s.occupied; ++i)
            if (!std::ranges::binary_search(s.frozen, i))
                s.active.push_back(i);
        out.spins.push_back(std::move(s));
    }
    return out;
}

template <RealScalar R> void model(Shares<R>& shares, const JsonValue& m) {
    const std::string name = member(m, "name").string_value();
    const R e = scalar_traits<R>::epsilon();
    const Index k = integer(member(m, "functions"));
    const Matrix<R> s = triangle<R>(member(member(m, "new"), "overlap"), k);
    const auto reduction =
        scf::reduce_overlap<R>(s.view(), number<R>(member(m, "cutoff").string_value()));
    check(reduction.x.columns() == integer(member(m, "orbital_count")), name + ": kept modes");
    const auto old = reference_of<R>(m, "old", k);
    const std::vector<OrbitalSets<R>> sets = app::orbital_sets(old);
    const auto carry = [&] {
        return scf_gradient::carry_sets<R>(std::span<const OrbitalSets<R>>(sets), s, reduction.x);
    };
    const JsonValue& expected = member(m, "expected");
    const JsonValue& error = member(expected, "error");
    if (!error.is_null() && error.string_value() == "rank") {
        try {
            (void)carry();
        } catch (const Error& found) {
            check(
                found.kind() == ErrorKind::numerical_failure && found.location().empty() &&
                    std::string_view(found.what())
                        .starts_with("The carried occupied orbitals lose rank at the new geometry"),
                name + ": " + found.what());
            return;
        }
        throw std::runtime_error(name + ": a lost rank is not refused");
    }
    const auto carried = carry();
    const auto now = reference_of<R>(m, "new", k);
    const auto mixing = app::path_mixing<R>(app::orbital_sets(now), s, carried, "MP2");

    // Each spin; RHF has one entry, which stands for both.
    const auto& spins = member(m, "spins").elements();
    R larger_scale(0);
    for (std::size_t at = 0; at < spins.size(); ++at) {
        const JsonValue& spin = spins[at];
        const std::string what = name + ", " + member(spin, "spin").string_value();
        const auto squared = optional_number<R>(member(spin, "mixing_squared"));
        check(mixing[at].has_value() == squared.has_value() &&
                  carried[at].has_value() == squared.has_value(),
              what + ": a mixing without a cut, or none with one");
        const Index n = integer(member(spin, "occupied"));
        if (n == 0)
            continue;
        const R scale = e * number<R>(member(spin, "scale").string_value());
        larger_scale = math::max(larger_scale, scale);
        if (squared) {
            shares.at_most("mixing", R(*mixing[at] * *mixing[at] - *squared), scale, what);
            check(scf_gradient::core_exchanged(*mixing[at]) ==
                      member(spin, "exchanged").boolean_value(),
                  what + ": the decision on an exchange");
        }
        // The overlap of the whole space of the spin.
        const Matrix<R> space =
            scf_gradient::carry_orbitals<R>(old.spins[at].coefficients, s, reduction.x, Index{0});
        const R c = scf_gradient::smallest_overlap<R>(now.spins[at].coefficients, s, space);
        const R wanted = number<R>(member(spin, "overlap_squared").string_value());
        shares.at_most("overlap", R(c * c - wanted), scale, what);
    }
    if (spins.size() == 1)
        check(mixing[0] == mixing[1], name + ": both spins of a closed shell");

    // The continuity by the function of the evaluator, which gets for ROHF the common orbitals, the
    // closed ones first.
    const bool uhf = now.method == scf::Method::uhf, open = now.method == scf::Method::rohf;
    const auto whole = [&](std::size_t spin) {
        return scf_gradient::carry_orbitals<R>(old.spins[spin].coefficients, s, reduction.x,
                                               Index{0});
    };
    using Beta = std::optional<Matrix<R>>;
    const Index closed = open ? now.spins[1].occupied : 0;
    const R continuity = scf_gradient::occupied_continuity<R>(
        now.method, open ? now.common.coefficients : now.spins[0].coefficients,
        uhf ? Beta{now.spins[1].coefficients.clone()} : std::nullopt, s,
        open ? scf_gradient::carry_orbitals<R>(old.common.coefficients, s, reduction.x, closed)
             : whole(0),
        uhf ? Beta{whole(1)} : std::nullopt, closed);
    shares.at_most(
        "continuity",
        R(continuity * continuity - number<R>(member(m, "continuity_squared").string_value())),
        larger_scale, name);
    check((continuity < R(1) / math::sqrt(R(2))) ==
              member(expected, "lost_overlap").boolean_value(),
          name + ": the decision on the whole space");

    try {
        scf_gradient::require_no_exchange<R>(mixing);
        check(error.is_null(), name + ": an exchange is not refused");
    } catch (const Error& found) {
        check(!error.is_null() && error.string_value() == "exchange", name + ": " + found.what());
        const std::string& spin = member(expected, "spin").string_value();
        const R& value = *mixing[spin == "beta" ? 1 : 0];
        check(found.kind() == ErrorKind::numerical_failure && found.location().empty() &&
                  found.what() == "Frozen and active orbitals of spin " + spin +
                                      " were exchanged (overlap " + format_decimal(value) +
                                      " above 1/sqrt(2))",
              name + ": " + found.what());
    }
}

// The decision by numbers: just below, equal to and just above the limit.
template <RealScalar R> void limit() {
    const R at = R(1) / math::sqrt(R(2)), little = at * scalar_traits<R>::epsilon();
    const R below = at - little, above = at + little;
    check(below < at && at < above, "limit: neighbours");
    check(!scf_gradient::core_exchanged(below) && !scf_gradient::core_exchanged(at) &&
              scf_gradient::core_exchanged(above),
          "limit: equality is no exchange");
    using Pair = std::array<std::optional<R>, 2>;
    const auto named = [](const Pair& mixing) -> std::string {
        try {
            scf_gradient::require_no_exchange<R>(mixing);
        } catch (const Error& found) {
            const std::string text = found.what();
            return text.substr(0, text.find(" were"));
        }
        return "";
    };
    const std::string alpha = "Frozen and active orbitals of spin alpha",
                      beta = "Frozen and active orbitals of spin beta";
    check(named({at, at}).empty() && named({std::nullopt, std::nullopt}).empty() &&
              named({above, above}) == alpha && named({above, std::nullopt}) == alpha &&
              named({above, R(1)}) == alpha && named({at, above}) == beta &&
              named({std::nullopt, above}) == beta,
          "limit: the spin that is named");
}

template <RealScalar R> void run(const JsonValue& file) {
    limit<R>();
    Shares<R> shares;
    std::set<std::string> names;
    for (const JsonValue& m : member(file, "models").elements()) {
        const std::string name = member(m, "name").string_value();
        try {
            model<R>(shares, m);
        } catch (const std::exception& error) {
            throw std::runtime_error(std::string(scalar_traits<R>::name) + ", " + name + ": " +
                                     error.what());
        }
        names.insert(name);
    }
    check(names.size() == 25, "fixture: number of models");
    for (const char* needed :
         {"table-both", "table-loss", "one-sided-frozen", "uhf-one-sided", "limit-above",
          "limit-below", "rohf-one-open", "rohf-two-open", "rohf-alpha-exchanged",
          "rohf-beta-exchanged", "sets-turned", "lost-active", "lost-together", "uhf-beta-no-core",
          "uhf-beta-all-frozen", "uhf-no-beta", "uhf-beta-exchanged", "path-rohf-singles"})
        check(names.contains(needed), std::string("fixture: no model ") + needed);
    shares.print("orbital sets");
}
} // namespace

int main(int argc, char** argv) {
    try {
        check(argc == 3, "orbital-sets.json and binary, 256 or 512");
        const std::string type = argv[2];
        establish_numerical_context({.mpfr_precision_bits = type == "512" ? 512 : 256});
        linalg::set_backend_threads(1);
        const JsonValue file = io::read_json_file(argv[1]);
        check(member(file, "format").string_value() == "mahoqc-orbital-sets-reference" &&
                  integer(member(file, "version")) == 1,
              "fixture: format");
        if (type == "binary") {
            run<Binary32>(file);
            run<Binary64>(file);
#if defined(MAHOQC_ENABLE_BINARY128)
            run<Binary128>(file);
#endif
        } else {
            check(type == "256" || type == "512", "no type " + type);
#if defined(MAHOQC_ENABLE_MPFR)
            run<MultiPrecision>(file);
#else
            check(false, "no type " + type + " in this build");
#endif
        }
    } catch (const std::exception& error) {
        std::cerr << "FAILED: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
