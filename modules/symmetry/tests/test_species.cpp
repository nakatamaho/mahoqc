// SYM-EQ-003/006/009 and covariance under a change of laboratory frame.
#include "../src/certificate.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/integrals/integrals.hpp"
#include "mahoqc/linalg/metric.hpp"
#include "mahoqc/scf/scf.hpp"
#include <iostream>
#include <stdexcept>

namespace {
using namespace mahoqc;
using namespace mahoqc::symmetry;
using namespace mahoqc::symmetry::detail;
void check(bool ok, int line = __builtin_LINE()) {
    if (!ok)
        throw std::runtime_error("Species certificate failed at line " + std::to_string(line));
}
template <class F> void refuses(F f, ErrorKind expected = ErrorKind::numerical_failure) {
    try {
        f();
    } catch (const Error& e) {
        check(e.kind() == expected);
        return;
    }
    check(false);
}
template <RealScalar R>
BasisSet<R> make(const mahoqc::system::Molecule<R>& mol, FunctionKind kind,
                 const std::vector<int>& degrees) {
    basis::BasisInput input;
    input.functions = kind;
    for (Index i = 0; i < std::ssize(mol.nuclei()); ++i)
        for (int l : degrees)
            input.shells.push_back({i, l, {"1"}, {"1"}, "basis"});
    basis::DataUse use;
    return basis::make_basis_set(mol, input, {}, use);
}
template <RealScalar R> void cuts() {
    io::SystemInput<R> input;
    input.geometry.atoms = {{"H", {0, 0, -1}}, {"H", {0, 0, 1}}};
    const auto mol = mahoqc::system::make_molecule(input);
    auto group = detect(mol);
    auto b = make(mol, FunctionKind::spherical, {0});
    auto s = eye<R>(2);
    s(0, 1) = s(1, 0) = R(3) / R(4);
    scf::Orthogonalization<R> reduction = scf::reduce_overlap<R>(s, R(1) / R(2));
    auto a = adapt(group, decompose(group), b, s, reduction.x);
    check(a.blocks.size() == 1 && a.blocks[0].species == "sigma_g+" && a.blocks[0].copies == 1);
    // Keep exactly the symmetric line, and refuse a length that is off by a gate.
    auto trial = reduction.x.clone();
    R tol = gate<R>(2);
    for (Index i = 0; i < 2; ++i)
        trial(i, 0) *= R(1) + tol;
    const auto& corrected = a;
    for (Index i = 0; i < 2; ++i)
        check(math::abs(R(math::abs(corrected.frame(i, 0)) - math::sqrt(R(R(2) / R(7))))) <= tol);
    check(frob(difference(mm(corrected.frame, corrected.retained), corrected.coefficients)) == 0);
    auto subgroup = select_subgroup(group, std::string("D2h"));
    auto fixed = adapt(subgroup, decompose(subgroup), b, s, corrected.frame);
    check(frob(difference(fixed.frame.clone(), corrected.frame)) == 0);
    refuses([&] { (void)adapt(group, decompose(group), b, s, trial); });
    Matrix<R> zero(2, 1);
    try {
        (void)adapt(group, decompose(group), b, s, zero);
        check(false);
    } catch (const Error& e) {
        std::string message = e.what();
        check(e.kind() == ErrorKind::numerical_failure &&
              message.find("rank=1") != std::string::npos &&
              message.find("defect=") != std::string::npos &&
              message.find("gate=") != std::string::npos);
    }
    auto id = eye<R>(2);
    check(scf::reduce_overlap<R>(id, R(1)).x.columns() == 2);
    refuses([&] { (void)scf::reduce_overlap<R>(id, R(2)); }, ErrorKind::invalid_input);
    // Passing the metric alone cannot certify an isolated site.
    auto one = columns(id, 0, 1);
    try {
        (void)adapt(group, decompose(group), b, id, one);
        check(false);
    } catch (const Error& e) {
        // The message names both possible causes.
        const std::string message = e.what();
        check(e.kind() == ErrorKind::invalid_input && e.location() == "basis" &&
              message.find("may split equivalent functions, or rounding errors") !=
                  std::string::npos &&
              message.find("leakage rank=1 defect=") != std::string::npos);
    }
    input.geometry.atoms = {{"He", {0, 0, 0}}};
    const auto atom = mahoqc::system::make_molecule(input);
    auto full = detect(atom);
    const auto cart = make(atom, FunctionKind::cartesian, {2});
    auto metric = integrals::overlap(atom, cart);
    // The Cartesian traceless diagonal pair has eigenvalue 2/3, the
    // cross terms 1. This genuine spectral cut splits one l=2 copy.
    scf::Orthogonalization<R> cut = scf::reduce_overlap<R>(metric, R(4) / R(5));
    check(cut.x.columns() == 4);
    refuses([&] { (void)adapt(full, decompose(full), cart, metric, cut.x); },
            ErrorKind::invalid_input);
    auto repeated = make(atom, FunctionKind::cartesian, {0, 2, 2});
    auto sr = integrals::overlap(atom, repeated);
    auto reduced = scf::reduce_overlap<R>(sr, scf::default_options<R>().overlap_eigenvalue);
    auto adapted = adapt(full, decompose(full), repeated, sr, reduced.x);
    check(adapted.blocks.size() == 2 && adapted.blocks[0].copies == 2 &&
          adapted.blocks[1].dimension == 5 && adapted.blocks[1].copies == 1);
    check(std::get<AtomicSpecies>(adapted.blocks[0].descriptor).degree == 0 &&
          std::get<AtomicSpecies>(adapted.blocks[1].descriptor).degree == 2);
    // M6 handover: retain only |m|=2 in a spherical d shell on each site.
    // The populated frequencies must not be inferred from block positions.
    auto line = make(mol, FunctionKind::spherical, {2});
    Matrix<R> planes(10, 4);
    planes(0, 0) = planes(4, 1) = planes(5, 2) = planes(9, 3) = 1;
    auto high = adapt(group, decompose(group), line, eye<R>(10), planes);
    check(high.blocks.size() == 2);
    for (const auto& block : high.blocks) {
        const auto& axial = std::get<AxialSpecies>(block.descriptor);
        check(axial.frequency == 2 && axial.inversion && !axial.mirror);
    }
    R limit = gate<R>(3);
    Matrix<R> tied(2, 2);
    tied(0, 0) = -1;
    tied(1, 1) = R(1) + limit;
    auto frame = seeds(tied.clone(), 2, limit);
    check(frame(0, 0) == 1 && frame(1, 1) == 1);
    tied(1, 1) = R(3) * limit;
    refuses([&] { (void)seeds(tied.clone(), 2, limit); });
    refuses([&] { (void)integer<R>(R(1), 2, R(1) / R(2)); });
    tied(1, 1) = 0;
    refuses([&] { (void)linalg::qr_solve(tied, id, limit); });
    id(1, 1) = -1;
    refuses([&] { (void)scf::reduce_overlap<R>(id, limit); });
    refuses([&] {
        const R gaps[]{R(0), R(3) * limit};
        (void)clusters(2, [&](Index i) -> R { return gaps[slot(i)]; }, limit);
    });
    refuses([&] {
        const R gaps[]{R(0), R(2) * limit, R(4) * limit};
        (void)clusters(3, [&](Index i) -> R { return gaps[slot(i)]; }, limit);
    });
    auto damaged = select_subgroup(group, std::string("D2h"));
    auto original = damaged;
    damaged.products[1][1] = 1;
    refuses([&] { (void)decompose(damaged); });
    damaged = original;
    std::swap(damaged.classes[0], damaged.classes[1]);
    refuses([&] { (void)decompose(damaged); });
    auto basis = make(mol, FunctionKind::spherical, {0, 0});
    auto duplicate = integrals::overlap(mol, basis);
    auto x = scf::reduce_overlap<R>(duplicate, scf::default_options<R>().overlap_eigenvalue);
    auto result = adapt(original, decompose(original), basis, duplicate, x.x);
    check(x.x.columns() == 2 && std::find(result.shell_maps.begin(), result.shell_maps.end(),
                                          Indices{2, 3, 0, 1}) != result.shell_maps.end());
    std::cout << scalar_traits<R>::name << " duplicate metric "
              << format_decimal(result.metric_defect) << " leakage "
              << format_decimal(result.leakage) << '\n';
}
template <class F> void refuses_with(F f, const char* text, int line = __builtin_LINE()) {
    try {
        f();
    } catch (const Error& e) {
        if (std::string(e.what()).find(text) == std::string::npos)
            throw;
        return;
    }
    check(false, line);
}
// Two s functions with overlap 1 - d in a frame that is orthonormal in S. The odd vector has
// the coordinates (a, b) in it. `change` is added to one diagonal element of S.
template <RealScalar R> struct Pair {
    Matrix<R> s = eye<R>(2), x{2, 2};
    R limit, wide;
    Pair(const R& d, const R& change, const R& a, const R& b) {
        const auto put = [&](const R& diagonal) {
            s(1, 1) = R(1) + diagonal;
            s(0, 1) = s(1, 0) = R(1) - d;
        };
        put(R(0));
        const R even = R(1) / math::sqrt(R(R(2) * (R(2) - d)));
        const R odd = R(1) / math::sqrt(R(R(2) * d));
        for (Index i = 0; i < 2; ++i) {
            const R o = i ? R(-odd) : odd;
            x(i, 0) = o * a + even * b;
            x(i, 1) = o * b - even * a;
        }
        put(change);
        Vector<R> values(2);
        values(0) = d;
        values(1) = R(2) - d;
        limit = linalg::metric_limit<R>(values, 2).value();
        wide = linalg::invariance_limit<R>(values, 2).value();
        x = std::move(linalg::orthonormalize<R>(s, std::move(x), R(limit / R(2))).vectors);
    }
};
// Which limit belongs to which test (docs/design/linear-algebra.md), with planted defects.
template <RealScalar R> void limits() {
    const R e = scalar_traits<R>::epsilon();
    io::SystemInput<R> input;
    input.geometry.atoms = {{"H", {0, 0, -1}}, {"H", {0, 0, 1}}};
    const auto mol = mahoqc::system::make_molecule(input);
    const auto group = select_subgroup(detect(mol), std::string("D2h"));
    const auto set = decompose(group);
    const auto b = make(mol, FunctionKind::spherical, {0});
    const auto run = [&](const Pair<R>& p) { return adapt(group, set, b, p.s, p.x); };
    const R d = math::integer_power(R(R(1) / R(2)), Index(13)); // condition number 2^14
    const R gram = gate<R>(2);
    // SYM-EQ-111: the change c of S gives the exchange of the sites an orthogonality defect of
    // c sqrt(condition / 2), here 22.6 c, against the limit 1023 e. The AO test allows c = 90 e.
    const R wider = R(1) / R(512);
    (void)run(Pair<R>(wider, R(R(40) * e), R(1), R(0)));
    refuses_with([&] { (void)run(Pair<R>(wider, R(R(52) * e), R(1), R(0))); },
                 "Retained orthogonality failure");
    {
        // The odd vector is too long by 920 e: within the limit 1024 e of the metric and that of
        // the actions, but not within the 512 e that recognize a multiplicity.
        Pair<R> p(d, R(0), R(1), R(0));
        check(p.limit > R(1023) * e && p.limit < R(1025) * e);
        for (Index i = 0; i < 2; ++i)
            p.x(i, 0) *= R(1) + R(460) * e;
        refuses_with([&] { (void)run(p); }, "No admissible integer");
    }
    {
        // S that is invariant to 4 e only: the actions lose orthogonality by about
        // 4 e sqrt(2^14), which the invariance limit allows. The transform inherits it and
        // has to meet the limit of the unit metric all the same.
        const Pair<R> p(d, R(R(4) * e), R(1), R(0));
        const auto a = run(p);
        check(a.metric >= p.limit / R(2) && a.metric <= p.limit * R(2) &&
              a.invariance >= p.wide / R(2) && a.invariance <= p.wide * R(2));
        const Matrix<R>& swap = a.checks.back().first;
        R worst = 0;
        for (const auto& [action, scale] : a.checks)
            worst = math::max(worst, frob(difference(mm(action, action, true), eye<R>(2))));
        check(swap.rows() == 2 && worst > R(2) * gram && worst < a.invariance);
        check(frob(difference(mm(a.retained, a.retained, true), eye<R>(2))) <= gram);
    }
    // The AO test of the metric keeps its limit: sqrt(2) 128 e is above it, but far below the
    // invariance limit.
    refuses_with([&] { (void)run(Pair<R>(d, R(R(128) * e), R(1), R(0))); }, "AO metric is not invariant");
    // A change of 192 e gives an orthogonality defect of 192 e sqrt(2^13), 1.06 times the
    // invariance limit. It fails both tests and is reported for the AO metric, its cause.
    refuses_with([&] { (void)run(Pair<R>(d, R(R(192) * e), R(1), R(0))); }, "AO metric is not invariant");
    // Pivots and phases, too. The coordinates of the odd vector differ in size by 2^13 e, above
    // the tie of 128 e and below that of twice the invariance limit 2^14 e. The phase makes the
    // larger one positive, the second; a tie would take the first.
    const R half = math::sqrt(R(R(1) / R(2))), shift = R(4096) * e;
    const Pair<R> uneven(d, R(0), R(shift - half), R(half + shift));
    const auto a = run(uneven);
    Index odd = 0;
    while (a.retained(0, odd) * a.retained(1, odd) > 0)
        ++odd;
    check(a.retained(1, odd) > 0 && a.retained(0, odd) < 0);
    // Too steep for any test.
    Pair<R> beyond(R(R(10) * e), R(0), R(1), R(0));
    beyond.s(0, 1) = beyond.s(1, 0) = R(1) - R(4) * e;
    refuses_with([&] { (void)run(beyond); }, "too ill-conditioned");
}
// The certificate of the transform and the two limits that need a basis of their own.
template <RealScalar R> void certificates() {
    const R e = scalar_traits<R>::epsilon();
    const R d = math::integer_power(R(R(1) / R(2)), Index(13));
    io::SystemInput<R> input;
    input.geometry.atoms = {{"H", {0, 0, -1}}, {"H", {0, 0, 1}}};
    const auto mol = mahoqc::system::make_molecule(input);
    const auto line = detect(mol);
    const auto unit = eye<R>(2);
    const auto b = make(mol, FunctionKind::spherical, {0});
    for (const auto& group : {select_subgroup(line, std::string("D2h")), detect(mol)}) {
        const auto set = decompose(group);
        auto a = adapt(group, set, b, unit, unit);
        certify(a, group, set, 2);
        // Turned by the small angle x the transform is still orthogonal, but mixes two species.
        // The exchange of the sites then moves a column by 2 x out of its span. The limit is the
        // gate for K = 2 or for the eight operations, or the invariance limit if that is larger.
        const auto start = a.retained.clone();
        for (const R& invariance : {R(0), R(R(1024) * e)})
            for (const int eighths : {7, 9}) {
                const R limit =
                    math::max(gate<R>(group.continuous ? 2 : 8), invariance);
                const R x = limit * R(eighths) / R(16);
                for (Index i = 0; i < 2; ++i) {
                    a.retained(i, 0) = start(i, 0) + x * start(i, 1);
                    a.retained(i, 1) = start(i, 1) - x * start(i, 0);
                }
                a.invariance = invariance;
                if (eighths == 7)
                    certify(a, group, set, 2);
                else
                    refuses_with([&] { certify(a, group, set, 2); },
                                 group.continuous ? "Species closure failure"
                                                  : "Partner transfer failure");
            }
    }
    {
        // Two functions on each site. The pairs (0, 2) and (1, 3) overlap by 1 - d and by
        // 1 - d / 4, whose odd vector is dropped. A retained vector contains 256 e of it: more
        // than a cut may, less than the limit 8 e sqrt(2^14) of the metric.
        auto s = eye<R>(4);
        s(0, 2) = s(2, 0) = R(1) - d;
        s(1, 3) = s(3, 1) = R(1) - d / R(4);
        Matrix<R> x(4, 3);
        const R odd = R(1) / math::sqrt(R(R(2) * d)), lost = R(1) / math::sqrt(R(d / R(2)));
        x(0, 0) = odd;
        x(2, 0) = -odd;
        x(0, 1) = x(2, 1) = R(1) / math::sqrt(R(R(2) * (R(2) - d)));
        x(1, 2) = x(3, 2) = R(1) / math::sqrt(R(R(2) * (R(2) - d / R(4))));
        const auto pairs = make(mol, FunctionKind::spherical, {0, 0});
        const auto run = [&] {
            x = std::move(linalg::orthonormalize<R>(s, std::move(x), e).vectors);
            return adapt(line, decompose(line), pairs, s, x);
        };
        const auto a = run();
        check(a.metric >= R(512) * e && a.invariance >= R(4096) * e);
        x(1, 2) += R(256) * e * lost;
        x(3, 2) -= R(256) * e * lost;
        try {
            (void)run();
            check(false);
        } catch (const Error& error) {
            check(error.kind() == ErrorKind::invalid_input && error.location() == "basis");
        }
    }
    // An atom with two nearly dependent s functions and a p shell whose first component is too
    // long by 512 e: above the limit for AO data, below the invariance limit 2^14 e. A change of
    // 2^16 e exceeds both and is reported for the AO data, its cause.
    input.geometry.atoms = {{"He", {0, 0, 0}}};
    const auto atom = mahoqc::system::make_molecule(input);
    const auto full = detect(atom);
    const auto shells = make(atom, FunctionKind::spherical, {0, 0, 1});
    auto s = eye<R>(5);
    s(0, 1) = s(1, 0) = R(1) - d;
    for (const int planted : {0, 512, 65536}) {
        s(2, 2) = R(1) + R(planted) * e;
        auto x = eye<R>(5);
        const R odd = R(1) / math::sqrt(R(R(2) * d)), even = R(1) / math::sqrt(R(R(2) * (R(2) - d)));
        x(0, 0) = odd;
        x(1, 0) = -odd;
        x(0, 1) = x(1, 1) = even;
        x = std::move(linalg::orthonormalize<R>(s, std::move(x), e).vectors);
        const auto run = [&] { return adapt(full, decompose(full), shells, s, x); };
        if (planted)
            refuses_with([&] { (void)run(); }, "AO generator metric failure");
        else
            check(run().blocks.size() == 2);
    }
    // Two nearly dependent p shells, condition number 2^10. A change c of one diagonal element of S
    // gives a generator the defect c sqrt(2) 2^8 in the retained frame, that is 724 e and 1448 e.
    // The gate for six functions is 192 e, the invariance limit 1023 e; the AO test sees only c.
    const auto twice = make(atom, FunctionKind::spherical, {1, 1});
    const R near = R(1) / R(512);
    for (const int planted : {2, 4}) {
        auto pp = eye<R>(6), x = eye<R>(6);
        const R odd = R(1) / math::sqrt(R(R(2) * near)), even = R(1) / math::sqrt(R(R(2) * (R(2) - near)));
        for (Index i = 0; i < 3; ++i) {
            pp(i, i + 3) = pp(i + 3, i) = R(1) - near;
            x(i, i) = odd;
            x(i + 3, i) = -odd;
            x(i, i + 3) = x(i + 3, i + 3) = even;
        }
        pp(0, 0) += R(planted) * e;
        x = std::move(linalg::orthonormalize<R>(pp, std::move(x), e).vectors);
        const auto run = [&] { return adapt(full, decompose(full), twice, pp, x); };
        if (planted == 2)
            check(run().blocks.size() == 1);
        else
            refuses_with([&] { (void)run(); }, "Retained generator metric failure");
    }
}
// The last stage of adapt with transforms that the stages before it do not return.
template <RealScalar R> void completion() {
    const R e = scalar_traits<R>::epsilon();
    io::SystemInput<R> input;
    input.geometry.atoms = {{"H", {0, 0, -1}}, {"H", {0, 0, 1}}};
    const auto mol = mahoqc::system::make_molecule(input);
    const auto line = detect(mol);
    const auto unit = eye<R>(2);
    const auto b = make(mol, FunctionKind::spherical, {0});
    for (const auto& group : {select_subgroup(line, std::string("D2h")), detect(mol)}) {
        const auto set = decompose(group);
        const auto built = adapt(group, set, b, unit, unit);
        const auto finish = [&](const Matrix<R>& retained) {
            auto a = adapt(group, set, b, unit, unit);
            a.retained = retained.clone();
            complete(a, group, set, unit);
            return a;
        };
        const char* species =
            group.continuous ? "Species closure failure" : "Partner transfer failure";
        // A column too long by e^(1/2): the correction comes first and removes it. The transform
        // as given would fail the closure test of the linear group.
        auto trial = built.retained.clone();
        for (Index i = 0; i < 2; ++i)
            trial(i, 0) *= R(1) + math::sqrt(e);
        if (group.continuous) {
            auto raw = adapt(group, set, b, unit, unit);
            raw.retained = trial.clone();
            refuses_with([&] { certify(raw, group, set, 2); }, species);
        }
        const auto corrected = finish(trial);
        check(frob(difference(mm(corrected.retained, corrected.retained, true), unit)) <=
              gate<R>(2) / R(2));
        // Two species turned into each other by the angle of 3/5 and 4/5: orthonormal, so that
        // no correction and no metric test can object.
        for (Index i = 0; i < 2; ++i) {
            const R p = built.retained(i, 0), q = built.retained(i, 1);
            trial(i, 0) = (R(3) * p + R(4) * q) / R(5);
            trial(i, 1) = (R(3) * q - R(4) * p) / R(5);
        }
        refuses_with([&] { (void)finish(trial); }, species);
        // A column too long by one half is beyond two steps. The partner transfer is linear and
        // does not see it; the unit metric does, before that of the coefficients.
        trial = built.retained.clone();
        for (Index i = 0; i < 2; ++i)
            trial(i, 0) *= R(3) / R(2);
        refuses_with([&] { (void)finish(trial); },
                     group.continuous ? species : "Adapted retained metric failure");
        // A frame that is not orthonormal is left to the test of the coefficients.
        auto a = adapt(group, set, b, unit, unit);
        a.frame(0, 0) = R(1) + R(128) * e;
        refuses_with([&] { complete(a, group, set, unit); }, "Adapted metric failure");
    }
}
// The fixture of docs/verification/scf.md through adapt: four H atoms on a line with one mode
// dropped. The limits are those of the spectrum that the SCF returns, bit for bit, and the
// invariance limit lies between the gates of the retained and of all functions.
template <RealScalar R> void four_atoms() {
    io::SystemInput<R> input;
    input.geometry.unit = io::LengthUnit::bohr;
    for (const int tenths : {0, 5, 9, 15})
        input.geometry.atoms.push_back({"H", {R(0), R(0), R(R(tenths) / R(10))}});
    const auto mol = mahoqc::system::make_molecule(input);
    basis::BasisInput shells;
    shells.functions = FunctionKind::spherical;
    for (Index i = 0; i < 4; ++i)
        shells.shells.push_back({i, 0, {"0.52"}, {"1"}, "basis"});
    basis::DataUse use;
    const auto b = basis::make_basis_set(mol, shells, {}, use);
    const auto s = integrals::overlap(mol, b);
    const scf::Orthogonalization<R> reduced = scf::reduce_overlap<R>(s, R(1) / R(200));
    check(reduced.x.columns() == 3);
    const R e = scalar_traits<R>::epsilon();
    const auto group = detect(mol);
    const auto a = adapt(group, decompose(group), b, s, reduced.x);
    check(a.metric == linalg::metric_limit<R>(reduced.spectrum, 3) && a.metric == gate<R>(4));
    check(a.invariance == e * (reduced.spectrum(3) / reduced.spectrum(1)));
    check(a.invariance > R(111) * e && a.invariance < R(113) * e && a.invariance > gate<R>(3));
    check(frob(difference(a.frame.clone(), reduced.x)) == 0);
}
// Pull target integrals back on every slot independently, including
// the non-Euclidean Cartesian d action and a center exchange.
template <RealScalar R> void covariance(FunctionKind kind) {
    io::SystemInput<R> input;
    input.geometry.atoms = {{"H", {-1, 0, 0}}, {"H", {1, 0, 0}}};
    auto source = mahoqc::system::make_molecule(input);
    auto q = identity<R>();
    q[0] = {R(3) / R(5), R(4) / R(5), 0};
    q[1] = {-q[0][1], q[0][0], 0};
    q[2][2] = -1;
    for (auto& atom : input.geometry.atoms)
        atom.position = transform(q, atom.position);
    std::swap(input.geometry.atoms[0], input.geometry.atoms[1]);
    auto target = mahoqc::system::make_molecule(input);
    auto b = make(source, kind, {2});
    auto t = action(b, q, {1, 0});
    Index n = t.rows();
    R tol = gate<R>(4 * n);
    auto gram = difference(mm(t, t, true), eye<R>(n));
    check((frob(gram) > tol) == (kind == FunctionKind::cartesian));
    // One cyclic generator with reflection and a noncommuting axis
    // exchange exercise the harmonic intertwiner up through M2's limit.
    auto h = identity<R>();
    std::swap(h[0], h[2]);
    for (int l = 0; l <= basis::max_angular_momentum; ++l) {
        auto a1 = shell_action(q, l, kind), a2 = shell_action(h, l, kind);
        auto combined = shell_action(product(q, h), l, kind);
        check(frob(difference(mm(a1, a2), combined)) <= gate<R>(a1.rows()) * frob(a1) * frob(a2));
        if (kind == FunctionKind::spherical) {
            auto u = harmonic<R>(l);
            auto cart = shell_action(q, l, FunctionKind::cartesian);
            check(frob(difference(mm(u, a1), mm(cart, u))) <=
                  gate<R>(u.rows()) * frob(u) * frob(cart));
        }
    }
    auto left = integrals::compute_integrals(source, b),
         right = integrals::compute_integrals(target, make(target, kind, {2}));
    const auto& a = kind == FunctionKind::cartesian ? left.cartesian : left.spherical;
    const auto& z = kind == FunctionKind::cartesian ? right.cartesian : right.spherical;
    check(frob(difference(integrals::overlap(source, b), a.one_electron.overlap)) == 0);
    using One = integrals::OneElectronIntegrals<R>;
    for (auto field : {&One::overlap, &One::kinetic_energy, &One::nuclear_attraction}) {
        Matrix<R> pulled = mm(t, mm(z.one_electron.*field, t), true);
        check(frob(difference(std::move(pulled), a.one_electron.*field)) <=
              tol * frob(a.one_electron.*field));
    }
    Index size = n * n * n * n;
    Matrix<R> values(n, size / n);
    std::copy_n(z.electron_repulsion.data(), size, values.data());
    for (Index stride = 1; stride < size; stride *= n) {
        auto prev = values.clone();
        for (Index i = 0; i < size; ++i) {
            Index col = (i / stride) % n;
            R sum = 0;
            for (Index j = 0; j < n; ++j)
                sum += prev.data()[i + (j - col) * stride] * t(j, col);
            values.data()[i] = sum;
        }
    }
    R scale = frob(values);
    for (Index i = 0; i < size; ++i)
        values.data()[i] -= a.electron_repulsion.data()[i];
    check(frob(values) <= tol * scale);
}
template <RealScalar R> void catalogue_damage() {
    io::SystemInput<R> input;
    input.geometry.atoms = {
        {"He", {-1, 0, 0}}, {"He", {1, 0, 0}}, {"He", {0, math::sqrt(R(3)), 0}}};
    auto mol = mahoqc::system::make_molecule(input);
    auto parent = detect(mol);
    Index turn = 0;
    for (const auto& op : parent.operations) {
        if (op.permutation == Indices{1, 2, 0} && op.normal_sign == 1)
            break;
        ++turn;
    }
    auto group = select_subgroup(parent, Indices{turn});
    auto original = decompose(group);
    check(group.name == "C3" && original.species.size() == 2 &&
          original.species[0].members.size() == 2);
    auto b = make(mol, FunctionKind::spherical, {0});
    auto s = integrals::overlap(mol, b);
    auto reduction = scf::reduce_overlap<R>(s, scf::default_options<R>().overlap_eigenvalue);
    auto test = [&](const auto& set) { (void)adapt(group, set, b, s, reduction.x); };
    test(original);
    auto damage = [&](auto change) {
        auto set = original;
        change(set.species[0].members[1]);
        refuses([&] { test(set); });
    };
    damage([](auto& m) { m.matrices[1].imag = -m.matrices[1].imag; });
    damage([](auto& m) { m.characters[1].imag = -m.characters[1].imag; });
    damage([](auto& m) { m.characters.clear(); });
    damage([](auto& m) { m.matrices.pop_back(); });
    damage([&](auto& m) { m.label = original.species[0].members[0].label; });
    original.species[1].label = original.species[0].label;
    refuses([&] { test(original); });
}
template <RealScalar R> void run() {
    cuts<R>();
    limits<R>();
    certificates<R>();
    completion<R>();
    four_atoms<R>();
    catalogue_damage<R>();
    covariance<R>(FunctionKind::cartesian);
    covariance<R>(FunctionKind::spherical);
}
} // namespace
int main(int argc, char** argv) {
    using namespace mahoqc;
    establish_numerical_context({argc > 1 ? std::stol(argv[1]) : 256});
    if (argc == 1) {
        run<Binary32>();
        run<Binary64>();
#ifdef MAHOQC_ENABLE_BINARY128
        run<Binary128>();
#endif
    }
#ifdef MAHOQC_ENABLE_MPFR
    run<MultiPrecision>();
#endif
}
