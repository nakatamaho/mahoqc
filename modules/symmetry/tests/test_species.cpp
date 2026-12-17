// SYM-EQ-003/006/009 and covariance under a change of laboratory frame.
#include "../src/shells.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/integrals/integrals.hpp"
#include "mahoqc/scf/scf.hpp"
#include <iostream>
#include <stdexcept>

namespace {
using namespace mahoqc;
using namespace mahoqc::symmetry;
using namespace mahoqc::symmetry::detail;
void check(bool ok) {
    if (!ok)
        throw std::runtime_error("Species certificate failed");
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
    // Keep exactly the symmetric line. A perturbation sqrt(gate) in
    // length leaves about three gates of Gram error after one step.
    auto trial = reduction.x.clone();
    R tol = gate<R>(2);
    for (Index i = 0; i < 2; ++i)
        trial(i, 0) *= R(1) + math::sqrt(tol);
    auto corrected = adapt(group, decompose(group), b, s, trial);
    for (Index i = 0; i < 2; ++i)
        check(math::abs(R(math::abs(corrected.frame(i, 0)) - math::sqrt(R(R(2) / R(7))))) <= tol);
    check(frob(difference(mm(corrected.frame, corrected.retained), corrected.coefficients)) == 0);
    auto subgroup = select_subgroup(group, std::string("D2h"));
    auto fixed = adapt(subgroup, decompose(subgroup), b, s, corrected.frame, FrameMode::fixed);
    check(frob(difference(fixed.frame.clone(), corrected.frame)) == 0);
    refuses([&] { (void)adapt(group, decompose(group), b, s, trial, FrameMode::fixed); });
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
    refuses([&] { (void)adapt(group, decompose(group), b, id, one); }, ErrorKind::invalid_input);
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
