#include "angular.hpp"
#include "generators.hpp"
#include "mahoqc/core/numerical_context.hpp"

#include <iostream>
#include <map>
#include <numeric>
#include <sstream>

namespace {
using namespace mahoqc;
using namespace mahoqc::ci;
using linalg::Matrix;
using linalg::Vector;

void check(bool ok, const char* name) {
    if (!ok)
        throw std::runtime_error(name);
}

template <class F>
void refuses(F f, const char* text, ErrorKind kind = ErrorKind::numerical_failure) {
    try {
        f();
    } catch (const Error& e) {
        check(e.kind() == kind && std::string_view(e.what()).find(text) != std::string_view::npos,
              e.what());
        return;
    }
    throw std::runtime_error(std::string("missing refusal: ") + text);
}

ReplacementTable all(const StringSpace& strings) {
    std::vector<Index> ids(strings.groups().size());
    std::iota(ids.begin(), ids.end(), Index{0});
    return ReplacementTable(strings, ids);
}

// The verifier uses full determinant bit patterns, independent of block order.
template <class F> void visit(const CiSpace& space, F f) {
    for (const auto& block : space.blocks()) {
        const Index a =
            space.alpha().groups().at(static_cast<std::size_t>(block.alpha_group)).first;
        const Index b = space.beta().groups().at(static_cast<std::size_t>(block.beta_group)).first;
        for (Index j = 0; j < block.columns; ++j)
            for (Index i = 0; i < block.rows; ++i) {
                unsigned bits = 0;
                for (Index p : space.alpha().occupied(a + i))
                    bits |= 1U << p;
                for (Index p : space.beta().occupied(b + j))
                    bits |= 1U << (space.alpha().orbital_count() + p);
                f(block.offset + j * block.rows + i, bits);
            }
    }
}

template <RealScalar R> void oracle(const std::string& data) {
    std::istringstream input(data);
    int cases = 0;
    for (;;) {
        int n = -1, na, nb, count, entry;
        LabelCode source;
        input >> n;
        check(input && n >= 0 && n <= 5, "oracle header");
        if (!n)
            break;
        ++cases;
        input >> na >> nb >> source;
        ActiveOrbitals orbitals{{}, {}, {0, 3, 5, 6, 1, 2, 4, 7}};
        for (int i = 0; i < n; ++i) {
            orbitals.classes.push_back(OrbitalClass::active);
            input >> orbitals.labels.emplace_back();
        }
        Matrix<R> op(n, n);
        for (Index i = 0; i < n; ++i)
            for (Index j = 0; j < n; ++j) {
                input >> entry;
                op(i, j) = R(entry);
            }
        input >> count;
        std::map<unsigned, int> x, expected;
        for (int i = 0; i < count; ++i) {
            unsigned bits;
            input >> bits;
            input >> x[bits] >> expected[bits];
        }
        input >> entry;
        check(bool(input), "oracle data");
        const StringSpace a(orbitals, na), b(orbitals, nb);
        const auto ta = all(a), tb = all(b);
        const CiSpace from(a, b, Model::fci, na - nb, source);
        Vector<R> c(from.dimension());
        visit(from, [&](Index i, unsigned d) { c(i) = R(x.at(d)); });
        R norm(0);
        for (LabelCode code : orbitals.label_order) {
            const CiSpace to(a, b, Model::fci, na - nb, code);
            Vector<R> y(to.dimension());
            apply_one_body<R>(from, to, {ta, tb}, op, c.view(), y.view());
            visit(to, [&](Index i, unsigned d) {
                check(y(i) == R(expected.at(d)), "one-body image block");
                norm += y(i) * y(i);
                expected.erase(d);
            });
        }
        check(expected.empty() && norm == R(entry), "image norm");
    }
    check(cases > 0, "no angular comparisons");
    std::cout << " oracle=" << cases;
}

// A Cartesian p shell, or the transverse pair of the same shell on a
// line. M4's sign masks are in z,y,x generator order (y,x on the line).
template <RealScalar R> AngularRoute<R> model(bool atom) {
    io::SystemInput<R> input;
    input.geometry.atoms = {{"He", {0, 0, 0}}};
    if (!atom)
        input.geometry.atoms.push_back({"Be", {1, 2, 3}});
    const auto molecule = system::make_molecule(input);
    basis::BasisInput shells;
    shells.functions = basis::FunctionKind::cartesian;
    shells.shells = {{0, 1, {"1"}, {"1"}, "basis"}};
    if (!atom)
        shells.shells.push_back({1, 0, {"1"}, {"1"}, "basis"});
    basis::DataUse use;
    const auto basis = basis::make_basis_set(molecule, shells, {}, use);
    const auto parent = symmetry::detect(molecule);
    const Index k = atom ? 3 : 4, n = atom ? 3 : 2;
    Matrix<R> s(k, k);
    for (Index i = 0; i < k; ++i)
        s(i, i) = 1;
    symmetry::Adaptation<R> adapted;
    adapted.frame = s.clone();
    OrbitalPartition<R> part;
    part.blocking = symmetry::aufbau_subgroup(parent);
    part.active = Matrix<R>(k, n);
    for (Index i = 0; i < n; ++i)
        for (Index j = 0; j < 3; ++j)
            part.active(j, i) =
                parent.axes[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
    OrbitalLevel<R> level{};
    level.rotation = Matrix<R>(n, n);
    level.active_column = 0;
    level.descriptor = symmetry::AxialSpecies{1, {}, {}};
    if (atom)
        level.descriptor = symmetry::AtomicSpecies{1, -1};
    part.levels.push_back(std::move(level));
    const ReferenceSymmetry<R> sym{parent, adapted, basis, s};
    auto route = ci::detail::generators(sym, part);
    const R e = scalar_traits<R>::epsilon(), q = math::from_integer<R>(k) * e;
    check(route.omega == R(atom ? 2 : 1) && route.tolerance == 8 * math::sqrt(e) * route.omega &&
              route.allowance == 32 * q / (1 - q) * route.omega,
          "angular thresholds");
    check(route.coordinate_codes ==
              (atom ? std::array<LabelCode, 3>{4, 2, 1} : std::array<LabelCode, 3>{2, 1, 0}),
          "coordinate signs");
    for (const auto& g : route.generators) {
        const Index i = static_cast<Index>((g.axis + 1) % 3),
                    j = static_cast<Index>((g.axis + 2) % 3);
        check(math::abs<R>(g.matrix(j, i) - 1) <= route.allowance, "signed p derivative");
    }
    if (atom)
        part.levels[0].descriptor = symmetry::AtomicSpecies{2, 1};
    else
        part.levels[0].descriptor = symmetry::AxialSpecies{2, {}, {}};
    refuses([&] { ci::detail::generators(sym, part); }, atom ? "atomic square" : "axial square");
    std::cout << (atom ? " atom=" : " line=") << format_decimal(route.tolerance) << ','
              << format_decimal(route.allowance) << ',' << format_decimal(route.defect);
    return route;
}

// CI-EQ-008: two radial copies with overlap s I. Their sum and difference
// have metric eigenvalues 1 +/- s, but the same signed p rotations.
template <RealScalar R> void radial_metric() {
    io::SystemInput<R> input;
    input.geometry.atoms = {{"He", {0, 0, 0}}};
    const auto molecule = system::make_molecule(input);
    basis::BasisInput shells;
    shells.functions = basis::FunctionKind::cartesian;
    shells.shells = {{0, 1, {"1"}, {"1"}, "basis"}, {0, 1, {"2"}, {"1"}, "basis"}};
    basis::DataUse use;
    const auto basis = basis::make_basis_set(molecule, shells, {}, use);
    const auto parent = symmetry::detect(molecule);
    OrbitalPartition<R> part;
    part.blocking = symmetry::aufbau_subgroup(parent);
    part.active = Matrix<R>(6, 6);
    Matrix<R> metric(6, 6);
    const R s = R(1) / 2;
    for (Index i = 0; i < 3; ++i) {
        metric(i, i) = metric(i + 3, i + 3) = 1;
        metric(i, i + 3) = metric(i + 3, i) = s;
    }
    for (Index first : {0, 3}) {
        const R sign(first ? -1 : 1);
        const R scale = R(1) / math::sqrt<R>(2 * (1 + sign * s));
        for (Index i = 0; i < 3; ++i) {
            part.active(i, first + i) = scale;
            part.active(i + 3, first + i) = sign * scale;
        }
        auto& level = part.levels.emplace_back();
        level.original = first;
        level.active_column = first;
        level.rotation = Matrix<R>(3, 3);
        level.descriptor = symmetry::AtomicSpecies{1, -1};
    }
    symmetry::Adaptation<R> adapted;
    adapted.frame = part.active.clone();
    const auto route = ci::detail::generators<R>({parent, adapted, basis, metric}, part);
    // M4 retained-rank allowance covers both six-term projections.
    for (const auto& g : route.generators) {
        const Index u = static_cast<Index>((g.axis + 1) % 3);
        const Index v = static_cast<Index>((g.axis + 2) % 3);
        for (Index j = 0; j < 6; ++j)
            for (Index i = 0; i < 6; ++i) {
                const int expected = i / 3 == j / 3 ? int(i % 3 == v && j % 3 == u) -
                                                       int(i % 3 == u && j % 3 == v) : 0;
                check(math::abs<R>(g.matrix(i, j) - R(expected)) <= route.allowance,
                      "radial metric projection");
            }
    }
}

// CI-EQ-013 negative control: the pi double occupations have energies 0
// and 2d within the width 8d. Their angular eigenvectors are equal-weight
// combinations with Hamiltonian residual d, above the unchanged default.
template <RealScalar R> void renewed_residual(const AngularRoute<R>& route) {
    const ActiveOrbitals o{{OrbitalClass::active, OrbitalClass::active}, {2, 1}, {0, 1, 2, 3}};
    const StringSpace a(o, 1), b(o, 1);
    const auto ta = all(a), tb = all(b);
    const CiSpace space(a, b, Model::fci, 0, 0);
    Vector<R> unique(6);
    const DenseTwoElectron<R> source(2, unique.view());
    ActiveHamiltonian<R> ham{R(0), Matrix<R>(2, 2), source};
    const R d = math::sqrt(scalar_traits<R>::epsilon());
    ham.one_body(1, 1) = d;
    for (Solver solver : {Solver::dense, Solver::davidson}) {
        const SolverOptions<R> options{solver, 2};
        const auto plain = solve_block<R>(space, {ta, tb}, ham, options);
        check(plain.roots.values(0) == 0 && plain.roots.values(1) == 2 * d &&
                  2 * d < plain.cluster_tolerance && d > options.residual,
              "unrotated pi splitting");
        refuses([&] { solve_block<R>(space, {ta, tb}, ham, options, &route); }, "angular residual");
    }
}

// Joint kernels are independently checked in ci-oracle.py. With b=0 the
// isotropic interaction is constant, so energy alone cannot give the labels.
template <RealScalar R>
void multiplets(const AngularRoute<R>& route, Index na, bool degenerate, Solver solver) {
    const bool atom = route.atomic;
    const Index n = atom ? 3 : 2;
    ActiveOrbitals orbitals{{}, {}, {0, 1, 2, 3}};
    if (atom)
        orbitals.label_order = {0, 1, 2, 3, 4, 5, 6, 7};
    for (Index i = 0; i < n; ++i) {
        orbitals.classes.push_back(OrbitalClass::active);
        orbitals.labels.push_back(route.coordinate_codes[static_cast<std::size_t>(i)]);
    }
    const StringSpace a(orbitals, na), b(orbitals, 1);
    const auto ta = all(a), tb = all(b);
    const Index m = n * (n + 1) / 2;
    Vector<R> unique(m * (m + 1) / 2);
    Index pos = 0;
    for (Index p = 0; p < n; ++p)
        for (Index q = 0; q <= p; ++q)
            for (Index r = 0; r <= p; ++r)
                for (Index t = 0; t <= (r == p ? q : r); ++t)
                    unique(pos++) =
                        R(2 * int(p == q && r == t) +
                          (degenerate ? 0 : int(p == r && q == t) + int(p == t && q == r)));
    const DenseTwoElectron<R> source(n, unique.view());
    const ActiveHamiltonian<R> ham{R(0), Matrix<R>(n, n), source};
    R worst(0);
    std::map<std::string, int> counts;
    for (Index spin : {na - 1, na + 1})
        for (LabelCode code : orbitals.label_order) {
            const CiSpace space(a, b, Model::fci, spin, code);
            const Index count = count_states(space, spin).spin_states;
            if (!count)
                continue;
            const auto block = solve_block<R>(space, {ta, tb}, ham, {solver, count}, &route);
            check(std::ssize(block.angular) == count, "missing angular data");
            for (Index i = 0; i < count; ++i) {
                const auto& item = block.angular.at(static_cast<std::size_t>(i));
                check(item.name && item.quantum_number, "null complete multiplet");
                const std::string& name = *item.name;
                ++counts[name];
                int v = 0, energy = 0, number = 0;
                if (name == "P_g" || name == "P_u") {
                    v = 2;
                    energy = na == 1 ? 1 : 8;
                    number = 1;
                } else if (name == "D_g" || name == "D_u") {
                    v = 6;
                    energy = na == 1 ? 3 : 6;
                    number = 2;
                } else if (name == "delta") {
                    v = 4;
                    energy = 3;
                    number = 2;
                } else if (name == "S_g")
                    energy = 6;
                else if (name == "S_u")
                    energy = 3;
                else if (name == "sigma+")
                    energy = 5;
                else if (name == "sigma-")
                    energy = 1;
                else
                    check(false, "unexpected species");
                check(spin ==
                          ((name == "P_g" || name == "S_u" || name == "sigma-") ? na + 1 : na - 1),
                      "term spin");
                if (degenerate)
                    energy = na == 1 ? 2 : 6;
                // Small dyadic matrices, at most three rows per block and
                // three successive projected eigensolves, energy scale <= 8.
                check(math::abs<R>(block.roots.values(i) - R(energy)) <=
                          128 * 8 * scalar_traits<R>::epsilon(),
                      "term energy");
                if (i)
                    check(block.roots.values(i) >= block.roots.values(i - 1),
                          "angular energy order");
                worst = math::max(worst, math::abs<R>(item.value - R(v)));
                check(item.quantum_number == number && worst <= route.tolerance,
                      "term angular value");
            }
            if (!atom && !degenerate && code == 0 && spin == 0) {
                const auto one = solve_block<R>(space, {ta, tb}, ham, {solver, 1}, &route);
                check(count == 2 && one.roots.values.size() == 1 && one.angular.size() == 1 &&
                          one.angular[0].name == "delta" && one.angular[0].quantum_number == 2 &&
                          math::abs<R>(one.angular[0].value - 4) <= route.tolerance,
                      "isolated delta singleton");
            }
            if (degenerate && count == 3) {
                const auto cut = solve_block<R>(space, {ta, tb}, ham, {solver, 2}, &route);
                for (const auto& item : cut.angular)
                    check(!item.name && !item.quantum_number && item.value >= 0, "cut cluster");
            }
        }
    using Counts = std::map<std::string, int>;
    const Counts expected = !atom     ? Counts{{"sigma+", 1}, {"sigma-", 1}, {"delta", 2}}
                            : na == 1 ? Counts{{"S_g", 1}, {"P_g", 3}, {"D_g", 5}}
                                      : Counts{{"S_u", 1}, {"P_u", 3}, {"D_u", 5}};
    check(counts == expected, "term multiplicities");
    std::cout << " dv=" << format_decimal(worst);
}

// Two orbitals of one code, h11=4 and (10|10)=1. Closed configurations
// mix at energies 4 +/- sqrt(17); the open triplet at 3 is not the first
// omitted singlet (5), nor is the last closed root.
template <RealScalar R> void dense_spin_bound() {
    const ActiveOrbitals o{{OrbitalClass::active, OrbitalClass::active}, {0, 0}, {0}};
    const StringSpace a(o, 1), b(o, 1);
    const auto ta = all(a), tb = all(b);
    const CiSpace space(a, b, Model::fci, 0, 0);
    Vector<R> unique(6);
    unique(2) = 1;
    const DenseTwoElectron<R> source(2, unique.view());
    ActiveHamiltonian<R> ham{R(0), Matrix<R>(2, 2), source};
    ham.one_body(1, 1) = 4;
    const auto block = solve_block<R>(space, {ta, tb}, ham, {Solver::dense, 1});
    // Four-row symmetric eigensolve, 32 spacings per row at scale eight.
    check(!block.coverage.exhausted && block.coverage.bound &&
              math::abs<R>(*block.coverage.bound - 5) <= 128 * 8 * scalar_traits<R>::epsilon(),
          "first omitted matching spin");
}

// Three one-electron sigma roots. The first two form a repeated angular
// group with a real splitting. Truncation at two exposes the width rule.
template <RealScalar R> void boundary() {
    const ActiveOrbitals o{{OrbitalClass::active, OrbitalClass::active, OrbitalClass::active},
                           {0, 0, 0},
                           {0, 1, 2, 3}};
    const StringSpace a(o, 1), b(o, 0);
    const CiSpace space(a, b, Model::fci, 1, 0);
    const auto ta = all(a), tb = all(b);
    AngularRoute<R> route;
    route.coordinate_codes = {2, 1, 0};
    route.generators.push_back({2, 3, Matrix<R>(3, 3)});
    const R width = 8 * math::sqrt(scalar_traits<R>::epsilon());
    route.tolerance = width;
    route.allowance = 32 * 3 * scalar_traits<R>::epsilon();
    std::vector<OrbitalLevel<R>> levels(3);
    for (Index i = 0; i < 3; ++i) {
        auto& l = levels.at(static_cast<std::size_t>(i));
        l.active_column = i;
        l.original = i;
        l.rotation = Matrix<R>(1, 1);
        l.descriptor = symmetry::AxialSpecies{0, {}, {}};
    }
    auto& gen = route.generators[0].matrix;
    gen(0, 1) = 1;
    refuses([&] { ci::detail::check_generators(route, levels); }, "symmetric part");
    gen(1, 0) = -1;
    refuses([&] { ci::detail::check_generators(route, levels); }, "off-level");
    gen(0, 1) = gen(1, 0) = 0;
    Vector<R> unique(21);
    DenseTwoElectron<R> source(3, unique.view());
    ActiveHamiltonian<R> ham{R(0), Matrix<R>(3, 3), source};
    ham.one_body(2, 2) = 1;
    for (int factor : {1, 2}) {
        ham.one_body(1, 1) = R(factor) * width;
        for (Index count : {2, 3}) {
            const auto block = solve_block<R>(space, {ta, tb}, ham, {Solver::dense, count}, &route);
            const bool cut = count == 2 && factor == 1;
            check(block.angular.size() == static_cast<std::size_t>(count) &&
                      bool(block.angular[0].name) != cut && bool(block.angular[1].name) != cut,
                  "angular cluster boundary");
            check(block.roots.values(0) == 0 && block.roots.values(1) == ham.one_body(1, 1),
                  "sigma splitting");
        }
    }
}

template <RealScalar R> void labels() {
    boundary<R>();
    radial_metric<R>();
    dense_spin_bound<R>();
    using ci::detail::angular_label;
    auto line = model<R>(false);
    const auto atom = model<R>(true);
    renewed_residual(line);
    for (Solver solver : {Solver::dense, Solver::davidson})
        for (bool flat : {false, true}) {
            multiplets(line, 1, flat, solver);
            multiplets(atom, 1, flat, solver);
            multiplets(atom, 2, flat, solver);
        }
    const R t = line.tolerance;
    check(angular_label(line, 1, R(1 + t / 2), false).name == "pi" &&
              angular_label(line, 0, t, false).name == "sigma+",
          "inside angular tolerance");
    check(angular_label(line, 0, R(0), false, t).name == "sigma+" &&
              !angular_label(line, 0, R(1), false, R(2 * t)).name,
          "angular residual boundary before consistency");
    const R value = 1 + 2 * t;
    const auto rejected = angular_label(line, 1, value, false);
    check(!rejected.name && !rejected.quantum_number && rejected.value == value,
          "outside angular tolerance");
    refuses([&] { angular_label(line, 0, R(1), false); }, "axial C2");
    refuses([&] { angular_label(atom, 0, R(2), false); }, "D2 multiplicity");
    refuses([&] { angular_label(atom, 1, R(0), false); }, "D2 multiplicity");
    line.inversion = true;
    line.coordinate_codes = {4, 2, 1};
    check(angular_label(line, 6, R(0), false).name == "sigma_g-" &&
              angular_label(line, 1, R(0), false).name == "sigma_u+" &&
              angular_label(line, 2, R(1), false).name == "pi_u" &&
              angular_label(line, 0, R(4), false).name == "delta_g" &&
              angular_label(line, 3, R(9), false).name == "phi_g" &&
              angular_label(line, 0, R(16), false).name == "m4_g",
          "linear label string");
    line.tolerance = R(1) / 4;
    check(!angular_label(line, 0, R(0), false).name, "unsafe angular tolerance");
    constexpr const char* names[]{"S_g", "P_g", "D_g", "F_g", "G_g", "H_g", "I_g", "K_g", "L8_g"};
    for (int l = 0; l <= 8; ++l)
        check(angular_label(atom, l == 1 ? 3U : 0U, R(l * (l + 1)), false).name == names[l],
              "atomic label string");
    const ActiveOrbitals o{{OrbitalClass::active, OrbitalClass::active}, {0, 1}, {0, 1}};
    const StringSpace a(o, 1), b(o, 0);
    const CiSpace from(a, b, Model::fci, 1, 0), to(a, b, Model::fci, 1, 1);
    const ReplacementTable ta(a, from.alpha_groups()), tb(b, from.beta_groups());
    const auto full = all(a);
    Matrix<R> op(2, 2);
    Vector<R> x(1), y(1);
    refuses([&] { apply_one_body<R>(from, to, {ta, tb}, op, x.view(), y.view()); }, "incomplete",
            ErrorKind::internal_error);
    refuses([&] { apply_one_body<R>(to, from, {ta, tb}, op, x.view(), y.view()); },
            "incomplete replacement tables", ErrorKind::internal_error);
    x(0) = op(0, 1) = 1;
    apply_one_body<R>(to, from, {full, tb}, op, x.view(), y.view());
    check(y(0) == 1, "union replacement coverage");
    for (const auto& wrong : {CiSpace(a, b, Model::casci, 1, 1), CiSpace(a, b, Model::fci, 3, 1)})
        refuses([&] { apply_one_body<R>(from, wrong, {full, tb}, op, x.view(), y.view()); },
                "incompatible", ErrorKind::internal_error);
}

template <RealScalar R> void run(const std::string& data) {
    std::cout << "bits=" << scalar_traits<R>::precision();
    if (data.empty())
        labels<R>();
    else
        oracle<R>(data);
    std::cout << std::endl;
}
} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context();
        std::ostringstream data;
        if (argc == 2 && std::string_view(argv[1]) == "--oracle") {
            data << std::cin.rdbuf();
            check(!data.str().empty(), "empty oracle");
        } else
            check(argc == 1, "usage: test_ci_labels [--oracle]");
        run<Binary32>(data.str());
        run<Binary64>(data.str());
#if defined(MAHOQC_ENABLE_BINARY128)
        run<Binary128>(data.str());
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        run<MultiPrecision>(data.str());
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
