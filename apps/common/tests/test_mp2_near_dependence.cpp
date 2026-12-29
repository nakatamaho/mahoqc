// The term of the amplitudes of the gradient in nearly dependent bases, binary64 against a wide
// type for one determinant. The wide number is the plain sum of t_ij^ab (ia|jb)^(A) over orbitals:
// no pair density, no loop over canonical quartets. Budget: docs/verification/mp2-gradients.md,
// "Budget of the term of the amplitudes in a nearly dependent basis".
#include "mp2_gradient_points.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <iostream>

namespace {
using namespace mahoqc;
using namespace mahoqc::app;
using namespace mahoqc::app::test;
using enum scf::Method;
using Narrow = std::type_identity_t<Binary64>;
#if defined(MAHOQC_ENABLE_BINARY128)
using Wide = std::type_identity_t<Binary128>;
#else
using Wide = std::type_identity_t<MultiPrecision>;
#endif

// Five hydrogen atoms on a line, each with one s primitive for every exponent.
Recipe chain(scf::Method method, const char* first, const char* second,
             const std::vector<std::string>& exponents) {
    const bool closed = method == rhf;
    Recipe r{"H5",          std::vector<std::string>(5, "H"), {}, {}, method, closed ? 1 : 0,
             closed ? 0 : 1};
    for (const std::string& z : {std::string("-") + second, std::string("-") + first,
                                 std::string("0"), std::string(first), std::string(second)})
        r.positions.push_back({"0", "0", z});
    for (Index atom = 0; atom < 5; ++atom)
        for (const std::string& x : exponents)
            r.shells.push_back({atom, 0, {x}, {"1"}});
    return r;
}

// A tensor over functions or orbitals, first index fastest.
struct Tensor {
    std::array<Index, 4> n{};
    std::vector<Wide> values;
    explicit Tensor(const std::array<Index, 4>& extents)
        : n(extents), values(at(extents[0] * extents[1] * extents[2] * extents[3])) {}
    Wide& operator()(Index p, Index q, Index r, Index s) {
        return values[at(p + n[0] * (q + n[1] * (r + n[2] * s)))];
    }
    const Wide& operator()(Index p, Index q, Index r, Index s) const {
        return values[at(p + n[0] * (q + n[1] * (r + n[2] * s)))];
    }
};
// The first index carried over to the columns of c, and moved to the end: four calls carry all
// indices and restore their order.
Tensor carried(const Tensor& x, const Matrix<Wide>& c) {
    Tensor out({x.n[1], x.n[2], x.n[3], c.columns()});
    for (Index p = 0; p < c.columns(); ++p)
        for (Index s = 0; s < x.n[3]; ++s)
            for (Index r = 0; r < x.n[2]; ++r)
                for (Index q = 0; q < x.n[1]; ++q) {
                    Wide sum(0);
                    for (Index m = 0; m < x.n[0]; ++m)
                        sum += c(m, p) * x(m, q, r, s);
                    out(q, r, s, p) = sum;
                }
    return out;
}

// Holes and particles of a spin, exactly the numbers of binary64, and their squares.
struct Space {
    Matrix<Wide> holes, particles, hole_squares, particle_squares;
    std::vector<Wide> hole_levels, particle_levels;
    explicit Space(const posthf::SpinOrbitals<Narrow>& s) {
        const Index k = s.coefficients.rows(), n = s.coefficients.columns();
        const auto part = [&](Index from, Index to, bool square) {
            Matrix<Wide> out(k, to - from);
            for (Index p = from; p < to; ++p)
                for (Index m = 0; m < k; ++m) {
                    const Wide c = convert<Wide>(s.coefficients(m, p));
                    out(m, p - from) = square ? Wide(c * c) : c;
                }
            return out;
        };
        holes = part(0, s.occupied, false);
        hole_squares = part(0, s.occupied, true);
        particles = part(s.occupied, n, false);
        particle_squares = part(s.occupied, n, true);
        for (Index p = 0; p < n; ++p)
            (p < s.occupied ? hole_levels : particle_levels)
                .push_back(convert<Wide>(s.energies(p)));
    }
};
Tensor over_pairs(const Tensor& x, const Space& s, const Space& t, bool squares) {
    return carried(carried(carried(carried(x, squares ? s.hole_squares : s.holes),
                                   squares ? s.particle_squares : s.particles),
                           squares ? t.hole_squares : t.holes),
                   squares ? t.particle_squares : t.particles);
}
Real64 size(const Wide& x) { return math::abs(math::convert<Binary64>(x)); }
Real64 square(Real64 x) { return x * x; }
Table squares(Table t) {
    for (Real64& x : t.values)
        x *= x;
    return t;
}

// One pair of spins: t with the levels of binary64, for a closed shell 2 t_ij^ab - t_ij^ba, and
// the squares of the errors that rounding gives it and the stored amplitude, in units of e: the sum
// of the squares of the products of their transformation.
struct Block {
    std::size_t first, second, stored;
    Tensor t, error, stored_error;
    int factor; // of t (ia|jb)^(A) in the sum
};
std::vector<Block> plain_amplitudes(const std::vector<Space>& spaces, const Tensor& eri) {
    Tensor eri_squares = eri;
    for (Wide& x : eri_squares.values)
        x *= x;
    const bool closed = spaces.size() == 1;
    std::vector<Block> out;
    const auto add = [&](std::size_t first, std::size_t second) {
        const Space &s = spaces[first], &t = spaces[second];
        const bool equal = first == second;
        const Tensor x = over_pairs(eri, s, t, false), y = over_pairs(eri_squares, s, t, true),
                     none(x.n);
        Block b{first, second, equal ? first : 2, none, none, none, closed || !equal ? 2 : 1};
        for (Index c = 0; c < x.n[3]; ++c)
            for (Index j = 0; j < x.n[2]; ++j)
                for (Index a = 0; a < x.n[1]; ++a)
                    for (Index i = 0; i < x.n[0]; ++i) {
                        if (equal && !closed && (i == j || a == c))
                            continue;
                        const Wide delta = (s.hole_levels[at(i)] - s.particle_levels[at(a)]) +
                                           (t.hole_levels[at(j)] - t.particle_levels[at(c)]);
                        const Wide direct = x(i, a, j, c) / delta,
                                   own = y(i, a, j, c) / (delta * delta);
                        b.t(i, a, j, c) = direct;
                        b.error(i, a, j, c) = b.stored_error(i, a, j, c) = own;
                        if (!equal)
                            continue;
                        const Wide other = x(i, c, j, a) / delta,
                                   its = y(i, c, j, a) / (delta * delta);
                        b.t(i, a, j, c) = Wide(closed ? 2 : 1) * direct - other;
                        b.error(i, a, j, c) = Wide(closed ? 4 : 1) * own + its;
                        if (!closed)
                            b.stored_error(i, a, j, c) += its;
                    }
        out.push_back(std::move(b));
    };
    add(0, 0);
    if (!closed) {
        add(1, 1);
        add(0, 1);
    }
    return out;
}

// The part of the weight that comes from amplitudes with t_ij^ab = -t_ji^ba, what an exact loop
// would not see, over functions.
Tensor odd_weight(const std::vector<Block>& blocks, const std::vector<Space>& spaces,
                  const posthf::Mp2Densities<Narrow>& mp2) {
    const bool closed = spaces.size() == 1;
    const Index k = spaces.front().holes.rows();
    Tensor out({k, k, k, k});
    for (const Block& b : blocks) {
        if (b.first != b.second)
            continue;
        const auto& given = mp2.amplitudes[b.stored];
        const auto read = [&](Index i, Index a, Index j, Index c) -> Wide {
            const Wide value = convert<Wide>(given(i, a, j, c));
            return closed ? Wide(Wide(2) * value - convert<Wide>(given(i, c, j, a))) : value;
        };
        Tensor odd(b.t.n);
        for (Index c = 0; c < odd.n[3]; ++c)
            for (Index j = 0; j < odd.n[2]; ++j)
                for (Index a = 0; a < odd.n[1]; ++a)
                    for (Index i = 0; i < odd.n[0]; ++i)
                        odd(i, a, j, c) = (read(i, a, j, c) - read(j, c, i, a)) / Wide(2);
        const Space& s = spaces[b.first];
        Matrix<Wide> h(s.holes.columns(), k), v(s.particles.columns(), k); // transposed
        for (Index m = 0; m < k; ++m) {
            for (Index i = 0; i < h.rows(); ++i)
                h(i, m) = s.holes(m, i);
            for (Index a = 0; a < v.rows(); ++a)
                v(a, m) = s.particles(m, a);
        }
        const Tensor all = carried(carried(carried(carried(odd, h), v), h), v);
        for (Index q = 0; q < k; ++q)
            for (Index r = 0; r < k; ++r)
                for (Index n = 0; n < k; ++n)
                    for (Index m = 0; m < k; ++m)
                        out(m, n, r, q) += (all(m, n, r, q) + all(n, m, r, q) + all(m, n, q, r) +
                                            all(n, m, q, r)) /
                                           Wide(closed ? 2 : 4);
    }
    return out;
}

// The multiplicity of RSP-EQ-025 for functions that are shells, or zero for a quartet that the
// loop does not visit.
int visits(Index i, Index j, Index l, Index o) {
    if (j > i || o > l || l > i || (l == i && o > j))
        return 0;
    return (i != j ? 2 : 1) * (l != o ? 2 : 1) * (i != l || j != o ? 2 : 1);
}

void compare(const Recipe& recipe) {
    const std::string what = recipe.name + (recipe.method == rhf   ? " RHF"
                                            : recipe.method == uhf ? " UHF"
                                                                   : " ROHF");
    const Point<Narrow> p(recipe);
    const auto reference = posthf::make_spin_reference<Narrow>(
        {p.problem, p.result, p.options, nullptr, nullptr}, Index(0));
    auto mp2 = posthf::mp2_densities<Narrow>(reference, p.problem,
                                             {posthf::KeptAmplitudes::active, Index(512)});
    const Index k = p.problem.overlap.rows(), atoms = std::ssize(recipe.elements);
    const bool closed = reference.spin_summed;

    // The integrals of the wide type at the same positions.
    Positions<Wide> where;
    for (const auto& nucleus : p.molecule.nuclei())
        where.push_back({convert<Wide>(nucleus.position[0]), convert<Wide>(nucleus.position[1]),
                         convert<Wide>(nucleus.position[2])});
    const auto molecule = Point<Wide>::molecule_of(recipe, where);
    const auto set = Point<Wide>::basis_of(molecule, recipe);
    const auto integrals = Point<Wide>::integrals_of(molecule, set, recipe.kind);
    Tensor eri({k, k, k, k});
    std::copy_n(integrals.electron_repulsion.data(), eri.values.size(), eri.values.begin());
    std::vector<Space> spaces;
    for (const auto& s : reference.spins)
        spaces.emplace_back(s);
    const std::vector<Block> blocks = plain_amplitudes(spaces, eri);

    // The derivatives with respect to each nucleus, and the first part of the budget: the squares
    // of all products of the loop, each of an amplitude, four coefficients, a derivative and the
    // multiplicity. pair_density_size has the factor of the weight once.
    auto squared = amplitude_sizes(reference, mp2);
    for (auto& spin : squared.spins)
        spin = {squares(spin.holes), squares(spin.particles)};
    for (Table& t : squared.t)
        t = squares(t);
    const Table weights = scaled(pair_density_size(squared, k), Real64(1) / (closed ? 2 : 4));
    Table budgets(3, atoms); // the squares, in units of e
    std::vector<Tensor> derivatives(at(3 * atoms), Tensor({k, k, k, k}));
    const auto source = scf_gradient::detail::kernels<Wide>(molecule, set, recipe.kind);
    for (Index i = 0; i < k; ++i)
        for (Index j = 0; j <= i; ++j)
            for (Index l = 0; l <= i; ++l)
                for (Index o = 0; o <= l; ++o) {
                    const int images = visits(i, j, l, o);
                    if (images == 0)
                        continue;
                    const auto block = source.repulsion(i, j, l, o);
                    check(block.size() == 12, what + ": shells of one function");
                    const std::array<Index, 4> s{i, j, l, o};
                    for (std::size_t c = 0; c < 12; ++c) {
                        const Index atom = source.nuclei[at(s[c / 3])];
                        budgets(static_cast<Index>(c % 3), atom) +=
                            square(images * size(block[c])) * weights(i + k * j, l + k * o);
                        Tensor& d = derivatives[at(3 * atom) + c % 3];
                        const Wide v = d(i, j, l, o) + block[c];
                        d(i, j, l, o) = d(j, i, l, o) = d(i, j, o, l) = d(j, i, o, l) = v;
                        d(l, o, i, j) = d(o, l, i, j) = d(l, o, j, i) = d(o, l, j, i) = v;
                    }
                }

    // The number itself and the second part: the errors of t. That of the middle of t_ij^ab and
    // t_ji^ba enters twice.
    const Real64 e = scalar_traits<Narrow>::epsilon();
    Matrix<Wide> want(3, atoms);
    for (Index atom = 0; atom < atoms; ++atom)
        for (Index d = 0; d < 3; ++d) {
            const Tensor& derivative = derivatives[at(3 * atom + d)];
            if (std::ranges::all_of(derivative.values, [](const Wide& x) { return x == Wide(0); }))
                continue;
            for (const Block& b : blocks) {
                const Tensor x = over_pairs(derivative, spaces[b.first], spaces[b.second], false);
                const int orders = b.first == b.second ? 2 : 1;
                for (std::size_t i = 0; i < x.values.size(); ++i) {
                    want(d, atom) += Wide(b.factor) * b.t.values[i] * x.values[i];
                    budgets(d, atom) +=
                        orders * square(b.factor * size(x.values[i])) * size(b.error.values[i]);
                }
            }
        }

    // First with the amplitudes as they are, then with a part that changes its sign under the
    // exchange of both pairs, of the size that the budget allows for an amplitude: the rounding of
    // a run has one that differs from kernel to kernel and is sometimes small.
    const Matrix<Narrow> zero(k, k);
    const std::vector<Index> ones(at(k), Index(1));
    for (const bool planted : {false, true}) {
        for (const Block& b : blocks) {
            if (!planted || b.first != b.second)
                continue;
            auto& t = mp2.amplitudes[b.stored];
            const Index holes = t.extents[0], n = holes * t.extents[1];
            for (Index q = 0; q < n; ++q)
                for (Index r = 0; r < q; ++r) {
                    const Real64 error =
                        size(b.stored_error(r % holes, r / holes, q % holes, q / holes));
                    const Real64 h = ((q + r) % 2 == 0 ? 64 : -64) * e * math::sqrt(error);
                    t.values(r + n * q) += h;
                    t.values(q + n * r) -= h;
                }
        }
        posthf::PairDensity<Narrow> pairs(reference, mp2, shell_ranges(p.set, recipe.kind),
                                          std::numeric_limits<Index>::max());
        const scf_gradient::PairStream<Narrow> stream{
            ones, [&](Index m) { pairs.begin(m); },
            [&](Index n, std::span<Narrow> block) { pairs.fill(n, block); }};
        const auto gradient = scf_gradient::correlated_gradient<Narrow>(
            p.gradient, {zero, zero, zero, std::nullopt, &p.reduction, Narrow(0), &stream});
        const Matrix<Narrow>& found = gradient.two_electron_nonseparable;

        const Tensor odd = odd_weight(blocks, spaces, mp2);
        Real64 share = 0, blind = 0, worst = 0, widest = 0, effect = 0;
        for (Index atom = 0; atom < atoms; ++atom)
            for (Index d = 0; d < 3; ++d) {
                const Real64 budget = 64 * e * math::sqrt(budgets(d, atom));
                const Real64 error = size(Wide(convert<Wide>(found(d, atom)) - want(d, atom)));
                check(error <= budget, what + ", " + std::to_string(atom) + "," +
                                           std::to_string(d) + ": error " + text(error) +
                                           ", budget " + text(budget));
                if (budget == Real64(0))
                    continue;
                // What the loop would make of the odd part if it reached the weight.
                Wide lost(0);
                const Tensor& derivative = derivatives[at(3 * atom + d)];
                for (Index i = 0; i < k; ++i)
                    for (Index j = 0; j < k; ++j)
                        for (Index l = 0; l < k; ++l)
                            for (Index o = 0; o < k; ++o)
                                if (const int images = visits(i, j, l, o); images != 0)
                                    lost += Wide(images) * odd(i, j, l, o) * derivative(i, j, l, o);
                share = std::max(share, error / budget);
                blind = std::max(blind, size(lost) / budget);
                worst = std::max(worst, error);
                widest = std::max(widest, budget);
                effect = std::max(effect, size(lost));
            }
        std::cout << what << ", " << k << " functions, condition number "
                  << text(Narrow(p.reduction.spectrum(k - 1) / p.reduction.spectrum(0)))
                  << (planted ? ", planted part" : "") << ": largest error " << text(worst)
                  << ", budget " << text(widest) << ", share " << text(share)
                  << "; with one order of the pairs " << text(effect) << " more, " << text(blind)
                  << " of a budget\n";
        check(!planted || blind > Real64(10),
              what + ": the budget would not see one order of the pairs");
    }
}
} // namespace

// Usage: test_mp2_near_dependence rhf|uhf|rohf
int main(int argc, char** argv) {
    try {
        const std::string_view method = argc == 2 ? argv[1] : "";
        check(method == "rhf" || method == "uhf" || method == "rohf", "wrong arguments");
        establish_numerical_context({.mpfr_precision_bits = 256});
        // Cases in which the SCF converges in 11 to 22 steps with every kernel. For ROHF a stronger
        // dependence would be refused by the reference.
        if (method == "rohf")
            compare(chain(rohf, "1.1", "2.2", {"2.0", "0.5", "0.15"}));
        else
            compare(chain(method == "rhf" ? rhf : uhf, "1", "2", {"0.4", "0.1"}));
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
