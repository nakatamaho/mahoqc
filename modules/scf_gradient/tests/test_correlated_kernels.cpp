// The correlated gradient with the derivative integrals of Gaussian functions, on weights without a
// meaning: the canonical loop with its multiplicities against the sum over all ordered shells,
// RSP-EQ-025, for shells that occur twice and d functions of both kinds, and the public function:
// what it refuses, in which order, and what each input may change. Budgets and cases:
// docs/verification/mp2-gradients.md, "Budgets of part C", "Tests of the gradient".
#include "contraction_budget.hpp"
#include "gradient_molecule.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <iostream>

namespace {
using namespace mahoqc;
using namespace mahoqc::scf_gradient;
using namespace mahoqc::scf_gradient::test;
using posthf::test::same_matrix;
using posthf::test::Shares;
using enum ErrorKind;
namespace rt = mahoqc::response_gradient::test;
namespace seam = mahoqc::scf_gradient::detail;

// Small multiples of a power of two: every average over the permutations is exact.
class Numbers {
  public:
    template <RealScalar R> R next() {
        state_ = (state_ * 1103 + 12345) % 65521;
        return R(static_cast<int>(state_ % 63) - 31) / R(32);
    }
    template <RealScalar R> Matrix<R> matrix(Index rows, Index columns) {
        Matrix<R> m(rows, columns);
        for (Index q = 0; q < columns; ++q)
            for (Index p = 0; p < rows; ++p)
                m(p, q) = next<R>();
        return m;
    }
    template <RealScalar R> Matrix<R> symmetric(Index k) {
        Matrix<R> m(k, k);
        for (Index q = 0; q < k; ++q)
            for (Index p = 0; p <= q; ++p)
                m(p, q) = m(q, p) = next<R>();
        return m;
    }

  private:
    std::uint64_t state_ = 7;
};

template <RealScalar R> Matrix<R> sum(const Matrix<R>& a, const Matrix<R>& b) {
    return posthf::test::sum(a, b);
}

// Everything that a contraction is given, random, for any basis.
template <RealScalar R> struct Weights {
    Index k;
    seam::SpinDensities<R> densities;
    Matrix<R> density;
    scf::SpinFock<R> fock;
    std::array<Matrix<R>, 2> relaxed;
    Matrix<R> omega, modes;
    scf::Orthogonalization<R> reduction;
    // A weight without any symmetry and its average over the eight permutations.
    std::vector<R> pairs, averaged;
    std::vector<Index> sizes;
    PairStream<R> stream;
    int begun = 0;

    Weights(const std::vector<Index>& shells, Index dropped, Numbers& numbers) : sizes(shells) {
        k = 0;
        for (const Index s : sizes)
            k += s;
        densities = {numbers.symmetric<R>(k), numbers.symmetric<R>(k)};
        density = sum(densities.alpha, densities.beta);
        fock = {numbers.symmetric<R>(k), numbers.symmetric<R>(k), R(0), R(0)};
        relaxed = {numbers.symmetric<R>(k), numbers.symmetric<R>(k)};
        omega = numbers.symmetric<R>(k);
        modes = numbers.matrix<R>(k, dropped > 0 ? k : 0);
        // The formula asks for no orthonormal vectors.
        reduction.retained = numbers.matrix<R>(k, k - dropped);
        reduction.dropped = numbers.matrix<R>(k, dropped);
        reduction.spectrum = Vector<R>(k);
        for (Index i = 0; i < k; ++i)
            reduction.spectrum(i) =
                i < dropped ? R(static_cast<int>(i) + 1) / R(16) : R(static_cast<int>(i)) / R(2);
        pairs.resize(at(k * k * k * k));
        for (R& x : pairs)
            x = numbers.next<R>();
        averaged.resize(pairs.size());
        every([&](std::array<Index, 4> f) {
            R all(0);
            for (int turn = 0; turn < 8; ++turn) {
                auto g = f;
                if (turn & 1)
                    std::swap(g[0], g[1]);
                if (turn & 2)
                    std::swap(g[2], g[3]);
                if (turn & 4)
                    g = {g[2], g[3], g[0], g[1]};
                all += pairs[place(g)];
            }
            averaged[place(f)] = all / R(8);
        });
        stream = {sizes, [this](Index m) { first_ = m, ++begun; },
                  [this](Index n, std::span<R> block) { fill(n, block); }};
    }
    Weights(const Weights&) = delete;
    Weights& operator=(const Weights&) = delete;

    std::size_t place(const std::array<Index, 4>& f) const {
        return at(f[0] + k * (f[1] + k * (f[2] + k * f[3])));
    }
    template <class Visit> void every(Visit&& visit) const {
        for (Index d = 0; d < k; ++d)
            for (Index c = 0; c < k; ++c)
                for (Index b = 0; b < k; ++b)
                    for (Index a = 0; a < k; ++a)
                        visit(std::array<Index, 4>{a, b, c, d});
    }
    CorrelationWeights<R> view() const {
        return {relaxed[0],
                relaxed[1],
                omega,
                reduction.dropped.columns() > 0 ? std::optional{linalg::ConstMatrixView<R>(modes)}
                                                : std::nullopt,
                &reduction,
                R(0),
                &stream};
    }

  private:
    Index start(Index shell) const {
        Index f = 0;
        for (Index s = 0; s < shell; ++s)
            f += sizes[at(s)];
        return f;
    }
    void fill(Index n, std::span<R> block) const {
        const Index m0 = start(first_), n0 = start(n), upto = m0 + sizes[at(first_)];
        std::size_t next = 0;
        for (Index d = 0; d < upto; ++d)
            for (Index c = 0; c < upto; ++c)
                for (Index b = 0; b < sizes[at(n)]; ++b)
                    for (Index a = 0; a < sizes[at(first_)]; ++a)
                        block[next++] = averaged[place({m0 + a, n0 + b, c, d})];
        check(next == block.size(), "the block of the stream has another size");
    }
    Index first_ = 0;
};

// The ten terms over all ordered shells, with weights as they come from the energy: no average
// over permutations, no multiplicity.
template <RealScalar R>
std::array<Matrix<R>, 10> all_ordered(const seam::BlockSource<R>& source, const Weights<R>& w,
                                      const system::Molecule<R>& molecule) {
    const Index atoms = std::ssize(molecule.nuclei()), k = w.k, shells = std::ssize(source.sizes);
    std::array<Matrix<R>, 10> out;
    for (auto& t : out)
        t = Matrix<R>(3, atoms);
    const auto nuclear = system::nuclear_repulsion_gradient(molecule);
    for (Index a = 0; a < atoms; ++a)
        for (Index d = 0; d < 3; ++d)
            out[0](d, a) = nuclear[at(a)][at(d)];
    const Matrix<R> relaxed = sum(w.relaxed[0], w.relaxed[1]);
    const std::array<const Matrix<R>*, 2> p{&w.densities.alpha, &w.densities.beta},
        f{&w.fock.alpha, &w.fock.beta};
    Matrix<R> omega(k, k), coupling(k, k);
    for (std::size_t s = 0; s < 2; ++s) {
        const Matrix<R> fp = rt::sums(*f[s], *p[s]);
        rt::add(omega, rt::sums(*p[s], fp));
        rt::add(coupling, fp);
        rt::add(coupling, fp); // the factor 2 of GRD-EQ-004
    }
    std::vector<Index> first{0};
    for (const Index s : source.sizes)
        first.push_back(first.back() + s);
    std::vector<Matrix<R>> overlap;
    for (Index c = 0; c < 3 * atoms; ++c)
        overlap.emplace_back(k, k);
    for (Index i = 0; i < shells; ++i)
        for (Index j = 0; j < shells; ++j) {
            const Index ni = source.sizes[at(i)], nj = source.sizes[at(j)], size = ni * nj;
            const auto block = source.one_electron(i, j);
            for (Index e = 0; e < size; ++e)
                for (Index d = 0; d < 3; ++d) {
                    const Index m = first[at(i)] + e % ni, n = first[at(j)] + e / ni;
                    for (Index slot = 0; slot < 2; ++slot) {
                        const std::size_t x = at(e + size * (d + 3 * slot));
                        const Index atom = source.nuclei[at(slot == 0 ? i : j)];
                        const R h = block.kinetic_energy[x] + block.nuclear_attraction[x];
                        out[1](d, atom) += w.density(m, n) * h;
                        out[5](d, atom) += relaxed(m, n) * h;
                        out[3](d, atom) -= omega(m, n) * block.overlap[x];
                        out[8](d, atom) -= w.omega(m, n) * block.overlap[x];
                        overlap[at(d + 3 * atom)](m, n) += block.overlap[x];
                    }
                }
            for (Index atom = 0; atom < atoms; ++atom) {
                const auto center = source.attraction_center(i, j, atom);
                for (Index e = 0; e < size; ++e)
                    for (Index d = 0; d < 3; ++d) {
                        const Index m = first[at(i)] + e % ni, n = first[at(j)] + e / ni;
                        out[1](d, atom) += w.density(m, n) * center[at(e + size * d)];
                        out[5](d, atom) += relaxed(m, n) * center[at(e + size * d)];
                    }
            }
            for (Index l = 0; l < shells; ++l)
                for (Index o = 0; o < shells; ++o) {
                    const std::array<Index, 4> s{i, j, l, o};
                    const auto quartet = source.repulsion(i, j, l, o);
                    const Index nl = source.sizes[at(l)], all = std::ssize(quartet) / 12;
                    for (Index e = 0; e < all; ++e) {
                        const Index m = first[at(i)] + e % ni, n = first[at(j)] + e / ni % nj,
                                    la = first[at(l)] + e / size % nl,
                                    ka = first[at(o)] + e / size / nl;
                        R reference = w.density(m, n) * w.density(la, ka),
                          separable = relaxed(m, n) * w.density(la, ka);
                        for (std::size_t x = 0; x < 2; ++x) {
                            reference -= (*p[x])(m, la) * (*p[x])(n, ka);
                            separable -= w.relaxed[x](m, la) * (*p[x])(n, ka);
                        }
                        for (std::size_t slot = 0; slot < 4; ++slot)
                            for (Index d = 0; d < 3; ++d) {
                                const Index atom = source.nuclei[at(s[slot])];
                                const R& x =
                                    quartet[at(e + all * (d + 3 * static_cast<Index>(slot)))];
                                out[2](d, atom) += reference / R(2) * x;
                                out[6](d, atom) += separable * x;
                                out[7](d, atom) += w.pairs[w.place({m, n, la, ka})] * x;
                            }
                    }
                }
        }
    const auto& r = w.reduction;
    const Index dropped = r.dropped.columns();
    for (Index c = 0; c < 3 * atoms; ++c)
        for (Index i = 0; i < dropped; ++i)
            for (Index j = 0; j < k - dropped; ++j) {
                const auto element = [&](const Matrix<R>& m) -> R {
                    R x(0);
                    for (Index q = 0; q < k; ++q)
                        for (Index o = 0; o < k; ++o)
                            x += r.dropped(o, i) * m(o, q) * r.retained(q, j);
                    return x;
                };
                const R factor =
                    element(overlap[at(c)]) / (r.spectrum(dropped + j) - r.spectrum(i));
                out[4](c % 3, c / 3) += factor * element(coupling);
                out[9](c % 3, c / 3) += factor * element(w.modes);
            }
    return out;
}

// Four shells on three nuclei; the second and the third are the same.
Recipe two_kinds(basis::FunctionKind kind) {
    Recipe r = water();
    r.kind = kind;
    r.shells = {{0, 2, {"0.9"}, {"1"}},
                {1, 0, {"0.45"}, {"1"}},
                {1, 0, {"0.45"}, {"1"}},
                {2, 1, {"0.6"}, {"1"}}};
    return r;
}

template <RealScalar R> void canonical(basis::FunctionKind kind) {
    Shares<R> shares;
    Numbers numbers;
    const Recipe recipe = two_kinds(kind);
    // Any determinant: the matrices are replaced.
    io::SystemInput<R> input;
    const auto where = positions<R>(recipe);
    for (std::size_t a = 0; a < 3; ++a) {
        io::Atom<R> atom;
        atom.element = recipe.elements[a];
        atom.position = where[a];
        input.geometry.atoms.push_back(atom);
    }
    const auto molecule = system::make_molecule(input);
    basis::BasisInput shells;
    shells.functions = kind;
    for (const ShellText& s : recipe.shells)
        shells.shells.push_back({s.atom, s.l, s.exponents, s.coefficients, "basis"});
    const auto set = basis::detail::make_basis_set(molecule, shells, {});
    const auto source = remembered(seam::kernels<R>(molecule, set, kind));
    const Index d = kind == basis::FunctionKind::cartesian ? 6 : 5;
    check(source.sizes == std::vector<Index>{d, 1, 1, 3} &&
              source.nuclei == std::vector<Index>{0, 1, 1, 2},
          "shells of the test basis");
    Weights<R> w(source.sizes, 2, numbers);
    const seam::Determinant<R> determinant{molecule, w.density, w.densities, w.fock, w.reduction,
                                           kind,     R(0),      nullptr,     false};
    const auto weights = w.view();
    const auto got =
        seam::contract<R>(determinant, source, seam::overlap_gap<R>(w.reduction, kind), &weights);
    // Weights that are smaller by a power of two give the same bits, smaller by this factor: no
    // element is left out for its size. In binary32 a smaller one would leave the normal numbers.
    const R factor =
        math::integer_power(R(2), Index(scalar_traits<R>::precision() < 53 ? -40 : -200));
    const auto scale_all = [&](const R& by) {
        for (Matrix<R>* m : {&w.relaxed[0], &w.relaxed[1], &w.omega, &w.modes})
            for (Index q = 0; q < m->columns(); ++q)
                for (Index p = 0; p < m->rows(); ++p)
                    (*m)(p, q) *= by;
        for (R& x : w.averaged)
            x *= by;
    };
    scale_all(factor);
    const auto small =
        seam::contract<R>(determinant, source, seam::overlap_gap<R>(w.reduction, kind), &weights);
    scale_all(R(1) / factor);
    const auto whole = terms_of(got), little = terms_of(small);
    for (std::size_t t = 0; t < 10; ++t)
        for (Index a = 0; a < 3; ++a)
            for (Index c = 0; c < 3; ++c)
                check((*little[t])(c, a) == (t < 5 ? R(1) : factor) * (*whole[t])(c, a),
                      std::string("small weights, ") + term_names[t]);
    const auto want = all_ordered(source, w, molecule);
    Given x;
    x.p = {table<R>(w.densities.alpha), table<R>(w.densities.beta)};
    x.f = {table<R>(w.fock.alpha), table<R>(w.fock.beta)};
    x.d = {table<R>(w.relaxed[0]), table<R>(w.relaxed[1])};
    x.omega_correlation = table<R>(w.omega);
    x.modes_correlation = table<R>(w.modes);
    x.pairs = Table(w.k * w.k, w.k * w.k);
    w.every([&](std::array<Index, 4> f) {
        // The products that form the average.
        for (int turn = 0; turn < 8; ++turn) {
            auto g = f;
            if (turn & 1)
                std::swap(g[0], g[1]);
            if (turn & 2)
                std::swap(g[2], g[3]);
            if (turn & 4)
                g = {g[2], g[3], g[0], g[1]};
            x.pairs(f[0] + w.k * f[1], f[2] + w.k * f[3]) +=
                math::abs(math::convert<Binary64>(w.pairs[w.place(g)])) / 8;
        }
    });
    const Terms scale = given_scales<R>(source, molecule, x, Modes(w.reduction));
    const auto found = terms_of(got);
    const std::string what = kind == basis::FunctionKind::cartesian ? "cartesian" : "spherical";
    for (std::size_t t = 0; t < 10; ++t)
        for (Index a = 0; a < 3; ++a) {
            for (Index c = 0; c < 3; ++c)
                shares.at_most(term_names[t], R((*found[t])(c, a) - want[t](c, a)),
                               R(scalar_traits<R>::epsilon() * convert<R>(scale[t](c, a))), what);
        }
    // The sum of the forces of each term, with any weights.
    for (std::size_t t = 0; t < 10; ++t)
        for (Index c = 0; c < 3; ++c) {
            R force(0), bound(0);
            for (Index a = 0; a < 3; ++a) {
                force += (*found[t])(c, a);
                bound += scalar_traits<R>::epsilon() * convert<R>(scale[t](c, a));
            }
            shares.at_most("sum of the forces", force, bound, what + ", " + term_names[t]);
        }
    shares.print("canonical against all ordered shells");
}
// ---- the public function -------------------------------------------------------------------

template <class F> void reject(F&& f, std::string_view text, ErrorKind kind) {
    try {
        f();
    } catch (const Error& e) {
        check(e.kind() == kind && e.location().empty() &&
                  std::string_view(e.what()).find(text) != std::string_view::npos,
              "wanted: " + std::string(text) + "; found: " + e.what());
        return;
    }
    check(false, "not refused: " + std::string(text));
}

[[noreturn]] void numerical_range() { throw Error(numerical_failure, "a kernel out of its range"); }

template <RealScalar R> std::vector<Index> sizes_of(const Point<R>& p) {
    return seam::kernels<R>(p.molecule, p.set, p.gradient.kind).sizes;
}

// The reduction of the point with random weights of its shapes.
template <RealScalar R> struct Case {
    Weights<R> weights;
    explicit Case(const Point<R>& p, Numbers& numbers)
        : weights(sizes_of(p), p.reduction.dropped.columns(), numbers) {
        weights.reduction = {p.reduction.x.clone(), p.reduction.retained.clone(),
                             p.reduction.spectrum.clone(), p.reduction.dropped.clone()};
    }
};

// `reference` is hf_gradient whatever the weights are; weights of zero add nothing.
template <RealScalar R> void reference_part() {
    Numbers numbers;
    using enum scf::Method;
    for (const Recipe& recipe : {water(), hydroxyl(uhf), amidogen(rohf), hydrogens(rhf),
                                 hydrogens(uhf), hydrogens(rohf)}) {
        const Point<R> p(recipe);
        const std::string what = recipe.name;
        const Gradient<R> hf = hf_gradient<R>(p.gradient);
        Case<R> c(p, numbers);
        CorrelationWeights<R> weights = c.weights.view();
        const auto random = correlated_gradient<R>(p.gradient, weights);
        check(same(random.reference, hf), what + ": the reference part with random weights");
        const auto terms = terms_of(random);
        const Matrix<R> zero(3, std::ssize(p.molecule.nuclei()));
        for (std::size_t t = 5; t < 10; ++t)
            check(same_matrix(*terms[t], zero) == (t == 9 && !weights.truncation),
                  what + ": a correlation term without a contribution");
        check(random.diagnostics.term_scale >= hf.diagnostics.term_scale &&
                  random.warnings.size() >= (weights.truncation ? 1U : 0U),
              what + ": diagnostics of the total");
        // The sum in the order of the design, and the largest component.
        R largest(0);
        for (Index a = 0; a < zero.columns(); ++a)
            for (Index d = 0; d < 3; ++d) {
                R all(0);
                for (const Matrix<R>* t : terms) {
                    all += (*t)(d, a);
                    largest = math::max(largest, R(math::abs((*t)(d, a))));
                }
                check(all == random.total(d, a), what + ": total");
            }
        check(largest == random.diagnostics.term_scale &&
                  random.diagnostics.symmetry_gate == gradient_symmetry_gate<R>(largest),
              what + ": scale of the ten terms");
        // The loop asks for every first shell once.
        check(c.weights.begun == std::ssize(c.weights.sizes), what + ": first shells");

        const Index k = c.weights.k;
        for (Matrix<R>* m : {&c.weights.relaxed[0], &c.weights.relaxed[1], &c.weights.omega})
            *m = Matrix<R>(k, k);
        if (weights.truncation)
            c.weights.modes = Matrix<R>(k, k);
        std::ranges::fill(c.weights.averaged, R(0));
        for (const bool stream : {true, false}) {
            CorrelationWeights<R> nothing = c.weights.view();
            if (!stream)
                nothing.pairs = nullptr;
            const auto got = correlated_gradient<R>(p.gradient, nothing);
            check(same(got.reference, hf) && same(got.diagnostics, hf.diagnostics) &&
                      got.warnings == hf.warnings,
                  what + ": weights of zero change the reference or its diagnostics");
            const auto all = terms_of(got);
            for (Index a = 0; a < zero.columns(); ++a)
                for (Index d = 0; d < 3; ++d) {
                    check(got.total(d, a) == hf.total(d, a), what + ": total with zero weights");
                    for (std::size_t t = 5; t < 10; ++t)
                        check((*all[t])(d, a) == R(0), what + ": a term of zero weights");
                }
        }
    }
}

// What the response residual and the reduction change, and what they do not.
template <RealScalar R> void inputs() {
    Numbers numbers;
    // Without p functions no weight has a torque; the smallest mode of water is dropped instead.
    Recipe truncated = water();
    {
        const Point<R> whole(truncated);
        const auto& s = whole.reduction.spectrum;
        truncated.cutoff = format_decimal(R((s(0) + s(1)) / R(2)));
    }
    for (const Recipe& recipe : {water(), truncated}) {
        const Point<R> p(recipe);
        Case<R> c(p, numbers);
        CorrelationWeights<R> w = c.weights.view();
        const auto torque = [](const auto& x) -> R {
            return std::ranges::max(x.diagnostics.net_torque, {},
                                    [](const R& t) { return R(math::abs(t)); });
        };
        const auto warned = [](const auto& x) {
            return std::ranges::any_of(x.warnings, [](const std::string& t) {
                return t.find("net torque") != std::string::npos;
            });
        };
        // Random weights have a torque far above the rounding part of the gate; 16 s_z is half of
        // it and twice as large.
        const auto first = correlated_gradient<R>(p.gradient, w);
        const R size = math::abs(torque(first));
        check(size > R(1) / R(1000) && warned(first),
              recipe.name + ": no torque to test: " + format_decimal(size));
        w.response_residual = size / R(32);
        const auto below = correlated_gradient<R>(p.gradient, w);
        w.response_residual = size / R(8);
        const auto above = correlated_gradient<R>(p.gradient, w);
        check(warned(below) && !warned(above), recipe.name + ": the gate of the torque");
        const auto s = terms_of(below), t = terms_of(above), u = terms_of(first);
        for (std::size_t i = 0; i < 10; ++i)
            check(same_matrix(*s[i], *t[i]) && same_matrix(*s[i], *u[i]),
                  recipe.name + ": the residual changes a term");
        check(same(below.reference, above.reference) && same(below.reference, first.reference) &&
                  same_matrix(below.total, above.total) &&
                  same(below.diagnostics, above.diagnostics),
              recipe.name + ": the residual changes the reference or a number of the total");

        // The reduction is the one that is given: the cutoff of the problem is not read, and other
        // vectors change the term of the dropped modes alone, in both parts.
        GradientProblem<R> other = p.gradient;
        other.overlap_cutoff = R(1) / R(2);
        check(same_matrix(correlated_gradient<R>(other, w).total, above.total),
              recipe.name + ": the cutoff of the problem is used");
        check(w.truncation.has_value() == !recipe.cutoff.empty(), recipe.name + ": dropped mode");
        if (!w.truncation)
            continue;
        for (Index i = 0; i < c.weights.k; ++i)
            c.weights.reduction.dropped(i, 0) *= R(2);
        const auto scaled = correlated_gradient<R>(p.gradient, w);
        const auto v = terms_of(scaled);
        for (std::size_t i = 0; i < 10; ++i)
            for (Index a = 0; a < above.total.columns(); ++a)
                for (Index d = 0; d < 3; ++d)
                    check((*v[i])(d, a) == ((i == 4 || i == 9) ? R(4) : R(1)) * (*t[i])(d, a),
                          recipe.name + ": another reduction than the given one");
    }
}

template <RealScalar R> void refusals() {
    Numbers numbers;
    Point<R> p(hydrogens(scf::Method::rhf));
    const Point<R> full(water());
    Case<R> c(p, numbers), d(full, numbers);
    const R infinity = scalar_traits<R>::largest() * R(2), nan = infinity - infinity;
    const auto refuse = [&](auto&& change, std::string_view text, ErrorKind kind,
                            const Point<R>& point, Case<R>& from) {
        CorrelationWeights<R> w = from.weights.view();
        change(w);
        reject([&] { (void)correlated_gradient<R>(point.gradient, w); }, text, kind);
    };
    const auto form = [&](auto&& change, std::string_view text) {
        refuse(change, text, internal_error, p, c);
        // Before a gap that is too small.
        auto& s = c.weights.reduction.spectrum;
        const R kept = s(1);
        s(1) = s(0);
        refuse(change, text, internal_error, p, c);
        s(1) = kept;
    };
    // Shapes and forms.
    const Matrix<R> small(3, 3), wide(4, 5), square(4, 4);
    for (const Matrix<R>* m : {&small, &wide}) {
        form([&](auto& w) { w.density_alpha = *m; }, "shape of the correlation weights");
        form([&](auto& w) { w.density_beta = *m; }, "shape of the correlation weights");
        form([&](auto& w) { w.energy_weighted = *m; }, "shape of the correlation weights");
        form([&](auto& w) { w.truncation = *m; }, "shape of the correlation weights");
    }
    form([](auto& w) { w.truncation.reset(); }, "missing or superfluous");
    const Matrix<R> seven(7, 7);
    refuse([&](auto& w) { w.truncation = seven; }, "missing or superfluous", internal_error, full,
           d);
    form([](auto& w) { w.reduction = nullptr; }, "no overlap reduction");
    for (const R& x : {R(-1), R(-scalar_traits<R>::smallest_normal()), nan, infinity, R(-infinity)})
        form([&](auto& w) { w.response_residual = x; }, "residual of the response equation");
    // Matrices of which the loop would read one triangle; what is not finite is left for later.
    for (Matrix<R>* m : {&c.weights.relaxed[0], &c.weights.relaxed[1], &c.weights.omega})
        for (const auto& [i, j] : {std::pair<Index, Index>{0, 3}, {2, 1}}) {
            const R kept = (*m)(i, j);
            (*m)(i, j) = math::adjacent(kept, true);
            form([](auto&) {}, "weights that are not symmetric");
            (*m)(i, j) = kept;
        }
    // The residual of the last SCF iteration, which only the total adds to that of the response.
    for (const R& x : {nan, infinity, R(-1)}) {
        scf::ScfResult<R>& result = p.result;
        const R kept = std::exchange(result.history.back().max_residual, x);
        form([](auto&) {}, "residual of the last SCF iteration");
        result.history.back().max_residual = kept;
    }
    // Shells of four nuclei beside a molecule of three.
    const Point<R> three(water());
    const GradientProblem<R> apart{three.molecule,
                                   p.set,
                                   p.gradient.kind,
                                   p.problem,
                                   p.result,
                                   p.gradient.method,
                                   p.gradient.overlap_cutoff,
                                   nullptr,
                                   false};
    reject([&] { (void)correlated_gradient<R>(apart, c.weights.view()); },
           "a shell without its nucleus", internal_error);
    // A stream without its shells or without a function.
    const auto stream = [&](auto&& change) {
        PairStream<R> other = c.weights.stream;
        change(other);
        form([&](auto& w) { w.pairs = &other; }, "a pair density without the shells");
    };
    const std::vector<Index> fewer{1, 1, 1}, others{1, 1, 2, 1};
    stream([&](auto& x) { x.sizes = {}; });
    stream([&](auto& x) { x.sizes = fewer; });
    stream([&](auto& x) { x.sizes = others; });
    stream([](auto& x) { x.begin = {}; });
    stream([](auto& x) { x.fill = {}; });
    // Reductions of another rank or shape. The one with the cutoff of full rank fits to itself.
    const scf::Orthogonalization<R> whole =
        scf::reduce_overlap<R>(p.problem.overlap, R(R(1) / R(10000)));
    check(whole.dropped.columns() == 0, "a reduction of full rank");
    refuse([&](auto& w) { w.reduction = &whole, w.truncation.reset(); }, "retained overlap count",
           internal_error, p, c);
    const auto reduction = [&](auto&& change, std::string_view text, ErrorKind kind) {
        scf::Orthogonalization<R> x{p.reduction.x.clone(), p.reduction.retained.clone(),
                                    p.reduction.spectrum.clone(), p.reduction.dropped.clone()};
        change(x);
        refuse([&](auto& w) { w.reduction = &x; }, text, kind, p, c);
    };
    const std::string_view shape = "shape of the overlap reduction";
    reduction([](auto& x) { x.spectrum = Vector<R>(3); }, shape, internal_error);
    reduction([](auto& x) { x.retained = Matrix<R>(3, 3); }, shape, internal_error);
    reduction([](auto& x) { x.retained = Matrix<R>(4, 0); }, shape, internal_error);
    reduction([](auto& x) { x.retained = Matrix<R>(4, 5); }, shape, internal_error);
    reduction([](auto& x) { x.dropped = Matrix<R>(4, 2); }, shape, internal_error);
    reduction([](auto& x) { x.dropped = Matrix<R>(3, 1); }, shape, internal_error);
    reduction([](auto& x) { std::swap(x.spectrum(2), x.spectrum(3)); }, "order of the overlap",
              internal_error);
    // The gap, before any derivative integral and any weight that is not finite.
    c.weights.omega(0, 0) = nan;
    reduction([](auto& x) { x.spectrum(1) = x.spectrum(0); },
              "between the retained and the dropped", numerical_failure);
    const R gate = R(64) * scalar_traits<R>::epsilon() * math::max(R(1), p.reduction.spectrum(3));
    reduction([&](auto& x) { x.spectrum(0) = x.spectrum(1) - gate / R(2); },
              "between the retained and the dropped", numerical_failure);
    for (const R& x : {nan, infinity})
        for (const Index i : {Index{0}, Index{2}, Index{3}}) {
            if (i != 3 && !(x != x))
                continue; // an infinity elsewhere is not in order
            reduction([&](auto& y) { y.spectrum(i) = x; }, "overlap reduction is not finite",
                      numerical_failure);
        }
    reduction([&](auto& y) { y.retained(2, 1) = nan; }, "overlap reduction is not finite",
              numerical_failure);
    reduction([&](auto& y) { y.dropped(2, 0) = nan; }, "overlap reduction is not finite",
              numerical_failure);
    // A difference of eigenvalues beyond the range would give a quotient of zero.
    const R most = scalar_traits<R>::largest();
    reduction([&](auto& y) { y.spectrum(0) = -most, y.spectrum(3) = most; },
              "overlap reduction is not finite", numerical_failure);
    c.weights.omega(0, 0) = R(0);

    // A weight that is not finite, by the name of its term; the first one of two.
    const auto term = [&](auto&& change, std::string_view name) {
        Case<R> x(p, numbers);
        change(x.weights);
        reject([&] { (void)correlated_gradient<R>(p.gradient, x.weights.view()); },
               "The MP2 " + std::string(name) + " term of the gradient is not finite",
               numerical_failure);
    };
    for (const R& x : {nan, infinity, R(-infinity)}) {
        term([&](auto& w) { w.relaxed[0](0, 0) = x, w.omega(0, 0) = x; }, "one-electron");
        term([&](auto& w) { w.relaxed[1](3, 2) = w.relaxed[1](2, 3) = x; }, "one-electron");
        // An element that no pair of shells reads.
        term([&](auto& w) { w.relaxed[1](0, 3) = x; }, "one-electron");
        term([&](auto& w) { w.averaged[w.place({2, 1, 1, 0})] = x, w.omega(1, 1) = x; },
             "nonseparable two-electron");
        term([&](auto& w) { w.omega(3, 0) = x, w.modes(0, 1) = x; }, "overlap");
        // An element that no pair of shells reads.
        term([&](auto& w) { w.omega(0, 3) = x; }, "overlap");
        term([&](auto& w) { w.modes(1, 2) = x; }, "retained-space complement");
        // A row that only a zero multiplies, which a product of matrices may leave out.
        term([&](auto& w) { w.reduction.dropped(1, 0) = R(0), w.modes(1, 2) = x; },
             "retained-space complement");
    }
}

// Through the seam: a derivative integral that is not finite, the error of a kernel before that of
// a weight, and sums that leave the range although every term is finite.
template <RealScalar R> void blocks() {
    Numbers numbers;
    const Point<R> p(hydrogens(scf::Method::rhf));
    Case<R> c(p, numbers);
    const auto kind = p.gradient.kind;
    const auto start = seam::overlap_gap<R>(p.reduction, kind);
    const auto run = [&](const seam::BlockSource<R>& source) {
        const auto& w = c.weights;
        const seam::Determinant<R> determinant{
            p.molecule, w.density, w.densities, w.fock, w.reduction, kind, R(0), nullptr, false};
        const auto weights = w.view();
        return seam::contract<R>(determinant, source, start, &weights);
    };
    const R infinity = scalar_traits<R>::largest() * R(2), nan = infinity - infinity;
    const auto kernels = seam::kernels<R>(p.molecule, p.set, kind);
    (void)run(kernels);
    // Both parts use the block; the reference is refused first, with the text of M5.
    const auto broken = [&](auto&& change, std::string_view text) {
        seam::BlockSource<R> source = kernels;
        change(source);
        reject([&] { (void)run(source); }, text, numerical_failure);
    };
    broken(
        [&](auto& s) {
            s.one_electron = [&](Index i, Index j) {
                auto b = kernels.one_electron(i, j);
                if (i == 3 && j == 1)
                    b.kinetic_energy[4] = nan;
                return b;
            };
        },
        "The one-electron term of the gradient is not finite");
    broken(
        [&](auto& s) {
            s.repulsion = [&](Index i, Index j, Index k, Index l) {
                auto b = kernels.repulsion(i, j, k, l);
                if (i == 3 && j == 1 && k == 2 && l == 2)
                    b[11] = nan;
                return b;
            };
        },
        "The two-electron term of the gradient is not finite");
    c.weights.relaxed[0](0, 0) = nan;
    broken(
        [&](auto& s) {
            s.repulsion = [&](Index i, Index j, Index k, Index l) -> std::vector<R> {
                if (i == 3 && j == 3 && k == 3 && l == 3)
                    numerical_range();
                return kernels.repulsion(i, j, k, l);
            };
        },
        "a kernel out of its range");
    c.weights.relaxed[0](0, 0) = R(0);

    // One function on each of two nuclei, and blocks that are one or zero.
    const R most = scalar_traits<R>::largest(), large = most / R(4) * R(3);
    Weights<R> w({1, 1}, 0, numbers);
    for (Matrix<R>* m : {&w.densities.alpha, &w.densities.beta, &w.density, &w.fock.alpha,
                         &w.fock.beta, &w.relaxed[0], &w.relaxed[1], &w.omega})
        *m = Matrix<R>(2, 2);
    std::ranges::fill(w.averaged, R(0));
    io::SystemInput<R> input;
    for (const int x : {-1, 1}) {
        io::Atom<R> atom;
        atom.element = "H";
        atom.position = {R(x), R(0), R(0)}; // no torque of forces along the line
        input.geometry.atoms.push_back(atom);
    }
    const auto hydrogen = system::make_molecule(input);
    // d/dx of the kinetic energy and of the overlap for the first place, d/dy for the second.
    std::array<R, 2> kinetic{R(0), R(0)}, second{R(0), R(0)};
    seam::BlockSource<R> source;
    source.sizes = {1, 1};
    source.nuclei = {0, 1};
    source.one_electron = [&](Index i, Index j) {
        integrals::OneElectronDerivativeBlock<R> b{std::vector<R>(6), std::vector<R>(6),
                                                   std::vector<R>(6)};
        if (i == j) {
            b.kinetic_energy[0] = kinetic[at(i)];
            b.overlap[0] = second[at(i)];
        }
        return b;
    };
    source.attraction_center = [](Index, Index, Index) { return std::vector<R>(3); };
    source.repulsion = [](Index, Index, Index, Index) { return std::vector<R>(12); };
    const symmetry::PointGroup<R> line = symmetry::detect(hydrogen);
    const symmetry::PointGroup<R>* group = nullptr;
    const auto sums = [&] {
        const seam::Determinant<R> determinant{
            hydrogen, w.density, w.densities, w.fock, w.reduction, kind, R(0), group, true};
        const auto weights = w.view();
        return seam::contract<R>(determinant, source, seam::overlap_gap<R>(w.reduction, kind),
                                 &weights);
    };
    w.reduction.spectrum(0) = w.reduction.spectrum(1) = R(1);
    // Two terms of three quarters of the largest number.
    w.relaxed[0](0, 0) = large;
    w.omega(0, 0) = -large;
    kinetic[0] = second[0] = R(1);
    reject([&] { (void)sums(); }, "The MP2 total term of the gradient is not finite",
           numerical_failure);
    // One term on each nucleus in the same direction.
    w.omega(0, 0) = R(0);
    w.relaxed[0](1, 1) = large;
    kinetic[1] = R(1);
    reject([&] { (void)sums(); }, "The MP2 net force or torque of the gradient is not finite",
           numerical_failure);
    // The same with a reference that breaks the symmetry of the molecule: the sum is first.
    group = &line;
    w.density(0, 0) = w.densities.alpha(0, 0) = R(1) / R(8);
    reject([&] { (void)sums(); }, "The MP2 net force or torque of the gradient is not finite",
           numerical_failure);
    // Of two defects that of the reference, 1/8, comes before that of the total, 1/4.
    w.relaxed[0](0, 0) = R(1) / R(8);
    w.relaxed[0](1, 1) = R(0);
    reject([&] { (void)sums(); }, "symmetry defect " + format_decimal(R(R(1) / R(8))) + " hartree",
           numerical_failure);
    w.density(0, 0) = w.densities.alpha(0, 0) = R(0);
    reject([&] { (void)sums(); }, "The gradient symmetry defect", numerical_failure);
    group = nullptr;
    w.relaxed[0](0, 0) = w.relaxed[0](1, 1) = large;
    kinetic[1] = R(-1);
    const auto got = sums();
    check(got.one_electron(0, 0) >= large / R(2) && got.diagnostics.net_force[0] == R(0),
          "large terms whose sums stay in the range");
    // Finite matrices whose product in the separable weight leaves the range.
    kinetic = second = {R(0), R(0)};
    for (Matrix<R>* m : {&w.densities.alpha, &w.densities.beta})
        (*m)(0, 0) = R(4);
    w.density(0, 0) = R(8);
    source.repulsion = [](Index i, Index j, Index k, Index l) -> std::vector<R> {
        return std::vector<R>(12, R(i + j + k + l == 0 ? 1 : 0));
    };
    reject([&] { (void)sums(); },
           "The MP2 separable two-electron term of the gradient is not finite", numerical_failure);
}

// The residual of the response belongs to the gate of the total alone: a reference with a torque of
// its own, that of a random determinant, warns whatever the residual is.
template <RealScalar R> void reference_gate() {
    Numbers numbers;
    const Point<R> p(water());
    Case<R> c(p, numbers);
    const auto& w = c.weights;
    const auto kind = p.gradient.kind;
    const auto source = seam::kernels<R>(p.molecule, p.set, kind);
    const seam::Determinant<R> determinant{p.molecule, w.density, w.densities, w.fock, w.reduction,
                                           kind,       R(0),      nullptr,     false};
    const auto start = seam::overlap_gap<R>(w.reduction, kind);
    auto weights = w.view();
    const auto alone = seam::contract<R>(determinant, source, start, nullptr);
    weights.response_residual = R(1000);
    const auto got = seam::contract<R>(determinant, source, start, &weights);
    const auto warned = [](const std::vector<std::string>& texts) {
        return std::ranges::any_of(
            texts, [](const std::string& t) { return t.find("net torque") != std::string::npos; });
    };
    check(warned(alone.reference.warnings) && same(got.reference, alone.reference) &&
              !warned(got.warnings),
          "the residual of the response in the gate of the reference");
}

// The warning on dropped modes belongs to the total also if the reference has no such term.
template <RealScalar R> void complement_warning() {
    Numbers numbers;
    const Point<R> p(hydrogens(scf::Method::rhf));
    Case<R> c(p, numbers);
    auto& w = c.weights;
    for (Matrix<R>* m : {&w.densities.alpha, &w.densities.beta, &w.density})
        *m = Matrix<R>(w.k, w.k);
    const auto kind = p.gradient.kind;
    const seam::Determinant<R> determinant{p.molecule, w.density, w.densities, w.fock, w.reduction,
                                           kind,       R(0),      nullptr,     false};
    const auto weights = w.view();
    const auto got = seam::contract<R>(determinant, seam::kernels<R>(p.molecule, p.set, kind),
                                       seam::overlap_gap<R>(w.reduction, kind), &weights);
    const auto warned = [](const auto& x) {
        return std::ranges::any_of(x.warnings, [](const std::string& t) {
            return t.find("complement term (GRD-EQ-004) is nonzero: 1 overlap modes") !=
                   std::string::npos;
        });
    };
    check(warned(got) && !warned(got.reference), "the warning on dropped modes");
}

// The gate of the covariance: the total is refused, and a number that is not finite before it.
template <RealScalar R> void covariance() {
    Numbers numbers;
    Recipe recipe = water();
    recipe.positions = {{"0", "0", "0.125"}, {"0", "1.4375", "-0.875"}, {"0", "-1.4375", "-0.875"}};
    const Point<R> p(recipe, positions<R>(recipe), true);
    const auto hf = hf_gradient<R>(p.gradient); // covariant
    Case<R> c(p, numbers);
    const auto refused = [&](std::string_view text) {
        reject([&] { (void)correlated_gradient<R>(p.gradient, c.weights.view()); }, text,
               numerical_failure);
    };
    refused("The gradient symmetry defect");
    c.weights.omega(0, 0) = scalar_traits<R>::largest() * R(2);
    refused("The MP2 overlap term of the gradient is not finite");
    c.weights.omega(0, 0) = R(0);
    GradientProblem<R> reported{p.molecule,
                                p.set,
                                p.gradient.kind,
                                p.problem,
                                p.result,
                                p.gradient.method,
                                p.gradient.overlap_cutoff,
                                p.gradient.group,
                                false};
    const auto got = correlated_gradient<R>(reported, c.weights.view());
    check(got.diagnostics.symmetry_defect &&
              *got.diagnostics.symmetry_defect > got.diagnostics.symmetry_gate &&
              got.reference.diagnostics.symmetry_defect == hf.diagnostics.symmetry_defect,
          "the defect without enforcement");
    // The residual of the response enters the gate as often as the one constant says.
    CorrelationWeights<R> weights = c.weights.view();
    const R rounding = got.diagnostics.symmetry_gate, defect = *got.diagnostics.symmetry_defect;
    check(got.covariance_gate == covariance_gate<R>(rounding, weights.response_residual) &&
              covariance_gate<R>(R(3), R(7)) == R(38) && covariance_gate<R>(R(3), R(7), 2) == R(17),
          "the gate of the covariance");
    // The residual with which the gate is the defect, and the two that put it just above and just
    // below. Its rounding, by the four operations, is smaller than the distance.
    const R even = (defect - rounding) / R(5), step = R(16) * scalar_traits<R>::epsilon();
    for (const bool passes : {true, false}) {
        weights.response_residual = even * (R(1) + (passes ? step : R(-step)));
        const auto again = correlated_gradient<R>(reported, weights);
        const R gate = rounding + R(5) * weights.response_residual;
        check(again.diagnostics.symmetry_gate == rounding && again.covariance_gate == gate &&
                  *again.diagnostics.symmetry_defect == defect && (defect <= gate) == passes &&
                  math::abs(R(gate - defect)) <= R(2) * step * defect,
              "the residual in the gate of the covariance");
        if (passes)
            check(correlated_gradient<R>(p.gradient, weights).covariance_gate == gate,
                  "a defect just below the gate");
        else
            reject([&] { (void)correlated_gradient<R>(p.gradient, weights); },
                   "exceeds the gate " + format_decimal(gate), numerical_failure);
    }
    // The gate of the reference does not contain it: a random determinant, which is not covariant,
    // is refused whatever the residual is.
    weights.response_residual = R(1000);
    const auto source = seam::kernels<R>(p.molecule, p.set, p.gradient.kind);
    const auto start = seam::overlap_gap<R>(c.weights.reduction, p.gradient.kind);
    const auto contracted = [&](bool enforced) {
        const auto& w = c.weights;
        return seam::contract<R>({p.molecule, w.density, w.densities, w.fock, w.reduction,
                                  p.gradient.kind, R(0), p.gradient.group, enforced},
                                 source, start, &weights);
    };
    const auto random = contracted(false);
    const auto& reference = random.reference.diagnostics;
    check(*reference.symmetry_defect > reference.symmetry_gate &&
              *reference.symmetry_defect < random.covariance_gate &&
              *random.diagnostics.symmetry_defect < random.covariance_gate,
          "a reference that is not covariant");
    reject([&] { (void)contracted(true); },
           "exceeds the gate " + format_decimal(reference.symmetry_gate), numerical_failure);
}
} // namespace

// Usage: test_correlated_kernels cartesian|spherical|reference|inputs|limits TYPE
//        TYPE: binary (all of them), binary32, binary64, binary128, 256, 512
int main(int argc, char** argv) {
    try {
        check(argc == 3, "wrong arguments");
        const std::string_view type = argv[2];
        establish_numerical_context({.mpfr_precision_bits = type == "512" ? 512 : 256});
        const auto run = [&]<RealScalar R>(std::type_identity<R>) {
            const std::string_view mode = argv[1];
            if (mode == "cartesian" || mode == "spherical") {
                canonical<R>(mode == "cartesian" ? basis::FunctionKind::cartesian
                                                 : basis::FunctionKind::spherical);
            } else if (mode == "reference") {
                reference_part<R>();
            } else if (mode == "inputs") {
                inputs<R>();
                reference_gate<R>();
            } else {
                check(mode == "limits", "wrong arguments");
                refusals<R>();
                blocks<R>();
                complement_warning<R>();
                covariance<R>();
            }
        };
        if (type.starts_with("binary")) { // one of them, or all
            const auto wanted = [&](std::string_view name) {
                return type == "binary" || type == name;
            };
            if (wanted("binary32"))
                run(std::type_identity<Binary32>{});
            if (wanted("binary64"))
                run(std::type_identity<Binary64>{});
#if defined(MAHOQC_ENABLE_BINARY128)
            if (wanted("binary128"))
                run(std::type_identity<Binary128>{});
#endif
            return 0;
        }
#if defined(MAHOQC_ENABLE_MPFR)
        run(std::type_identity<MultiPrecision>{});
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
