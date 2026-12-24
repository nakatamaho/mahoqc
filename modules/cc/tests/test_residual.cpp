// The spin-block residual and energy: against the exact fixture, against the
// definition over a single list of spin orbitals, and between the two backends.
// See docs/verification/cc.md, "Part B, first step".
#include "problem.hpp"

#include "mahoqc/cc/ao_backend.hpp"
#include "mahoqc/cc/residual.hpp"

#include <algorithm>

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;
using linalg::Matrix;

constexpr std::array<std::pair<Spin, Spin>, 3> held{{{alpha, alpha}, {beta, beta}, {alpha, beta}}};

void fails(const std::function<void()>& action, ErrorKind kind, std::string_view message) {
    try {
        action();
    } catch (const Error& error) {
        check(error.kind() == kind &&
                  std::string_view(error.what()).find(message) != std::string_view::npos,
              std::string("another error: ") + error.what());
        return;
    }
    throw std::runtime_error("no error: " + std::string(message));
}

// action(a, b, i, j) for every element.
template <typename Scalar, typename Action>
void for_all(const linalg::Tensor4<Scalar>& t, Action&& action) {
    for (Index j = 0; j < t.dimension(3); ++j) {
        for (Index i = 0; i < t.dimension(2); ++i) {
            for (Index b = 0; b < t.dimension(1); ++b) {
                for (Index a = 0; a < t.dimension(0); ++a) {
                    action(a, b, i, j);
                }
            }
        }
    }
}

// The equal-spin blocks change sign with either pair, zeros on the diagonals.
template <typename Scalar>
void antisymmetric(const Amplitudes<Scalar>& r, const std::string& what) {
    for (const Spin s : {alpha, beta}) {
        const auto [o, v] = r.counts(s);
        const auto& d = r.doubles(s, s);
        for (Index j = 0; j < o; ++j) {
            for (Index i = 0; i < o; ++i) {
                for (Index b = 0; b < v; ++b) {
                    for (Index a = 0; a < v; ++a) {
                        check(d(a, b, i, j) == Scalar(-d(b, a, i, j)) &&
                                  d(a, b, i, j) == Scalar(-d(a, b, j, i)),
                              what + ": antisymmetry");
                    }
                }
            }
        }
    }
}

template <typename Scalar> void exact(const Problem<Scalar>& p, const std::string& what) {
    const int bits = needed_bits(p);
    check(bits <= scalar_traits<Scalar>::precision(),
          what + ": sums may round, " + std::to_string(bits) + " bits");
}

// The fixture is exact in every type. A model beside it may be too large for
// binary32 only, and is then left out with a line in the output.
template <typename Scalar> bool too_short(int bits, const std::string& what) {
    if (bits <= scalar_traits<Scalar>::precision()) {
        return false;
    }
    check(scalar_traits<Scalar>::precision() < 53, what + ": sums may round");
    std::cout << "not run in binary32, " << bits << " bits: " << what << '\n';
    return true;
}

// CC-EQ-007 to CC-EQ-010 against CC-EQ-011 to CC-EQ-017.
template <typename Scalar>
void definition(const Problem<Scalar>& p, const ReferenceSpace<Scalar>& space,
                const Residual<Scalar>& r, const std::string& what) {
    identical(r.omega, p.omega(), what + " (definition)");
    const Scalar total = p.definition().energy() + Scalar(p.nuclear);
    check(total == Scalar(Scalar(space.reference_energy) + r.energy.total()),
          what + ": CC-EQ-007 and CC-EQ-011");
}

// Every number of a case.
template <typename Scalar> void fixture(const Case& c) {
    const Problem<Scalar> p = problem_of<Scalar>(c);
    const std::string what = c.name;
    // What fits into the shortest type fits into all, and the definition need not
    // be repeated in every type.
    if (scalar_traits<Scalar>::precision() < 53) {
        exact(p, what);
    }
    const DenseBackend<Scalar> backend(p.h.view(), p.w);
    const auto space = p.space(backend);
    check(space.reference_energy == to<typename Problem<Scalar>::Real>(c.reference),
          what + ": reference energy");
    for (std::size_t s = 0; s < 2; ++s) {
        const auto& f = space.spins[s].fock;
        const Index core = c.spaces[s].frozen;
        for (Index q = 0; q < f.columns(); ++q) {
            for (Index r = 0; r < f.rows(); ++r) {
                const Case::Elements::const_iterator at =
                    c.fock.find({static_cast<Index>(s), core + r, core + q});
                check(f(r, q) == (at == c.fock.end() ? Scalar(0) : to<Scalar>(at->second)),
                      what + ": f");
            }
        }
    }
    const auto r = residual(space, backend, p.t);
    // The record `energy` is E_CCSD, reference included.
    check(r.energy.total() == to<Scalar>(c.energy) - to<Scalar>(c.reference),
          what + ": correlation energy");
    identical(r.omega, amplitudes_of<Scalar>(c, c.omega1, c.omega2), what);
    if (scalar_traits<Scalar>::precision() == 53) {
        definition(p, space, r, what);
    }
}

// CC-EQ-118 for complex numbers: energy y x, omega conj(y) - y x^2.
template <typename Scalar> void ring_witness() {
    using Real = typename scalar_traits<Scalar>::real_type;
    const auto number = [](int re, int im) -> Scalar {
        if constexpr (scalar_traits<Scalar>::is_complex) {
            return Scalar(Real(re), Real(im));
        } else {
            return Scalar(re + 0 * im);
        }
    };
    for (const int k : {-2, 1, 3}) {
        const Scalar x = number(k, 2), y = number(5, k);
        for (const bool equal : {false, true}) {
            const std::array<Case::Space, 2> spaces =
                equal ? std::array<Case::Space, 2>{{{4, 2, 0}, {1, 0, 0}}}
                      : std::array<Case::Space, 2>{{{2, 1, 0}, {2, 1, 0}}};
            Case c;
            c.spaces = spaces;
            Problem<Scalar> p = problem_of<Scalar>(c);
            // Electron 1 between 0 and `up`, electron 2 between `down` and `out`.
            const Index up = equal ? 2 : 1, down = equal ? 1 : 2, out = 3;
            p.w(0, up, down, out) = p.w(down, out, 0, up) = y;
            p.w(up, 0, out, down) = p.w(out, down, up, 0) = conjugate<Scalar>(y);
            auto& t = p.t.doubles(alpha, equal ? alpha : beta);
            t(0, equal ? 1 : 0, 0, equal ? 1 : 0) = x;
            if (equal) {
                t(1, 0, 1, 0) = x;
                t(1, 0, 0, 1) = t(0, 1, 1, 0) = -x;
            }
            const DenseBackend<Scalar> backend(p.h.view(), p.w);
            const auto r = residual(p.space(backend), backend, p.t);
            const Scalar expected = conjugate<Scalar>(y) - y * x * x;
            check(r.energy.total() == Scalar(y * x), "ring witness: energy");
            check(r.omega.doubles(alpha, equal ? alpha : beta)(0, equal, 0, equal) == expected,
                  "ring witness: omega");
        }
    }
}

// Arbitrary integers with coefficients that are no unit vectors.
template <typename Scalar>
void arbitrary(Index n, std::array<OrbitalCounts, 2> active, std::array<Index, 2> frozen,
               std::uint32_t seed, const std::string& what, std::uint32_t thin = 1) {
    const auto p = integer_problem<Scalar>(n, active, frozen, seed, thin);
    if (too_short<Scalar>(needed_bits(p), what)) {
        return;
    }
    const DenseBackend<Scalar> backend(p.h.view(), p.w);
    const auto space = p.space(backend);
    const auto r = residual(space, backend, p.t);
    definition(p, space, r, what);
    antisymmetric(r.omega, what);
    if constexpr (!scalar_traits<Scalar>::is_complex) {
        const AoBackend<Scalar> ao(p.h.view(), p.eri());
        const auto from_ao = residual(p.space(ao), ao, p.t);
        identical(from_ao.omega, r.omega, what + ": AO backend");
        check(from_ao.energy.singles == r.energy.singles &&
                  from_ao.energy.same_spin == r.energy.same_spin &&
                  from_ao.energy.opposite_spin == r.energy.opposite_spin,
              what + ": energy of the AO backend");
    }
}

// Alpha and beta exchanged in every input.
template <typename Scalar> void exchanged_spins() {
    const auto p = integer_problem<Scalar>(4, {{{2, 1}, {1, 2}}}, {1, 0}, 71, 2);
    if (too_short<Scalar>(needed_bits(p), "exchanged spins")) {
        return;
    }
    const auto turn = [](const Amplitudes<Scalar>& t) {
        Amplitudes<Scalar> r(t.counts(beta), t.counts(alpha));
        for (const auto& [s, u] : {std::pair{alpha, beta}, std::pair{beta, alpha}}) {
            r.singles(s) = t.singles(u).clone();
            std::copy_n(t.doubles(u, u).data(), t.doubles(u, u).size(), r.doubles(s, s).data());
        }
        const auto& from = t.doubles(alpha, beta);
        for_all(from, [&](Index a, Index b, Index i, Index j) {
            r.doubles(alpha, beta)(b, a, j, i) = from(a, b, i, j);
        });
        return r;
    };
    const DenseBackend<Scalar> backend(p.h.view(), p.w);
    auto space = p.space(backend);
    const auto r = residual(space, backend, p.t);
    std::swap(space.spins[0], space.spins[1]);
    const auto q = residual(space, backend, turn(p.t));
    identical(q.omega, turn(r.omega), "exchanged spins");
    check(q.energy.total() == r.energy.total() && q.energy.same_spin == r.energy.same_spin,
          "exchanged spins: energy");
}

// Exact unitary matrices with elements that are multiples of one half.
template <typename Scalar> Matrix<Scalar> unitary(Index n) {
    using Real = typename scalar_traits<Scalar>::real_type;
    Matrix<Scalar> u(n, n);
    const Scalar half = Scalar(1) / Scalar(2);
    if (n == 4) { // a reflection
        for (Index i = 0; i < 4; ++i) {
            for (Index j = 0; j < 4; ++j) {
                u(i, j) = i == j ? half : Scalar(-half);
            }
        }
        return u;
    }
    check(n == 2, "unitary: size");
    if constexpr (scalar_traits<Scalar>::is_complex) {
        const Real h = Real(1) / Real(2);
        u(0, 0) = Scalar(h, h);
        u(1, 0) = Scalar(h, -h);
        u(0, 1) = Scalar(h, -h);
        u(1, 1) = Scalar(h, h);
    } else {
        u(0, 1) = Scalar(1);
        u(1, 0) = Scalar(-1);
    }
    return u;
}

// t' = U^dagger t V in every index, U over particles and V over holes.
template <typename Scalar> struct Rotation {
    std::array<Matrix<Scalar>, 2> hole, particle;

    Amplitudes<Scalar> operator()(const Amplitudes<Scalar>& t) const {
        Amplitudes<Scalar> r(t.counts(alpha), t.counts(beta));
        for (const Spin s : {alpha, beta}) {
            const std::size_t k = s == alpha ? 0 : 1;
            const auto& from = t.singles(s);
            for (Index i = 0; i < from.columns(); ++i) {
                for (Index a = 0; a < from.rows(); ++a) {
                    for (Index j = 0; j < from.columns(); ++j) {
                        for (Index b = 0; b < from.rows(); ++b) {
                            r.singles(s)(a, i) +=
                                conjugate<Scalar>(particle[k](b, a)) * from(b, j) * hole[k](j, i);
                        }
                    }
                }
            }
        }
        for (const auto& [s, u] : held) {
            const std::size_t k = s == alpha ? 0 : 1, l = u == alpha ? 0 : 1;
            const auto& from = t.doubles(s, u);
            for_all(from, [&, &to = r.doubles(s, u)](Index a, Index b, Index i, Index j) {
                for_all(from, [&](Index c, Index d, Index m, Index n) {
                    const Scalar left = conjugate<Scalar>(particle[k](c, a) * particle[l](d, b));
                    to(a, b, i, j) += left * from(c, d, m, n) * hole[k](m, i) * hole[l](n, j);
                });
            });
        }
        return r;
    }
};

template <typename Scalar> Matrix<Scalar> times(const Matrix<Scalar>& a, const Matrix<Scalar>& b) {
    Matrix<Scalar> c(a.rows(), b.columns());
    for (Index j = 0; j < b.columns(); ++j) {
        for (Index k = 0; k < b.rows(); ++k) {
            for (Index i = 0; i < a.rows(); ++i) {
                c(i, j) += a(i, k) * b(k, j);
            }
        }
    }
    return c;
}

// Rotations within the active occupied and the active virtual orbitals of each
// spin, a different one for each class: the residual is covariant, the energy
// invariant.
template <typename Scalar> void rotated() {
    const Index v = scalar_traits<Scalar>::is_complex ? 2 : 4;
    const Problem<Scalar> p = integer_problem<Scalar>(v + 3, {{{2, v}, {2, 2}}}, {1, 0}, 5, 6);
    Rotation<Scalar> turn{{unitary<Scalar>(2), unitary<Scalar>(2)},
                          {unitary<Scalar>(v), unitary<Scalar>(2)}};
    std::ranges::swap_ranges(std::span(&turn.hole[1](0, 0), 2), std::span(&turn.hole[1](0, 1), 2));
    // Bits of the data, and one per rotated index in either direction.
    if (too_short<Scalar>(needed_bits(p) + 16, "rotation")) {
        return;
    }
    const DenseBackend<Scalar> backend(p.h.view(), p.w);
    auto space = p.space(backend);
    const auto r = residual(space, backend, p.t);
    for (std::size_t s = 0; s < 2; ++s) {
        space.spins[s].occupied = times(space.spins[s].occupied, turn.hole[s]);
        space.spins[s].virtuals = times(space.spins[s].virtuals, turn.particle[s]);
    }
    const auto before = space.reference_energy;
    complete(space, p.h, backend, p.nuclear);
    check(space.reference_energy == before, "rotation: reference energy");
    const auto q = residual(space, backend, turn(p.t));
    identical(q.omega, turn(r.omega), "rotation");
    check(q.energy.singles == r.energy.singles && q.energy.same_spin == r.energy.same_spin &&
              q.energy.opposite_spin == r.energy.opposite_spin,
          "rotation: energy");
}

// Records the coefficients and tags of the requests on their way.
template <typename Scalar> class Watch final : public ContractionBackend<Scalar> {
  public:
    using View = linalg::ConstMatrixView<Scalar>;
    using Shapes = typename ContractionBackend<Scalar>::Shapes;
    explicit Watch(const ContractionBackend<Scalar>& inner)
        : ContractionBackend<Scalar>(inner.basis_size()), inner_(inner) {}

    // X and Y over occupied and virtual orbitals of each spin.
    struct Dressed {
        Matrix<Scalar> x_o, x_v, y_o, y_v;
    };
    mutable std::array<Dressed, 2> seen;
    mutable Index most_particles = 0;
    mutable Index blocks = 0; // requests so far
    Index damaged = 0;        // the first element of this one becomes infinite

  private:
    Index fock_elements() const override { return inner_.fock_workspace(); }
    void form_fock(View a, View b, linalg::MatrixView<Scalar> fa, linalg::MatrixView<Scalar> fb,
                   std::span<Scalar> work) const override {
        inner_.fock(a, b, fa, fb, work);
    }
    Index block_elements(const Shapes& k) const override { return inner_.block_workspace(k); }
    void form_block(Spin s, Spin u, const std::array<Coefficient<Scalar>, 4>& k,
                    std::span<Scalar> result, std::span<Scalar> work) const override {
        Index particles = 0;
        for (std::size_t i = 0; i < 4; ++i) {
            particles += k[i].tag == particle;
            auto& d = seen[(i < 2 ? s : u) == alpha ? 0 : 1];
            (i % 2 == 0 ? (k[i].tag == hole ? d.x_o : d.x_v) : (k[i].tag == hole ? d.y_o : d.y_v)) =
                copy<Scalar>(k[i].matrix);
        }
        most_particles = std::max(most_particles, particles);
        inner_.block(s, u, k[0], k[1], k[2], k[3], result, work);
        if (++blocks == damaged) {
            using Real = typename scalar_traits<Scalar>::real_type;
            result.front() = Scalar(math::adjacent(scalar_traits<Real>::largest(), true));
        }
    }
    Index ladder_elements(const LadderShape& s) const override {
        return inner_.pair_ladder_workspace(s);
    }
    void stream_ladder(const LadderRequest<Scalar>& request,
                       const std::function<void(const PairProjection<Scalar>&)>& consumer,
                       std::span<Scalar> work) const override {
        inner_.pair_ladder(request, consumer, work);
    }
    Index slice_elements(Index, Index, Index) const override { return 0; }
    void form_slice(Spin, Spin, View, View, View, View, std::span<Scalar>,
                    std::span<Scalar>) const override {
        throw std::runtime_error("the residual asked for a slice");
    }
    const ContractionBackend<Scalar>& inner_;
};

// X^dagger Y = 1 in an orthonormal basis, and the requests of one residual: one
// Fock matrix, 21 blocks with at most two particles, three ladders, each pair once.
template <typename Scalar> void requests() {
    auto p = integer_problem<Scalar>(4, {{{2, 2}, {2, 2}}}, {0, 0}, 31, 3);
    for (std::size_t s = 0; s < 2; ++s) {
        p.orbitals.c[s] = Matrix<Scalar>(4, 4);
        const auto u = unitary<Scalar>(2);
        for (Index i = 0; i < 2; ++i) {
            for (Index j = 0; j < 2; ++j) {
                p.orbitals.c[s](2 * i + Index(s), j) =
                    p.orbitals.c[s](2 * i + 1 - Index(s), 2 + j) = u(i, j);
            }
        }
    }
    const DenseBackend<Scalar> dense(p.h.view(), p.w);
    const Watch<Scalar> watch(dense);
    const auto space = p.space(dense);
    const auto before = dense.requests();
    const auto r = residual(space, watch, p.t);
    const auto& after = dense.requests();
    check(after.fock - before.fock == 1 && after.block == 21 && after.pair_ladder == 3 &&
              after.pairs == 1 + 1 + 4 && after.hole_slice == 0,
          "requests: counts");
    check(watch.most_particles == 2, "requests: particles in a block");
    antisymmetric(r.omega, "requests");
    for (const auto& d : watch.seen) {
        const auto x = joined(d.x_o, d.x_v), y = joined(d.y_o, d.y_v);
        for (Index i = 0; i < 4; ++i) {
            for (Index j = 0; j < 4; ++j) {
                Scalar sum(0);
                for (Index mu = 0; mu < 4; ++mu) {
                    sum += conjugate<Scalar>(x(mu, i)) * y(mu, j);
                }
                check(sum == Scalar(i == j ? 1 : 0), "X^dagger Y = 1");
            }
        }
        check(!equal<Scalar>(x.view(), y.view()), "X and Y are the same");
    }
}

template <typename Scalar> void refusals() {
    using Real = typename scalar_traits<Scalar>::real_type;
    auto p = integer_problem<Scalar>(4, {{{1, 2}, {1, 1}}}, {0, 0}, 3);
    const DenseBackend<Scalar> backend(p.h.view(), p.w);
    auto space = p.space(backend);
    const auto run = [&] { residual(space, backend, p.t); };
    const Real infinity = math::adjacent(scalar_traits<Real>::largest(), true);
    const auto nonfinite = [&](Scalar& x, std::string_view message) {
        for (const Scalar& bad : {Scalar(infinity), Scalar(infinity - infinity)}) {
            const Scalar old = std::exchange(x, bad);
            fails(run, ErrorKind::numerical_failure, message);
            x = old;
        }
    };
    nonfinite(p.t.singles(beta)(0, 0), "nonfinite amplitude");
    nonfinite(p.t.doubles(alpha, beta)(1, 0, 0, 0), "nonfinite amplitude");
    nonfinite(p.t.doubles(alpha, alpha)(1, 0, 0, 0), "nonfinite amplitude");
    nonfinite(p.h(0, 0), "nonfinite dressed Fock");
    p.t.singles(alpha)(0, 0) = Scalar(1);
    nonfinite(space.spins[0].fock(0, 1), "nonfinite correlation energy");
    { // Finite data, products beyond the range.
        const Scalar old =
            std::exchange(p.t.singles(alpha)(0, 0), Scalar(scalar_traits<Real>::largest()));
        fails(run, ErrorKind::numerical_failure, "nonfinite");
        p.t.singles(alpha)(0, 0) = old;
    }
    run();

    const std::string_view shape = "cc residual";
    const Amplitudes<Scalar> other({1, 2}, {1, 2});
    refuses([&] { residual(space, backend, other); }, "numbers of orbitals");
    if constexpr (!scalar_traits<Scalar>::is_complex) {
        const Amplitudes<Scalar> closed(OrbitalCounts{1, 2});
        refuses([&] { residual(space, backend, closed); }, "spin blocks");
    }
    // Blocks put in place of others: the counts of the object stay. All but one
    // have the right number of elements.
    const auto replaced = [&](auto& block, auto wrong, std::string_view message) {
        auto old = std::exchange(block, std::move(wrong));
        refuses(run, message);
        block = std::move(old);
    };
    using linalg::Tensor4;
    replaced(p.t.singles(alpha), Matrix<Scalar>(1, 2), "shape of the singles");
    replaced(p.t.singles(beta), Matrix<Scalar>(1, 2), "shape of the singles");
    replaced(p.t.doubles(alpha, alpha), Tensor4<Scalar>(4, 1, 1, 1), "shape of the doubles");
    replaced(p.t.doubles(alpha, alpha), Tensor4<Scalar>(1, 1, 2, 2), "shape of the doubles");
    replaced(p.t.doubles(beta, beta), Tensor4<Scalar>(1, 1, 1, 0), "shape of the doubles");
    replaced(p.t.doubles(alpha, beta), Tensor4<Scalar>(1, 2, 1, 1), "shape of the doubles");
    replaced(p.t.doubles(alpha, beta), Tensor4<Scalar>(1, 1, 1, 2), "shape of the doubles");
    run();
    for (Matrix<Scalar>* m :
         {&space.spins[1].fock, &space.spins[1].frozen_density, &space.spins[1].virtuals}) {
        Matrix<Scalar> old = std::exchange(*m, Matrix<Scalar>(3, m->columns()));
        refuses(run, shape);
        *m = std::move(old);
    }
    run();
}

// The singles energy is the sum of 1 and eight terms e / 4, which is 1 + 2e. A
// plain sum, and one with the correction of the wrong sign, give 1.
template <typename Scalar> void compensated() {
    using Real = typename scalar_traits<Scalar>::real_type;
    constexpr Index n = 10;
    const Matrix<Scalar> h(n, n);
    const linalg::Tensor4<Scalar> w(n, n, n, n);
    const DenseBackend<Scalar> backend(h.view(), w);
    ReferenceSpace<Scalar> space;
    for (auto& c : space.spins) {
        c.frozen_density = Matrix<Scalar>(n, n);
    }
    auto& c = space.spins[0];
    c.occupied = Matrix<Scalar>(n, 1);
    c.virtuals = Matrix<Scalar>(n, n - 1);
    c.fock = Matrix<Scalar>(n, n);
    space.spins[1].occupied = Matrix<Scalar>(n, 0);
    space.spins[1].virtuals = Matrix<Scalar>(n, 0);
    Amplitudes<Scalar> t({1, n - 1}, {0, 0});
    const Real e = scalar_traits<Real>::epsilon();
    Scalar unit(1);
    if constexpr (scalar_traits<Scalar>::is_complex) {
        unit = Scalar(Real(1), Real(1)); // the same sum in both parts
    }
    c.occupied(0, 0) = Scalar(1);
    for (Index a = 0; a + 1 < n; ++a) {
        c.virtuals(a + 1, a) = Scalar(1);
        c.fock(0, a + 1) = Scalar(a == 0 ? Real(1) : Real(e / Real(4)));
        t.singles(alpha)(a, 0) = unit;
    }
    const auto r = residual(space, backend, t);
    check(r.energy.singles == Scalar(unit * Scalar(Real(1) + Real(2) * e)),
          "compensated sum of the energy");
}

// Finite data with a finite energy whose residual is not, and an integral block
// that is not. The other intermediates have no test of their own.
template <typename Scalar> void nonfinite_results() {
    using Real = typename scalar_traits<Scalar>::real_type;
    Case c;
    c.spaces = {{{2, 1, 0}, {2, 1, 0}}};
    Problem<Scalar> p = problem_of<Scalar>(c); // no integrals
    p.h(1, 1) = p.h(3, 3) = Scalar(4);         // the virtual orbital of each spin
    p.t.doubles(alpha, beta)(0, 0, 0, 0) = Scalar(Real(scalar_traits<Real>::largest() / Real(2)));
    const DenseBackend<Scalar> backend(p.h.view(), p.w);
    const auto space = p.space(backend);
    fails([&] { residual(space, backend, p.t); }, ErrorKind::numerical_failure,
          "CCSD nonfinite residual");
    p.t.doubles(alpha, beta)(0, 0, 0, 0) = Scalar(1);
    check(residual(space, backend, p.t).energy.total() == Scalar(0), "nonfinite residual: energy");

    const auto q = integer_problem<Scalar>(4, {{{2, 2}, {1, 2}}}, {0, 0}, 8, 2);
    const DenseBackend<Scalar> dense(q.h.view(), q.w);
    const auto other = q.space(dense);
    for (Index at = 1; at <= 21; ++at) {
        Watch<Scalar> damaged(dense);
        damaged.damaged = at;
        fails([&] { residual(other, damaged, q.t); }, ErrorKind::numerical_failure,
              "CCSD nonfinite integral block");
        check(damaged.blocks == at, "nonfinite block: found at once");
    }
}

// Data that round: the equal-spin blocks are still exactly antisymmetric, and
// the same call gives the same bits.
template <typename Scalar> void rounded() {
    auto p = integer_problem<Scalar>(5, {{{3, 2}, {2, 3}}}, {0, 0}, 17);
    for (Index k = 0; k < p.w.size(); ++k) {
        p.w.data()[k] /= Scalar(3);
    }
    const DenseBackend<Scalar> backend(p.h.view(), p.w);
    const auto space = p.space(backend);
    const auto r = residual(space, backend, p.t), again = residual(space, backend, p.t);
    antisymmetric(r.omega, "rounded data");
    identical(r.omega, again.omega, "a second call");
}

// Every `parts`-th case of the type, from number `part` on.
template <typename Scalar>
void fixtures(const std::vector<Case>& cases, Index part = 0, Index parts = 1) {
    constexpr bool complex = scalar_traits<Scalar>::is_complex;
    Index all = 0, compared = 0;
    for (const Case& c : cases) {
        if (c.complex == complex && all++ % parts == part) {
            fixture<Scalar>(c);
            ++compared;
        }
    }
    const Index wanted = complex ? 5 : 22;
    check(all == wanted && compared == (wanted + parts - 1 - part) / parts,
          "fixture: number of cases");
}

template <typename Scalar> void models() {
    ring_witness<Scalar>();
    arbitrary<Scalar>(3, {{{1, 1}, {1, 1}}}, {0, 0}, 2, "small", 2);
    arbitrary<Scalar>(5, {{{2, 3}, {2, 1}}}, {0, 1}, 41, "arbitrary", 2);
    arbitrary<Scalar>(4, {{{2, 1}, {0, 3}}}, {0, 0}, 42, "no beta electrons");
    arbitrary<Scalar>(4, {{{0, 4}, {1, 2}}}, {0, 1}, 43, "no active alpha electrons");
    arbitrary<Scalar>(3, {{{3, 0}, {1, 2}}}, {0, 0}, 44, "no alpha virtual orbitals");
    arbitrary<Scalar>(3, {{{2, 0}, {1, 0}}}, {0, 1}, 45, "no virtual orbitals");
    arbitrary<Scalar>(3, {{{0, 3}, {0, 2}}}, {0, 0}, 46, "no electrons");
    arbitrary<Scalar>(3, {{{1, 2}, {0, 3}}}, {0, 0}, 47, "one electron");
    exchanged_spins<Scalar>();
    if (scalar_traits<Scalar>::precision() <= 113) { // slow with mpfr and exact anyway
        rotated<Scalar>();
    }
    requests<Scalar>();
    refusals<Scalar>();
    compensated<Scalar>();
    nonfinite_results<Scalar>();
    rounded<Scalar>();
}

template <typename Scalar> void run(const std::vector<Case>& cases) {
    fixtures<Scalar>(cases);
    models<Scalar>();
}

// The AO backend contracts 32 pairs at a time: 35 mixed pairs, with ten and 21
// equal-spin pairs, end with a batch of three.
void last_batch() {
    const auto p = integer_problem<Binary64>(8, {{{5, 1}, {7, 1}}}, {0, 0}, 9, 3);
    exact(p, "35 pairs");
    const AoBackend<Binary64> backend(p.h.view(), p.eri());
    const auto space = p.space(backend);
    definition(p, space, residual(space, backend, p.t), "35 pairs");
    const auto q = integer_problem<Binary64>(5, {{{3, 2}, {2, 2}}}, {0, 0}, 10, 3);
    exact(q, "three pairs");
    const AoBackend<Binary64> second(q.h.view(), q.eri());
    const auto other = q.space(second);
    definition(q, other, residual(other, second, q.t), "three pairs");
}
} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        check(
            argc == 3,
            "usage: test_cc_residual FIXTURE bits|types|mpfr-fixture-1|mpfr-fixture-2|mpfr-models");
        const auto cases = read_fixture(argv[1]);
        const std::string mode = argv[2];
        if (mode == "bits") { // the bound of every case, for the record
            for (const Case& c : cases) {
                std::cout << c.name << ' '
                          << (c.complex ? needed_bits(problem_of<ComplexBinary64>(c))
                                        : needed_bits(problem_of<Binary64>(c)))
                          << '\n';
            }
        } else if (mode == "types") {
            run<Binary32>(cases);
            run<Binary64>(cases);
            run<ComplexBinary32>(cases);
            run<ComplexBinary64>(cases);
            last_batch();
#if defined(MAHOQC_ENABLE_BINARY128)
            run<Binary128>(cases);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        } else if (mode == "mpfr-fixture-1" || mode == "mpfr-fixture-2") {
            fixtures<MultiPrecision>(cases, mode.back() == '1' ? 0 : 1, 2);
        } else if (mode == "mpfr-models") {
            models<MultiPrecision>();
#endif
        } else {
            check(false, "unknown mode " + mode);
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
