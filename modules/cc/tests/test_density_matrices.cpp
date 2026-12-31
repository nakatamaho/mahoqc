// The density matrices of orders one and two of CCSD and CCSD(T):
// docs/verification/cc-gradients.md, "Part E". Element by element against the exact fixture, for
// CCSD, for the part of the triples and for CCSD(T) as a whole; the turn to the common orbitals of
// ROHF against a dense turn of four indices; the closed shell against the spin blocks; traces and
// energies of CCG-EQ-062 and 070 with the four different right sides; refusals.
#include "multiplier_definition.hpp"
#include "multiplier_fixture.hpp"
#include "triples_sums.hpp"

#include "mahoqc/cc/density_matrices.hpp"
#include "mahoqc/cc/gradient_checks.hpp"
#include "mahoqc/linalg/operations.hpp"

#include <type_traits>

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;
using linalg::Matrix;
using linalg::Tensor4;
using enum posthf::DensityKind;

constexpr Index no_limit = Index{1} << 40;

template <RealScalar R> std::string shown(const R& x) {
    std::ostringstream out;
    out.precision(2);
    out << math::convert<Real64>(x);
    return out.str();
}

// The largest share of its limit, 64 n e times a magnitude, that a difference needs.
template <RealScalar R> struct Shares {
    R unit;
    R most = R(0);
    Index weak = 0, all = 0; // elements that are not zero, and those of them whose limit is
                             // above a tenth of the element: there the wider types are evidence
    explicit Shares(Index functions)
        : unit(R(64) * math::from_integer<R>(functions) * scalar_traits<R>::epsilon()) {}
    void compare(const R& x, const R& wanted, Real64 magnitude, const std::string& what) {
        const R off = math::abs(R(x - wanted)), limit = unit * math::convert<R>(magnitude);
        check(off <= limit, what + ": " + shown(x) + " instead of " + shown(wanted) + ", off by " +
                                shown(off) + ", limit " + shown(limit));
        if (wanted != R(0)) {
            ++all;
            weak += limit > math::abs(wanted) / R(10);
        }
        if (limit > R(0)) {
            most = math::max(most, R(off / limit));
        }
    }
};

// Four spin orbitals of one spin list: number p of spin s is p + n s.
struct Four4 {
    Index p, q, r, s;
};
// action for p < q and r < s of 2 n spin orbitals, the pairs of indices that a matrix can have.
template <typename Action> void each_place(Index n, Action&& action) {
    for (Index s = 0; s < 2 * n; ++s) {
        for (Index r = 0; r < s; ++r) {
            for (Index q = 0; q < 2 * n; ++q) {
                for (Index p = 0; p < q; ++p) {
                    if ((p < n) + (q < n) == (r < n) + (s < n)) {
                        action(Four4{p, q, r, s});
                    }
                }
            }
        }
    }
}
template <RealScalar R> R element(const rdm::DensityMatrix<R>& m, const Four4& x) {
    return m.element(std::array{x.p, x.q}, std::array{x.r, x.s});
}

// The records KIND S T p q r s of an antisymmetric matrix; in an rhf case beta is alpha.
template <RealScalar R> class Records {
  public:
    Records(const GradientCase& c, const std::string& kind) : n_(c.spaces[0].n) {
        for (const auto& [s, u] : {std::array<std::size_t, 2>{0, 0}, {1, 1}, {0, 1}}) {
            const std::string from =
                c.closed_shell && s == u ? "alpha alpha" : name_of(s) + ' ' + name_of(u);
            const Index a = Index(s) * n_, b = Index(u) * n_;
            for (const auto& [k, x] : c.elements(kind + ' ' + from)) {
                const std::array<Index, 4> at{k[0] + a, k[1] + b, k[2] + a, k[3] + b};
                values_[at] = values_[{at[2], at[3], at[0], at[1]}] = parse_decimal<R>(x);
            }
        }
        check(!values_.empty(), c.name + ": no records " + kind);
    }
    R operator()(const Four4& x) const {
        const auto found = values_.find({x.p, x.q, x.r, x.s});
        return found == values_.end() ? R(0) : found->second;
    }

  private:
    Index n_;
    std::map<std::array<Index, 4>, R> values_;
};

// The matrix D of the records KIND1 M over all orbitals of both spins.
template <RealScalar R>
std::array<Matrix<R>, 2> corrections(const GradientCase& c, const std::string& kind) {
    std::array<Matrix<R>, 2> d{Matrix<R>(c.spaces[0].n, c.spaces[0].n),
                               Matrix<R>(c.spaces[0].n, c.spaces[0].n)};
    for (std::size_t s = 0; s < 2; ++s) {
        for (const auto& [k, x] : c.elements(kind + ' ' + name_of(c.closed_shell ? 0 : s))) {
            d[s](k[0], k[1]) = d[s](k[1], k[0]) = parse_decimal<R>(x);
        }
    }
    return d;
}

// n^n + D^n + n^D of CCG-EQ-061 for any places; with `determinant` false the products with D alone,
// and with `sizes` the magnitude of every term.
template <RealScalar R> struct Separable {
    std::array<Matrix<R>, 2> d;
    std::array<Index, 2> occupied;
    bool determinant, sizes;
    R operator()(const Four4& x) const {
        const Index n = d[0].rows();
        const auto filled = [&](Index p, Index r) -> R {
            const auto s = static_cast<std::size_t>(p / n);
            return R(p == r && p % n < occupied[s] ? 1 : 0);
        };
        const auto of = [&](Index p, Index r) -> R {
            const auto s = static_cast<std::size_t>(p / n);
            const R y = p / n == r / n ? d[s](p % n, r % n) : R(0);
            return sizes ? R(math::abs(y)) : y;
        };
        const auto wedge = [&](Index p, Index r, Index q, Index s) -> R {
            const R one = determinant ? R(filled(p, r) * filled(q, s)) : R(0);
            return one + of(p, r) * filled(q, s) + filled(p, r) * of(q, s);
        };
        const R direct = wedge(x.p, x.r, x.q, x.s), exchange = wedge(x.p, x.s, x.q, x.r);
        return sizes ? R(direct + exchange) : R(direct - exchange);
    }
};

// The elements of CCG-EQ-045 with all images from full weights over the active orbitals, for the
// magnitudes: every sign is plus.
struct TriplesSizes {
    const TriplesWeights<Real64>& w;
    const std::array<Case::Space, 2>& spaces;
    Real64 operator()(const Four4& x) const {
        const Index n = spaces[0].n;
        if (x.p / n == x.r / n && x.q / n == x.s / n) {
            const Real64 a = direct(x.p, x.q, x.r, x.s);
            return a > 0 ? a : direct(x.r, x.s, x.p, x.q);
        }
        const Real64 a = direct(x.p, x.q, x.s, x.r);
        return a > 0 ? a : direct(x.s, x.r, x.p, x.q);
    }

  private:
    Real64 direct(Index p, Index q, Index r, Index s) const {
        const Index n = spaces[0].n;
        const Spin a = spin_of(p / n), b = spin_of(q / n);
        const auto &one = spaces[a == beta], &two = spaces[b == beta];
        const auto [o1, v1] = one.active();
        const auto [o2, v2] = two.active();
        const Index i = p % n - one.occupied, j = q % n - two.occupied, k = r % n - one.occupied,
                    l = s % n - two.occupied;
        const auto hole = [](Index x, const Case::Space& of) -> Index {
            return x + of.occupied - of.frozen;
        };
        for (const auto& [x, of] :
             {std::pair{p, &one}, std::pair{q, &two}, std::pair{r, &one}, std::pair{s, &two}}) {
            if (x % n < of->frozen) {
                return 0;
            }
        }
        const auto at = [](std::span<const Real64> from, Index place) -> Real64 {
            return from.empty() ? 0 : from[static_cast<std::size_t>(place)];
        };
        const int kind = (i >= 0) * 8 + (j >= 0) * 4 + (k >= 0) * 2 + (l >= 0);
        const Index hi = hole(i, one), hj = hole(j, two), hk = hole(k, one), hl = hole(l, two);
        switch (kind) {
        case 14: // b c, d i
            return at(w.g(a, b), i + v1 * (k + v1 * (j + v2 * hl))) / 2;
        case 13: // c b, i d
            return at(w.g(b, a), j + v2 * (l + v2 * (i + v1 * hk))) / 2;
        case 4: // l a, j k
            return at(w.h(a, b), hi + o1 * (hk + o1 * (hl + o2 * j))) / 2;
        case 8: // a l, k j
            return at(w.h(b, a), hj + o2 * (hl + o2 * (hk + o1 * i))) / 2;
        case 3: // j k, b c
            return a == beta && b == alpha ? at(w.k(b, a), hj + o2 * (l + v2 * (hi + o1 * k)))
                                           : at(w.k(a, b), hi + o1 * (k + v1 * (hj + o2 * l)));
        default:
            return 0;
        }
    }
};

// A case as the reference of a gradient, with orthonormal functions.
template <RealScalar R> struct Setting {
    Problem<R> p;
    AoBackend<R> backend;
    GradientReference<R> reference;
    Matrix<R> none, overlap;
    scf::ScfProblem<R> problem;
    scf::Orthogonalization<R> reduction;
    R reference_energy;

    Setting(const GradientCase& c, scf::Method method, bool closed)
        : p(problem_of<R>(c)), backend(p.h.view(), p.eri()), none(c.functions, c.functions),
          overlap(c.functions, c.functions),
          problem{overlap,
                  p.h,
                  none,
                  p.eri(),
                  {c.functions, c.functions, c.functions, c.functions},
                  c.spaces[0].occupied,
                  c.spaces[1].occupied,
                  R(0)} {
        auto& space = reference.active.space;
        space = closed ? reduced(p.space(backend)) : p.space(backend);
        reference_energy = space.reference_energy;
        const Index k = c.functions, n = c.spaces[0].n;
        auto& full = reference.full;
        full.method = method;
        full.spin_summed = method == scf::Method::rhf;
        for (std::size_t s = 0; s < (full.spin_summed ? 1U : 2U); ++s) {
            posthf::SpinOrbitals<R> spin;
            spin.coefficients = p.orbitals.c[s].clone();
            spin.occupied = c.spaces[s].occupied;
            for (Index i = 0; i < spin.occupied; ++i) {
                (i < c.spaces[s].frozen ? spin.frozen : spin.active).push_back(i);
            }
            spin.fock = Matrix<R>(n, n);
            spin.energies = linalg::Vector<R>(n);
            for (const auto& [key, x] : c.elements("fock " + name_of(c.closed_shell ? 0 : s))) {
                spin.fock(key[0], key[1]) = spin.fock(key[1], key[0]) = parse_decimal<R>(x);
            }
            for (Index q = 0; q < n; ++q) {
                spin.energies(q) = spin.fock(q, q);
            }
            if (method == scf::Method::rohf) {
                spin.rotation = turned(n, spin.occupied, Index(s));
            }
            full.spins.push_back(std::move(spin));
        }
        if (method == scf::Method::rohf) {
            // C with C^alpha = C U^alpha. The spins of a model have orbitals of their own, so that
            // these are the common ones of alpha only; no energy is formed with them.
            full.common.coefficients = Matrix<R>(k, n);
            linalg::multiply(linalg::Transpose::none, linalg::Transpose::transpose, R(1),
                             full.spins[0].coefficients, full.spins[0].rotation, R(0),
                             full.common.coefficients);
        }
        for (Index mu = 0; mu < k; ++mu) {
            overlap(mu, mu) = R(1);
        }
        reduction.spectrum = linalg::Vector<R>(k);
        reduction.x = Matrix<R>(k, n);
        for (Index mu = 0; mu < k; ++mu) {
            reduction.spectrum(mu) = R(1);
            for (Index q = 0; q < n; ++q) {
                reduction.x(mu, q) = p.orbitals.c[0](mu, q);
            }
        }
    }
    Setting(const Setting&) = delete;
    Setting& operator=(const Setting&) = delete;

    // An orthogonal matrix inside the occupied and inside the virtual space: products of turns by
    // the angle of 3, 4, 5 in all planes.
    static Matrix<R> turned(Index n, Index occupied, Index seed) {
        Matrix<R> u(n, n);
        for (Index q = 0; q < n; ++q) {
            u(q, q) = R(1);
        }
        for (Index b = 0; b < n; ++b) {
            for (Index a = 0; a < b; ++a) {
                if ((a < occupied) != (b < occupied)) {
                    continue;
                }
                const bool more = (a + b + seed) % 2 == 0;
                const R c = R(more ? 3 : 4) / R(5), s = R(more ? 4 : 3) / R(5);
                for (Index p = 0; p < n; ++p) {
                    const R x = u(p, a), y = u(p, b);
                    u(p, a) = c * x - s * y;
                    u(p, b) = s * x + c * y;
                }
            }
        }
        return u;
    }
    CcDensityMatrices<R> matrices() const { return {reference, problem, reduction}; }
};

// One calculation from given amplitudes and multipliers: the parts that a run hands over.
template <RealScalar R> struct Calculated {
    const Setting<R>& of;
    const Amplitudes<R>&t, &lambda;
    ConnectedBlocks<R> blocks;
    std::optional<TriplesDerivative<R>> triples;
    CorrelatedDensities<R> densities;
    std::vector<Matrix<R>> of_triples; // D(T)

    Calculated(const Setting<R>& s, const Amplitudes<R>& t2, const Amplitudes<R>& l,
               bool with_triples)
        : of(s), t(t2), lambda(l) {
        const auto& space = s.reference.active.space;
        blocks = connected_blocks(space, t, l);
        if (with_triples) {
            triples.emplace(triples_derivative<R>(space, s.backend, t, WeightStorage::full,
                                                  no_limit, 0, R(pass_limit_factor)));
        }
        densities =
            over_all_orbitals(correlated_densities(space, s.backend, t, l, blocks,
                                                   triples ? &*triples : nullptr, no_limit, 0),
                              s.reference.full);
        if (triples) {
            of_triples = over_all_orbitals(triples->density, s.reference.full);
        } else {
            for (const auto& d : densities.correction) {
                of_triples.emplace_back(d.rows(), d.columns());
            }
        }
    }
    rdm::DensityMatrix<R> two(const CcDensityMatrices<R>& m, Index limit = no_limit) const {
        return m.density_two(m.rotate_density(densities.correction), t, lambda, blocks,
                             triples ? &triples->weights : nullptr, limit);
    }
};

// D plus a symmetric matrix without a trace that connects every pair of classes, frozen orbitals
// included: CCG-EQ-062 and 070 hold for any D.
template <RealScalar R> std::vector<Matrix<R>> relaxed_like(const std::vector<Matrix<R>>& d) {
    std::vector<Matrix<R>> out;
    for (std::size_t s = 0; s < d.size(); ++s) {
        out.push_back(d[s].clone());
        const Index n = d[s].rows();
        for (Index q = 0; q < n; ++q) {
            for (Index p = 0; p < n; ++p) {
                const Index x = std::min(p, q), y = std::max(p, q);
                out[s](p, q) +=
                    x == y ? R(static_cast<int>(2 * x - n + 1)) / R(64)
                           : R(static_cast<int>((3 * x + 5 * y + Index(s)) % 7) - 3) / R(32);
            }
        }
    }
    return out;
}

// The largest share of each kind of check, and that all of them pass.
template <RealScalar R> struct CheckShares {
    std::map<std::string, R, std::less<>> most;
    void add(const std::vector<posthf::DensityCheck<R>>& checks) {
        posthf::require_checks<R>(checks, "CC");
        for (const auto& c : checks) {
            R& x = most[std::string(c.check)];
            if (c.limit > R(0)) {
                x = math::max(x, R(c.value / c.limit));
            }
        }
    }
    void print(const std::string& what) const {
        std::cout << what << ", shares of the checks:";
        for (const auto& [name, x] : most) {
            std::cout << ' ' << name << ' ' << shown(x);
        }
        std::cout << '\n';
    }
};

// Traces and energies of both pairs, as in a run, and one check that must not pass: the traces of
// CCSD for CCSD(T).
template <RealScalar R>
void identities(const Calculated<R>& x, const R& correlation, CheckShares<R>& shares,
                const std::string& what) {
    const auto m = x.of.matrices();
    const auto relaxed_d = relaxed_like(x.densities.correction);
    GradientEnergies<R> energies;
    energies.correlation = correlation;
    energies.total = x.of.reference_energy + correlation;
    energies.t_sizes = sum_of_magnitudes(x.t);
    energies.lambda_sizes = sum_of_magnitudes(x.lambda);
    // <lambda, Omega> at these amplitudes, and the change of the energy with D.
    energies.amplitudes =
        residual_term(x.of.reference.active.space, x.of.backend, x.t, x.lambda).energy;
    energies.orbitals = m.fock_sum(relaxed_d).value - m.fock_sum(x.densities.correction).value;
    const FrameCorrections<R> frames{m.rotate_density(x.densities.correction),
                                     m.rotate_density(relaxed_d), m.rotate_density(x.of_triples)};
    auto density = x.two(m);
    for (const auto kind : {unrelaxed, relaxed}) {
        const auto& d = kind == relaxed ? relaxed_d : x.densities.correction;
        const auto one = m.check_one(kind, d, x.densities.theta, energies);
        shares.add(one);
        shares.add(m.check_occupations(kind, d, m.occupations(d)));
        if (kind == relaxed) {
            m.relax(density, frames.unrelaxed, frames.relaxed);
        }
        const auto limits = posthf::limits_of_order_one<R>(one, kind);
        const auto two = m.check_two(kind, density, frames, limits, energies);
        shares.add(two.checks);
        const auto [a, b] = density.electrons();
        const R n = math::from_integer<R>(a + b);
        // 2 sum of [D(T) + D - D(0)]_AA over the spins: this D has elements inside the spaces,
        // which that of a response equation has not.
        R particles(0);
        for (std::size_t s = 0; s < x.of_triples.size(); ++s) {
            for (Index p = x.of.reference.full.spins[s].occupied; p < x.of_triples[s].rows(); ++p) {
                particles +=
                    R(2) * (x.of_triples[s](p, p) + d[s](p, p) - x.densities.correction[s](p, p));
            }
        }
        const R off = math::abs(R(two.whole_trace - n * (n - R(1)) - particles));
        check(off <= Shares<R>(density.orbitals()).unit * n * n,
              what + ": whole trace " + shown(two.whole_trace) + ", off by " + shown(off));
        if (scalar_traits<R>::precision() < 53) {
            continue;
        }
        // Without its last term CCG-EQ-070 is wrong for every pair but the unrelaxed one of CCSD.
        FrameCorrections<R> wrong{m.rotate_density(x.densities.correction),
                                  m.rotate_density(x.densities.correction),
                                  m.rotate_density(x.of_triples)};
        for (auto& t : wrong.triples.spins) {
            t = Matrix<R>(t.rows(), t.columns());
        }
        if (kind == relaxed) { // D in place of D(0), so that their difference is lost
            wrong.unrelaxed = m.rotate_density(relaxed_d);
            wrong.relaxed = m.rotate_density(relaxed_d);
        }
        bool passed = true;
        for (const auto& c : m.check_two(kind, density, wrong, limits, energies).checks) {
            passed = passed && (c.check != "partial_trace" || c.passed());
        }
        const bool frozen = !x.of.reference.full.spins[0].frozen.empty();
        const bool state = kind == unrelaxed && !x.triples;
        check(passed == state || (kind == relaxed && !frozen && !x.triples),
              what + ": the last term of the partial traces is not seen");
    }
}

template <RealScalar R> std::vector<Matrix<R>> of_both(std::array<Matrix<R>, 2> d) {
    std::vector<Matrix<R>> out;
    out.push_back(std::move(d[0]));
    out.push_back(std::move(d[1]));
    return out;
}

template <RealScalar R>
void order_one(const GradientCase& c, const Calculated<R>& x, const std::string& model,
               const SpinOrbitalMultipliers& scale, const TriplesBlocks<Real64>* triples,
               Shares<R>& shares) {
    const auto m = x.of.matrices();
    const auto density = m.density_one(x.densities.correction);
    const Index n = c.spaces[0].n;
    for (std::size_t s = 0; s < 2; ++s) {
        const GradientCase::Elements& records =
            c.elements("matrix1 " + model + ' ' + name_of(c.closed_shell ? 0 : s));
        for (Index q = 0; q < n; ++q) {
            for (Index p = 0; p <= q; ++p) {
                const std::array<Index, 1> up{p + n * Index(s)}, down{q + n * Index(s)};
                const auto found = records.find({p, q});
                const R wanted = found == records.end() ? R(0) : parse_decimal<R>(found->second);
                const Index core = c.spaces[s].frozen;
                const Real64 size =
                    (p == q && p < c.spaces[s].occupied ? 1 : 0) +
                    scale.correction(scale.place(s, p), scale.place(s, q)) +
                    (triples != nullptr && p >= core ? triples->density[s](p - core, q - core) : 0);
                shares.compare(density.element(up, down), wanted, size, c.name + ": order one");
            }
        }
    }
}

// The matrix of ROHF is that over the orbitals of each spin with four indices turned.
template <RealScalar R>
void common_orbitals(const GradientCase& c, const rdm::DensityMatrix<R>& own,
                     const Amplitudes<R>& t, const Amplitudes<R>& lambda, bool triples,
                     const std::function<Real64(const Four4&)>& size, Shares<R>& shares) {
    const Setting<R> open(c, scf::Method::rohf, false);
    const Calculated<R> x(open, t, lambda, triples);
    const auto density = x.two(open.matrices());
    const Index n = c.spaces[0].n;
    for (const auto& [s, u] : {std::array<std::size_t, 2>{0, 0}, {1, 1}, {0, 1}}) {
        const Matrix<R>&a = open.reference.full.spins[s].rotation,
              &b = open.reference.full.spins[u].rotation;
        Tensor4<R> now(n, n, n, n);
        Tensor4<Real64> sizes(n, n, n, n);
        const Index first = Index(s) * n, second = Index(u) * n;
        for (Index k = 0; k < now.size(); ++k) {
            Four4 at{k % n + first, k / n % n + second, k / (n * n) % n + first,
                     k / (n * n * n) + second};
            now.data()[k] = element(own, at);
            if (at.p != at.q && at.r != at.s) {
                if (at.p > at.q) {
                    std::swap(at.p, at.q);
                }
                if (at.r > at.s) {
                    std::swap(at.r, at.s);
                }
                sizes.data()[k] = size(at);
            }
        }
        for (const Matrix<R>* const by : {&a, &b, &a, &b}) { // the first index goes last
            Tensor4<R> next(n, n, n, n);
            Tensor4<Real64> next_sizes(n, n, n, n);
            const Index rest = n * n * n;
            for (Index p = 0; p < n; ++p) {
                for (Index q = 0; q < n; ++q) {
                    const Real64 f = math::abs(math::convert<Real64>((*by)(p, q)));
                    for (Index k = 0; k < rest; ++k) {
                        next.data()[k + rest * p] += (*by)(p, q) * now.data()[q + n * k];
                        next_sizes.data()[k + rest * p] += f * sizes.data()[q + n * k];
                    }
                }
            }
            now = std::move(next);
            sizes = std::move(next_sizes);
        }
        for (Index k = 0; k < now.size(); ++k) {
            const Four4 at{k % n + first, k / n % n + second, k / (n * n) % n + first,
                           k / (n * n * n) + second};
            shares.compare(element(density, at), now.data()[k], sizes.data()[k],
                           c.name + ": common orbitals");
        }
    }
}

template <RealScalar R> void fixture(const std::vector<GradientCase>& cases) {
    CheckShares<R> checks;
    for (const GradientCase& c : cases) {
        const Setting<R> own(c, scf::Method::uhf, false);
        const std::array<Index, 2> occupied{c.spaces[0].occupied, c.spaces[1].occupied};
        const Index n = c.spaces[0].n;
        check(n == c.spaces[1].n, c.name + ": numbers of orbitals");
        const Magnitudes<R> of_triples(own.reference.active.space, own.p.eri(), own.p.t);
        const TriplesSizes triples_size{of_triples.blocks.weights, c.spaces};
        const R ccsd_energy = parse_decimal<R>(c.elements("energy ccsd").at({})),
                triples_energy = parse_decimal<R>(c.elements("energy triples").at({}));
        for (const bool triples : {false, true}) {
            const std::string model = triples ? "ccsd(t)" : "ccsd", what = c.name + ' ' + model;
            const Amplitudes<R> lambda =
                amplitudes_of<R>(c, "lambda1 " + model, "lambda2 " + model);
            const SpinOrbitalMultipliers scale(own.p, lambda, true);
            Shares<R> one(c.functions), two(c.functions), turned(c.functions), closed(c.functions);
            const Calculated<R> x(own, own.p.t, lambda, triples);
            order_one(c, x, model, scale, triples ? &of_triples.blocks : nullptr, one);
            const R correlation = triples ? R(ccsd_energy + triples_energy) : ccsd_energy;
            identities(x, correlation, checks, what);
            // The sizes of the terms: Gamma_c of CCSD, the products with D(0), and the triples.
            std::array<Matrix<Real64>, 2> d_sizes{Matrix<Real64>(n, n), Matrix<Real64>(n, n)};
            for (std::size_t s = 0; s < 2; ++s) {
                const Index core = c.spaces[s].frozen;
                for (Index q = 0; q < n; ++q) {
                    for (Index p = 0; p < n; ++p) {
                        d_sizes[s](p, q) = scale.correction(scale.place(s, p), scale.place(s, q)) +
                                           (triples && p >= core && q >= core
                                                ? of_triples.blocks.density[s](p - core, q - core)
                                                : 0);
                    }
                }
            }
            const Separable<Real64> products{std::move(d_sizes), occupied, true, true};
            const auto place = [&](Index p) -> Index {
                return scale.place(static_cast<std::size_t>(p / n), p % n);
            };
            const std::function<Real64(const Four4&)> size = [&](const Four4& at) -> Real64 {
                return products(at) +
                       scale.connected(place(at.p), place(at.q), place(at.r), place(at.s)) +
                       (triples ? triples_size(at) : 0);
            };
            const auto density = x.two(own.matrices());
            if (!triples) {
                const Records<R> connected(c, "connected ccsd");
                const Separable<R> wanted{corrections<R>(c, "correction ccsd"), occupied, true,
                                          false};
                each_place(n, [&](const Four4& at) {
                    two.compare(element(density, at), connected(at) + wanted(at), size(at),
                                what + ": order two");
                });
            } else {
                // With and without the triples at the same multipliers.
                const Calculated<R> without(own, own.p.t, lambda, false);
                const auto less = without.two(own.matrices());
                const Records<R> connected(c, "connected triples");
                const Separable<R> wanted{corrections<R>(c, "correction triples"), occupied, false,
                                          false};
                Index seen = 0;
                each_place(n, [&](const Four4& at) {
                    two.compare(R(element(density, at) - element(less, at)),
                                connected(at) + wanted(at), size(at), what + ": the triples");
                    seen += connected(at) != R(0);
                });
                check(seen > 0, what + ": no element of the triples");
                if (c.name == "rohf-core") {
                    const Records<R> whole(c, "matrix2 ccsd(t)");
                    each_place(n, [&](const Four4& at) {
                        two.compare(element(density, at), whole(at), size(at),
                                    what + ": the whole matrix");
                    });
                }
            }
            if (c.name == "rohf-core") {
                common_orbitals<R>(c, density, own.p.t, lambda, triples, size, turned);
            }
            if (c.closed_shell) {
                // RHF with the equations of the closed shell and in spin blocks.
                const auto t1 = reduced(own.p.t), l1 = reduced(lambda);
                for (const bool form : {true, false}) {
                    const Setting<R> pairs(c, scf::Method::rhf, form);
                    const Calculated<R> y(pairs, form ? t1 : own.p.t, form ? l1 : lambda, triples);
                    order_one(c, y, model, scale, triples ? &of_triples.blocks : nullptr, one);
                    identities(y, correlation, checks, what + (form ? ", closed shell" : ", RHF"));
                    const auto found = y.two(pairs.matrices());
                    each_place(n, [&](const Four4& at) {
                        closed.compare(element(found, at), element(density, at), 2 * size(at),
                                       what + ": forms of the closed shell");
                    });
                }
            }
            std::cout << scalar_traits<R>::name << ' ' << what << ": order one " << shown(one.most)
                      << ", order two " << shown(two.most) << ", common orbitals "
                      << shown(turned.most) << ", closed shell " << shown(closed.most)
                      << " of the limit; weak limits " << one.weak << " of " << one.all << ", "
                      << two.weak << " of " << two.all << '\n';
        }
    }
    checks.print(std::string(scalar_traits<R>::name));
}

// Four holes and five particles with arbitrary t and lambda: all kinds of triples of the closed
// shell against the spin blocks, and the definition over spin orbitals for CCSD.
void larger_model() {
    using R = Real64;
    auto p = closed_problem<R>(9, {4, 5}, 0, 71);
    for (Index k = 0; k < p.w.size(); ++k) {
        p.w.data()[k] /= R(3);
    }
    const AoBackend<R> backend(p.h.view(), p.eri());
    auto space = p.space(backend);
    for (auto& c : space.spins) { // levels for the triples; the integers give none
        for (Index q = 0; q < c.energies.size(); ++q) {
            c.energies(q) = R(q < 4 ? q - 5 : q - 2);
        }
    }
    const auto l = random_closed<R>({4, 5}, 72);
    const auto t = reduced(p.t), both = expanded(l);
    const SpinOrbitalMultipliers scale(p, both, true), definition(p, both, false);
    const Magnitudes<R> of_triples(space, p.eri(), p.t);
    const std::array<Case::Space, 2> spaces{Case::Space{9, 4, 0}, Case::Space{9, 4, 0}};
    const TriplesSizes triples_size{of_triples.blocks.weights, spaces};

    GradientReference<R> closed, blocks;
    for (auto* const r : {&closed, &blocks}) {
        r->full.method = scf::Method::rhf;
        r->full.spin_summed = true;
        posthf::SpinOrbitals<R> spin;
        spin.coefficients = p.orbitals.c[0].clone();
        spin.occupied = 4;
        spin.active = {0, 1, 2, 3};
        spin.energies = linalg::Vector<R>(9);
        spin.fock = Matrix<R>(9, 9);
        for (Index q = 0; q < 9; ++q) {
            spin.energies(q) = space.spins[0].energies(q);
        }
        r->full.spins.push_back(std::move(spin));
    }
    closed.active.space = reduced(space);
    blocks.active.space = std::move(space);
    Matrix<R> unit(9, 9);
    const Matrix<R> none(9, 9);
    scf::Orthogonalization<R> reduction;
    reduction.spectrum = linalg::Vector<R>(9);
    for (Index q = 0; q < 9; ++q) {
        unit(q, q) = reduction.spectrum(q) = R(1);
    }
    reduction.x = unit.clone();
    const scf::ScfProblem<R> problem{unit, p.h, none, p.eri(), {9, 9, 9, 9}, 4, 4, R(0)};
    Shares<R> forms(9), direct(9);
    for (const bool triples : {false, true}) {
        const auto of = [&](const GradientReference<R>& r, const Amplitudes<R>& at,
                            const Amplitudes<R>& multipliers) {
            const CcDensityMatrices<R> m(r, problem, reduction);
            std::optional<TriplesDerivative<R>> x;
            if (triples) {
                x.emplace(triples_derivative<R>(r.active.space, backend, at, WeightStorage::full,
                                                no_limit, 0, pass_limit_factor));
            }
            posthf::FrameDensities<R> zero; // the connected part alone, beside the determinant
            zero.spins.emplace_back(9, 9);
            return m.density_two(zero, at, multipliers,
                                 connected_blocks(r.active.space, at, multipliers),
                                 x ? &x->weights : nullptr, no_limit);
        };
        const auto a = of(closed, t, l), b = of(blocks, p.t, both);
        const auto place = [&](Index q) -> Index {
            return scale.place(static_cast<std::size_t>(q / 9), q % 9);
        };
        each_place(9, [&](const Four4& at) {
            const Index i = place(at.p), j = place(at.q), k = place(at.r), h = place(at.s);
            const Real64 size = 1 + scale.connected(i, j, k, h) + (triples ? triples_size(at) : 0);
            forms.compare(element(a, at), element(b, at), 2 * size, "larger model: forms");
            if (!triples) {
                const bool filled = at.p % 9 < 4 && at.q % 9 < 4 && at.p == at.r && at.q == at.s;
                direct.compare(element(b, at), definition.connected(i, j, k, h) + (filled ? 1 : 0),
                               size, "larger model: definition");
            }
        });
    }
    std::cout << "4 holes, 5 particles: both forms " << shown(forms.most) << ", definition "
              << shown(direct.most) << " of the limit\n";
}

// What density_two() accepts and what it refuses; the limit changes no number.
void refusals(const std::vector<GradientCase>& cases) {
    using R = Real64;
    const auto found = std::ranges::find(cases, "rohf-core", &GradientCase::name);
    const Setting<R> own(*found, scf::Method::uhf, false);
    const Amplitudes<R> lambda = amplitudes_of<R>(*found, "lambda1 ccsd(t)", "lambda2 ccsd(t)");
    const Calculated<R> x(own, own.p.t, lambda, true);
    const auto m = own.matrices();
    const auto d = m.rotate_density(x.densities.correction);
    const auto fill = [&](const TriplesWeights<R>* weights, Index limit = no_limit) {
        return m.density_two(d, own.p.t, lambda, x.blocks, weights, limit);
    };
    const auto& space = own.reference.active.space;
    const auto averaged = triples_derivative<R>(
        space, own.backend, own.p.t, WeightStorage::averaged, no_limit, 0, pass_limit_factor);
    refuses([&] { fill(&averaged.weights); }, "averaged weights");
    const TriplesWeights<R> none;
    refuses([&] { fill(&none); }, "no weights for a space with triples");
    const auto [a, b] = std::pair{own.p.t.counts(alpha), own.p.t.counts(beta)};
    const TriplesWeights<R> mixed(WeightStorage::full, true, a, a);
    refuses([&] { fill(&mixed); }, "are mixed");
    refuses([&] { m.density_two(d, own.p.t, lambda, {}, &x.triples->weights, no_limit); },
            "shape of the connected blocks");
    refuses([&] { m.density_two({}, own.p.t, lambda, x.blocks, &x.triples->weights, no_limit); },
            "Inconsistent arguments");
    const auto other = Setting<R>(cases.front(), scf::Method::uhf, false).p.t.counts(alpha);
    if (other.occupied != a.occupied || other.virtuals != a.virtuals) {
        const Setting<R> foreign(cases.front(), scf::Method::uhf, false);
        refuses(
            [&] {
                foreign.matrices().density_two(d, own.p.t, lambda, x.blocks, nullptr, no_limit);
            },
            "");
    }
    // The least limit, from the text of the refusal.
    std::string message;
    try {
        fill(&x.triples->weights, 0);
    } catch (const Error& e) {
        check(e.kind() == ErrorKind::invalid_input && e.location() == "cc.memory_mib",
              "order two: kind of the refusal");
        message = e.what();
    }
    const std::string begin = "CC order-two phase needs ";
    check(message.starts_with(begin), "order two: " + message);
    const Index least = std::stoll(message.substr(begin.size()));
    fails([&] { fill(&x.triples->weights, least - 1); }, ErrorKind::invalid_input,
          "the limit is " + std::to_string(least - 1));
    const auto one = fill(&x.triples->weights, least), two = fill(&x.triples->weights);
    for (Index k = 0; k < one.values().size(); ++k) {
        check(one.values()(k) == two.values()(k), "order two: the limit changes a number");
    }
}
} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        check(argc == 3 || argc == 4, "usage: test_cc_density_matrices FIXTURE "
                                      "binary32|binary64|binary128|mpfr [CASE]");
        auto cases = read_gradient_fixture(argv[1]);
        if (argc == 4) { // one of the cases, for the time with sanitizers
            std::erase_if(cases, [&](const GradientCase& c) { return c.name != argv[3]; });
            check(!cases.empty(), "unknown case");
        }
        const std::string_view type = argv[2];
        if (type == "binary32") {
            fixture<std::type_identity_t<Binary32>>(cases);
        } else if (type == "binary64") {
            fixture<Real64>(cases);
            larger_model();
            refusals(cases);
#if defined(MAHOQC_ENABLE_BINARY128)
        } else if (type == "binary128") {
            fixture<std::type_identity_t<Binary128>>(cases);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        } else if (type == "mpfr") {
            fixture<std::type_identity_t<MultiPrecision>>(cases);
#endif
        } else {
            check(false, "unknown type");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
