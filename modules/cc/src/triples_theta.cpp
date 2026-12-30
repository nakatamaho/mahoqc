// Theta(T) from the weights of the triples, CCG-EQ-053, by contractions with a free AO row.
#include "triples_gradient.hpp"

#include <type_traits>

namespace mahoqc::cc {
namespace detail {
namespace {

using namespace kernel;

template <RealScalar Real> class TriplesTheta {
  public:
    TriplesTheta(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                 const TriplesWeights<Real>& weights, Counter& counter)
        : space_(space), backend_(backend), weights_(weights), slice_(counter, slice_size()),
          work_(counter, workspace()) {}

    std::vector<linalg::Matrix<Real>> run() {
        const Index n = backend_.basis_size();
        for (std::size_t s = 0; s < (space_.closed_shell ? 1U : 2U); ++s) {
            const auto [o, v] = space_.spins[s].counts();
            theta_.emplace_back(n, o + v);
        }
        each([this](const Term& term) { add(term); });
        for (const auto& m : theta_) {
            finite(std::span(m.data(), static_cast<std::size_t>(m.rows() * m.columns())),
                   "Theta of the triples");
        }
        return std::move(theta_);
    }

  private:
    using Weight = std::function<Real(Index, Index, Index, Index)>;
    // The sum over q, r, s of w(p, q, r, s) (mu q|r s) for the free index p.
    struct Term {
        Spin sigma, tau;
        std::array<IndexClass, 4> classes;
        std::size_t outer;
        Weight weight;
    };

    Index size(Spin s, IndexClass c) const {
        const auto [o, v] = space_.spin(s).counts();
        return c == hole ? o : v;
    }
    Coefficient<Real> orbitals(Spin s, IndexClass c) const {
        const auto& x = space_.spin(s);
        return {c == hole ? x.occupied.view() : x.virtuals.view(), c};
    }
    std::array<Index, 4> sizes(const Term& t) const {
        return {size(t.sigma, t.classes[0]), size(t.sigma, t.classes[1]), size(t.tau, t.classes[2]),
                size(t.tau, t.classes[3])};
    }
    static bool three_particles(const Term& t) {
        return std::ranges::count(t.classes, particle) == 3;
    }

    // Elements in either storage; an averaged one stands for both orders.
    static Index packed(bool full, Index p, Index q, Index n) {
        return full ? p + n * q : TriplesWeights<Real>::pair(p, q, n);
    }
    Real element(std::span<const Real> x, Index p, Index q, Index n, Index r, Index s,
                 Index m) const {
        const bool full = weights_.storage() == WeightStorage::full;
        const Index layer = full ? n * n : n * (n + 1) / 2;
        return x[static_cast<std::size_t>(packed(full, p, q, n) + layer * (r + m * s))];
    }
    // G(b, d, c, i) and H(l, j, k, a).
    Real g(Spin s, Spin u, Index b, Index d, Index c, Index i) const {
        return element(weights_.g(s, u), b, d, size(s, particle), c, i, size(u, particle));
    }
    Real h(Spin s, Spin u, Index l, Index j, Index k, Index a) const {
        return element(weights_.h(s, u), l, j, size(s, hole), k, a, size(u, hole));
    }
    Real k(Spin s, Spin u, Index j, Index b, Index l, Index c) const {
        if (!space_.closed_shell && s == Spin::beta && u == Spin::alpha) {
            return k(u, s, l, c, j, b);
        }
        const Index o = size(s, hole), x = o * size(s, particle);
        return weights_.k(s, u)[static_cast<std::size_t>(j + o * b + x * (l + size(u, hole) * c))];
    }

    // The eight terms of each pair of spins that has weights.
    template <typename Action> void each(Action&& action) const {
        for (const Spin s : spins) {
            for (const Spin u : spins) {
                if (space_.closed_shell && !(s == Spin::alpha && u == Spin::beta)) {
                    continue;
                }
                if (!weights_.g(s, u).empty()) {
                    first_pair(s, u, action);
                }
                if (!weights_.g(u, s).empty()) {
                    second_pair(s, u, action);
                }
            }
        }
    }
    // The free index belongs to the first pair of the integral of G, H or K.
    template <typename Action> void first_pair(Spin s, Spin u, Action& action) const {
        action({s,
                u,
                {particle, particle, particle, hole},
                3,
                [=, this](Index b, Index d, Index c, Index i) -> Real {
                    return Real(g(s, u, b, d, c, i) + g(s, u, d, b, c, i));
                }});
        action({s,
                u,
                {particle, hole, hole, particle},
                1,
                [=, this](Index b, Index j, Index l, Index c) -> Real {
                    return Real(Real(2) * k(s, u, j, b, l, c));
                }});
        action({s,
                u,
                {hole, hole, hole, particle},
                2,
                [=, this](Index i, Index j, Index l, Index a) -> Real {
                    return Real(h(s, u, i, j, l, a) + h(s, u, j, i, l, a));
                }});
        action({s,
                u,
                {hole, particle, hole, particle},
                2,
                [=, this](Index i, Index b, Index l, Index c) -> Real {
                    return Real(Real(2) * k(s, u, i, b, l, c));
                }});
    }
    // It belongs to the second pair, that of one particle and one hole.
    template <typename Action> void second_pair(Spin s, Spin u, Action& action) const {
        action({s,
                u,
                {particle, hole, particle, particle},
                1,
                [=, this](Index b, Index i, Index d, Index e) -> Real {
                    return g(u, s, d, e, b, i);
                }});
        action({s,
                u,
                {particle, hole, hole, hole},
                1,
                [=, this](Index b, Index l, Index i, Index j) -> Real {
                    return h(u, s, i, j, l, b);
                }});
        action({s,
                u,
                {hole, particle, particle, particle},
                0,
                [=, this](Index i, Index c, Index b, Index d) -> Real {
                    return g(u, s, b, d, c, i);
                }});
        action({s,
                u,
                {hole, particle, hole, hole},
                0,
                [=, this](Index i, Index a, Index l, Index j) -> Real {
                    return h(u, s, l, j, i, a);
                }});
    }

    Index slice_size() const {
        Index most = 0;
        each([&](const Term& t) {
            Index all = 1;
            const auto n = sizes(t);
            for (std::size_t slot = 0; slot < n.size(); ++slot) {
                all = slot == t.outer ? all : product(all, n[slot]);
            }
            most = std::max(most, all);
        });
        return most;
    }
    Index workspace() const {
        Index most = 0;
        each([&](const Term& t) {
            const auto n = sizes(t);
            FreeRowShape shape{{}, t.outer, three_particles(t)};
            for (std::size_t slot = 0; slot < n.size(); ++slot) {
                shape.columns[slot] = {n[slot], t.classes[slot]};
            }
            most = std::max(most, backend_.free_row_workspace(shape));
        });
        return most;
    }

    // The slice of one value of the outer index, the others in their order.
    std::span<const Real> filled(const Term& t, Index value) {
        auto n = sizes(t);
        n[t.outer] = 1;
        Index next = 0;
        for_each(n, [&](Index p, Index q, Index r, Index s) {
            std::array<Index, 4> at{p, q, r, s};
            at[t.outer] = value;
            slice_.data()[next++] = t.weight(at[0], at[1], at[2], at[3]);
        });
        return std::as_const(slice_).span().first(static_cast<std::size_t>(next));
    }
    void add(const Term& t) {
        const Index columns = size(t.sigma, t.classes[0]);
        linalg::Matrix<Real> part(backend_.basis_size(), columns);
        const FreeRowRequest<Real> request{t.sigma,
                                           t.tau,
                                           {columns, t.classes[0]},
                                           orbitals(t.sigma, t.classes[1]),
                                           orbitals(t.tau, t.classes[2]),
                                           orbitals(t.tau, t.classes[3]),
                                           t.outer,
                                           [&](Index value) { return filled(t, value); },
                                           three_particles(t)};
        backend_.free_row(request, part.view(), work_.span());
        auto& to = theta_[space_.closed_shell ? 0 : position(t.sigma)];
        const Index first = t.classes[0] == hole ? 0 : size(t.sigma, hole);
        for (Index p = 0; p < columns; ++p) {
            for (Index mu = 0; mu < part.rows(); ++mu) {
                to(mu, first + p) += part(mu, p);
            }
        }
    }

    const ReferenceSpace<Real>& space_;
    const ContractionBackend<Real>& backend_;
    const TriplesWeights<Real>& weights_;
    Array<Real> slice_, work_;
    std::vector<linalg::Matrix<Real>> theta_;
};

} // namespace

template <RealScalar Real>
void check_weights(const ReferenceSpace<Real>& space, const TriplesWeights<Real>& weights) {
    if (weights.bytes() == 0) {
        triples_kernel::each_block(space, [](Spin, Spin) {
            require(false, "cc triples: no weights for a space with triples");
        });
    } else {
        require(weights.closed_shell() == space.closed_shell,
                "cc triples: closed shell and spin blocks are mixed");
        for (const Spin s : spins) {
            const auto [o, v] = space.spin(s).counts();
            const auto given = weights.counts(s);
            require(given.occupied == o && given.virtuals == v,
                    "cc triples: the weights belong to other orbitals");
        }
    }
}

template <RealScalar Real>
std::vector<linalg::Matrix<Real>>
triples_theta(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
              const TriplesWeights<Real>& weights, Counter& counter) {
    triples_kernel::check_space(space, backend.basis_size());
    check_weights(space, weights);
    return TriplesTheta<Real>(space, backend, weights, counter).run();
}

} // namespace detail

template <RealScalar Real>
std::vector<linalg::Matrix<Real>> triples_theta(const ReferenceSpace<Real>& space,
                                                const ContractionBackend<Real>& backend,
                                                const TriplesWeights<Real>& weights) {
    constexpr Index any = std::numeric_limits<Index>::max();
    detail::Counter counter(any, any);
    return detail::triples_theta(space, backend, weights, counter);
}

#define MAHOQC_CC_TRIPLES_THETA(Real)                                                              \
    template void detail::check_weights(const ReferenceSpace<Real>&, const TriplesWeights<Real>&); \
    template std::vector<linalg::Matrix<Real>> detail::triples_theta(                              \
        const ReferenceSpace<Real>&, const ContractionBackend<Real>&, const TriplesWeights<Real>&, \
        Counter&);                                                                                 \
    template std::vector<linalg::Matrix<Real>> triples_theta(const ReferenceSpace<Real>&,          \
                                                             const ContractionBackend<Real>&,      \
                                                             const TriplesWeights<Real>&);

MAHOQC_CC_TRIPLES_THETA(std::type_identity_t<Binary32>)
MAHOQC_CC_TRIPLES_THETA(std::type_identity_t<Binary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_TRIPLES_THETA(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_TRIPLES_THETA(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc
