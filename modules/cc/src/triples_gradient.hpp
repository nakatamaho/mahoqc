#ifndef MAHOQC_CC_SRC_TRIPLES_GRADIENT_HPP
#define MAHOQC_CC_SRC_TRIPLES_GRADIENT_HPP

// The parts of triples_derivative() that its two passes share. Private to cc and its tests.
// See docs/design/cc-gradients.md, "Triples".

#include "triples_kernel.hpp"

#include "mahoqc/cc/triples_gradient.hpp"

namespace mahoqc::cc::detail {

// Numbers of elements of the phase "triples" of docs/design/cc-gradients.md, "Memory plan";
// zero without a triple.
Index plan_triples_gradient_closed_shell(Index n, OrbitalCounts spatial, WeightStorage storage);
Index plan_triples_gradient_spin_blocks(Index n, OrbitalCounts alpha, OrbitalCounts beta,
                                        WeightStorage storage);

// The largest slice of the weights that triples_theta() makes, max v_s^2 v_u or o_s^2 v_u over
// the ordered pairs of spins in a triple, for the phase "densities" of that plan; zero without
// a triple. The free row needs its workspace of at most 2 n^3 elements at the same time.
Index triples_theta_slice(bool closed_shell, OrbitalCounts alpha, OrbitalCounts beta);

// The largest array of the weights over basis functions for one function of the first pair, max
// v_s (v_s + 1) / 2 v_u over the same pairs of spins, for the phase "contraction".
Index triples_lone_pair(bool closed_shell, OrbitalCounts alpha, OrbitalCounts beta);
// W_T of the memory plan, G, H and K together: zero without a triple. K is counted with the size
// of the doubles, although a block without a triple is not held.
Index triples_weight_elements(bool closed_shell, OrbitalCounts alpha, OrbitalCounts beta,
                              WeightStorage storage);

// The weights belong to the form and the orbitals of the space, and they are empty if and
// only if it has no possible triple; otherwise internal_error.
template <RealScalar Real>
void check_weights(const ReferenceSpace<Real>& space, const TriplesWeights<Real>& weights);

// action(elements) for every block of the weights.
template <RealScalar Real, typename Action>
void each_weight_block(const TriplesWeights<Real>& weights, Action&& action) {
    for (const Spin s : kernel::spins) {
        for (const Spin u : kernel::spins) {
            action(weights.g(s, u));
            action(weights.h(s, u));
            if (s == u || s == Spin::alpha) {
                action(weights.k(s, u));
            }
        }
    }
}

// triples_theta() with the counter of its caller, who has charged the weights.
template <RealScalar Real>
std::vector<linalg::Matrix<Real>>
triples_theta(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
              const TriplesWeights<Real>& weights, Counter& counter);

namespace triples_kernel {

// Whether a possible triple has pairs of these spins, in this order, beside a third one:
// the ordered pairs of docs/design/cc-gradients.md, "Memory plan".
inline bool pair_in_triple(bool closed, Spin s, Spin u, const std::array<OrbitalCounts, 2>& c) {
    const OrbitalCounts one = c[position(s)], two = c[position(other(s))];
    if (closed) {
        return triple_possible(false, one, one);
    }
    return s == u ? triple_possible(true, one, one) || triple_possible(false, one, two)
                  : triple_possible(false, one, two) || triple_possible(false, two, one);
}

// (b d|c k) for all active orbitals, b >= d packed as TriplesWeights::pair, then c, k. Each
// element is the mean of the two orders of b and d.
template <RealScalar Real> class PackedParticles {
  public:
    PackedParticles(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                    Counter& counter)
        : closed_(space.closed_shell) {
        const std::array<OrbitalCounts, 2> c{space.spin(Spin::alpha).counts(),
                                             space.spin(Spin::beta).counts()};
        Index slice = 0, work = 0;
        const auto each = [&](auto&& action) {
            for (const Spin s : spins) {
                for (const Spin u : spins) {
                    if ((!closed_ || (s == Spin::alpha && u == Spin::beta)) &&
                        pair_in_triple(closed_, s, u, c)) {
                        action(s, u, c[position(s)].virtuals, c[position(u)]);
                    }
                }
            }
        };
        each([&](Spin s, Spin u, Index v, OrbitalCounts last) {
            v_[at(s, u)] = v;
            layer_[at(s, u)] = product(v * (v + 1) / 2, last.virtuals);
            slice = std::max(slice, product(product(v, v), last.virtuals));
            work = std::max(work, backend.hole_slice_workspace(v, v, last.virtuals));
            values_[at(s, u)].emplace(counter, product(layer_[at(s, u)], last.occupied));
        });
        Array<Real> whole(counter, slice), workspace(counter, work);
        each([&](Spin s, Spin u, Index v, OrbitalCounts last) {
            const Coefficient<Real> particles{space.spin(s).virtuals.view(), particle};
            const std::span<Real> result =
                whole.span().first(static_cast<std::size_t>(v * v * last.virtuals));
            for (Index k = 0; k < last.occupied; ++k) {
                backend.hole_slice(
                    s, u, particles, particles, {space.spin(u).virtuals.view(), particle},
                    {space.spin(u).occupied.view(), hole}, k, result, workspace.span());
                finite(std::span<const Real>(result), "integral slice");
                Real* next = values_[at(s, u)]->data() + layer_[at(s, u)] * k;
                for (Index c1 = 0; c1 < last.virtuals; ++c1) {
                    const Real* const m = result.data() + v * v * c1;
                    for (Index d = 0; d < v; ++d) {
                        *next++ = m[d + v * d];
                        for (Index b = d + 1; b < v; ++b) {
                            *next++ = middle(m[b + v * d], m[d + v * b]);
                        }
                    }
                }
            }
        });
    }

    // (b d|c k) of one hole, b fastest.
    void unpack(Spin s, Spin u, Index k, std::span<Real> to) const {
        const Index v = v_[at(s, u)], nn = v * v;
        const Real* next = values_[at(s, u)]->data() + layer_[at(s, u)] * k;
        for (Real* m = to.data(); m != to.data() + to.size(); m += nn) {
            for (Index d = 0; d < v; ++d) {
                for (Index b = d; b < v; ++b) {
                    m[b + v * d] = m[d + v * b] = *next++;
                }
            }
        }
    }
    // The element (b d|c k) as a function of d and k is at offset(d) + stride() k.
    const Real* row(Spin s, Spin u, Index c) const {
        const Index v = v_[at(s, u)];
        return values_[at(s, u)]->data() + v * (v + 1) / 2 * c;
    }
    Index stride(Spin s, Spin u) const { return layer_[at(s, u)]; }

    // The largest magnitude.
    Real largest() const {
        Real most(0);
        for (const auto& block : values_) {
            if (block) {
                most = math::max(most, largest_of(block->span()));
            }
        }
        return most;
    }
    static Real largest_of(std::span<const Real> all) {
        Real most(0);
        for (const Real& x : all) {
            most = math::max(most, Real(math::abs(x)));
        }
        return most;
    }

  private:
    std::size_t at(Spin s, Spin u) const { return closed_ ? 1 : 2 * position(s) + position(u); }
    static Real middle(const Real& x, const Real& y) {
        return x == y ? x : Real(x + Real(Real(y - x) / Real(2)));
    }

    bool closed_;
    std::array<std::optional<Array<Real>>, 4> values_;
    std::array<Index, 4> v_{}, layer_{};
};

// The one-particle density: a compensated sum for each element over the triples.
template <RealScalar Real> class DensitySum {
  public:
    DensitySum(const ReferenceSpace<Real>& space, Counter& counter) {
        for (std::size_t s = 0; s < (space.closed_shell ? 1U : 2U); ++s) {
            const auto [o, v] = space.spins[s].counts();
            o_[s] = o;
            n_[s] = o + v;
            sums_[s].emplace(counter, product(Index{2}, product(n_[s], n_[s])));
        }
    }
    void add(Spin s, Index p, Index q, const Real& x) {
        const std::size_t k = sums_[1] ? position(s) : 0;
        Real* const at = sums_[k]->data() + 2 * (p + n_[k] * q);
        CompensatedReal<Real> sum{at[0], at[1]};
        sum.add(x);
        at[0] = sum.value;
        at[1] = sum.correction;
    }
    // += factor (m + m^T) in the block of the holes or of the particles; the lower triangle.
    void add_symmetric(Spin s, bool holes, const Real& factor, const ConstMatrixView<Real>& m) {
        const Index first = holes ? 0 : o_[sums_[1] ? position(s) : 0];
        for (Index q = 0; q < m.columns(); ++q) {
            for (Index p = q; p < m.rows(); ++p) {
                add(s, first + p, first + q, Real(factor * Real(m(p, q) + m(q, p))));
            }
        }
    }
    // The element of a particle and a hole.
    void add_mixed(Spin s, Index a, Index i, const Real& x) {
        add(s, o_[sums_[1] ? position(s) : 0] + a, i, x);
    }
    std::vector<linalg::Matrix<Real>> result() const {
        std::vector<linalg::Matrix<Real>> all;
        for (std::size_t s = 0; s < 2; ++s) {
            if (!sums_[s]) {
                continue;
            }
            linalg::Matrix<Real> d(n_[s], n_[s]);
            for (Index q = 0; q < n_[s]; ++q) {
                for (Index p = q; p < n_[s]; ++p) {
                    d(p, q) = d(q, p) = sums_[s]->data()[2 * (p + n_[s] * q)];
                    finite(d(p, q), "triples density");
                }
            }
            all.push_back(std::move(d));
        }
        return all;
    }

  private:
    std::array<Index, 2> o_{}, n_{};
    std::array<std::optional<Array<Real>>, 2> sums_;
};

// One with the sign of a permutation.
template <RealScalar Real> Real one_with(int sign) { return sign < 0 ? Real(-1) : Real(1); }

// to += factor times the sum over the two other indices of q(p, ...) x(p', ...), where p is
// the index `mode` of arrays of n0 by n1 by n2, first fastest.
template <RealScalar Real>
void add_contracted(const Real& factor, const Real* q, const Real* x, const std::array<Index, 3>& n,
                    std::size_t mode, const MatrixView<Real>& to) {
    if (mode == 0) {
        add_product<Real>(Form::plain, Form::transposed, factor, matrix(q, n[0], n[1] * n[2]),
                          matrix(x, n[0], n[1] * n[2]), to);
    } else if (mode == 2) {
        add_product<Real>(Form::transposed, Form::plain, factor, matrix(q, n[0] * n[1], n[2]),
                          matrix(x, n[0] * n[1], n[2]), to);
    } else {
        for (Index c = 0; c < n[2]; ++c) {
            const Index start = n[0] * n[1] * c;
            add_product<Real>(Form::transposed, Form::plain, factor, matrix(q + start, n[0], n[1]),
                              matrix(x + start, n[0], n[1]), to);
        }
    }
}

// How the elements of an array repeat: an index that occurs twice among those of one spin
// belongs to no triple. The numerators vanish there up to rounding, and the denominator is
// not one that was tested.
enum class Distinct { none, first_two, all };
inline Distinct distinct(bool closed, bool equal) {
    return closed ? Distinct::none : equal ? Distinct::all : Distinct::first_two;
}

// In place, from W or w and the two parts of U or z: t3 and q of CCG-EQ-042.
template <RealScalar Real, typename Denominator>
void divide(const Denominator& denominator, const std::array<Index, 3>& n, Distinct indices,
            Array<Real>& w, Array<Real>& x, const Array<Real>& y) {
    Index e = 0;
    for (Index c = 0; c < n[2]; ++c) {
        for (Index b = 0; b < n[1]; ++b) {
            for (Index a = 0; a < n[0]; ++a, ++e) {
                if ((indices != Distinct::none && a == b) ||
                    (indices == Distinct::all && (b == c || a == c))) {
                    w.data()[e] = x.data()[e] = Real(0);
                    continue;
                }
                const Real d = denominator(a, b, c);
                const Real all = w.data()[e] + x.data()[e] + y.data()[e];
                w.data()[e] /= d;
                x.data()[e] = Real(all / d);
            }
        }
    }
}
// to = r[x] of CCG-EQ-054.
template <RealScalar Real> void permute(const Array<Real>& x, Index n, Array<Real>& to) {
    Index e = 0;
    for (Index c = 0; c < n; ++c) {
        for (Index b = 0; b < n; ++b) {
            for (Index a = 0; a < n; ++a, ++e) {
                to.data()[e] = combined(x, n, a, b, c);
            }
        }
    }
}

} // namespace triples_kernel
} // namespace mahoqc::cc::detail

#endif
