#include "mahoqc/ci/hamiltonian.hpp"

#include "shifted.hpp"

#include "mahoqc/core/error.hpp"

#include <algorithm>
#include <iterator>
#include <string>
#include <type_traits>

namespace mahoqc::ci {
namespace {

[[noreturn]] void internal(const char* message) {
    throw Error(ErrorKind::internal_error, std::string("ci: ") + message);
}

std::size_t to_size(Index i) { return static_cast<std::size_t>(i); }

void validate_tables(const CiSpace& space, const Replacements& tables) {
    if (&tables.alpha.strings() != &space.alpha() || &tables.beta.strings() != &space.beta()) {
        internal("replacement tables do not match the space");
    }
    for (const Block& block : space.blocks()) {
        if (!tables.alpha.covers_group(block.alpha_group) ||
            !tables.beta.covers_group(block.beta_group)) {
            internal("incomplete replacement tables");
        }
    }
}

template <RealScalar Scalar>
void validate(const CiSpace& space, const Replacements& tables,
              const ActiveHamiltonian<Scalar>& ham) {
    const Index n = space.alpha().orbital_count();
    if (ham.one_body.rows() != n || ham.one_body.columns() != n || ham.two_body.dimension() != n)
        internal("Hamiltonian does not match the space");
    validate_tables(space, tables);
}

Index position(const Block& block, Index row, Index column) {
    return block.offset + column * block.rows + row;
}

// Include E_pp for each occupied p (DET-EQ-104). The table acts on the
// output string, so the Hamiltonian term uses the adjoint replacement.
template <typename Visit>
void excitations(const ReplacementTable& table, Index group, Index index, Visit visit) {
    const Index string = table.strings().groups()[to_size(group)].first + index;
    for (Index p : table.strings().occupied(string)) {
        visit(group, index, p, p, 1);
    }
    for (const auto& e : table.singles(string)) {
        visit(e.target_group, e.target_index, e.annihilated, e.created, e.sign);
    }
}

template <RealScalar Scalar>
void accumulate(Scalar& sum, const Scalar& integral, int sign, const Scalar& coefficient) {
    if (sign > 0) {
        sum += integral * coefficient;
    } else {
        sum -= integral * coefficient;
    }
}

// Last line of DET-EQ-105. Apply a replacement to a whole row or column;
// only the final pair of string groups has to belong to the space.
template <RealScalar Scalar>
void same_spin(const CiSpace& space, const Block& block, bool alpha, const ReplacementTable& table,
               linalg::ConstMatrixView<Scalar> one, const TwoElectronSource<Scalar>* two,
               linalg::ConstVectorView<Scalar> c, linalg::VectorView<Scalar> y) {
    const Index group = alpha ? block.alpha_group : block.beta_group;
    const Index first = table.strings().groups()[to_size(group)].first;
    for (Index i = 0; i < (alpha ? block.rows : block.columns); ++i) {
        const auto apply = [&](Index source_group, Index j, const Scalar& integral, int sign) {
            const auto found = alpha ? space.block_of(source_group, block.beta_group)
                                     : space.block_of(block.alpha_group, source_group);
            if (!found) {
                return;
            }
            const Block& source = space.blocks()[to_size(*found)];
            for (Index other = 0; other < (alpha ? block.columns : block.rows); ++other) {
                const Index target = alpha ? position(block, i, other) : position(block, other, i);
                const Index from = alpha ? position(source, j, other) : position(source, other, j);
                accumulate(y(target), integral, sign, c(from));
            }
        };
        excitations(table, group, i, [&](Index g, Index j, Index p, Index q, int sign) {
            apply(g, j, one(p, q), sign);
        });
        if (!two)
            continue;
        for (const auto& e : table.pairs(first + i)) {
            const Index p = e.annihilated_first, r = e.annihilated_second;
            const Index q = e.created_first, s = e.created_second;
            const Scalar integral = two->value(p, q, r, s) - two->value(p, s, r, q);
            apply(e.target_group, e.target_index, integral, e.sign);
        }
    }
}

template <typename Visit> void determinants(const CiSpace& space, Visit visit) {
    for (const Block& block : space.blocks()) {
        const Index a = space.alpha().groups()[to_size(block.alpha_group)].first;
        const Index b = space.beta().groups()[to_size(block.beta_group)].first;
        for (Index j = 0; j < block.columns; ++j) {
            for (Index i = 0; i < block.rows; ++i) {
                visit(position(block, i, j), space.alpha().occupied(a + i),
                      space.beta().occupied(b + j));
            }
        }
    }
}

using Occupied = std::span<const Index>;

// DAV-EQ-003: count each distinct spatial pair once.
template <RealScalar Scalar>
Scalar average(const ActiveHamiltonian<Scalar>& ham, Occupied closed, Occupied open, Index a) {
    const auto& g = ham.two_body;
    Scalar value = ham.core_energy;
    for (Index p : closed) {
        value += 2 * ham.one_body(p, p) + g.value(p, p, p, p);
        for (Index q : closed) {
            if (q < p) {
                value += 4 * g.value(p, p, q, q) - 2 * g.value(p, q, q, p);
            }
        }
        for (Index q : open) {
            value += 2 * g.value(p, p, q, q) - g.value(p, q, q, p);
        }
    }
    Scalar exchange(0);
    for (Index p : open) {
        value += ham.one_body(p, p);
        for (Index q : open) {
            if (q < p) {
                value += g.value(p, p, q, q);
                exchange += g.value(p, q, q, p);
            }
        }
    }
    const Index k = std::ssize(open), b = k - a;
    if (k > 1) {
        const Scalar aa = math::from_integer<Scalar>(a), bb = math::from_integer<Scalar>(b);
        const Scalar total = aa + bb;
        value -= exchange * (aa * (aa - 1) + bb * (bb - 1)) / (total * (total - 1));
    }
    return value;
}

} // namespace

template <RealScalar Scalar>
void apply_one_body(const CiSpace& from, const CiSpace& to, const Replacements& tables,
                    linalg::ConstMatrixView<Scalar> matrix, linalg::ConstVectorView<Scalar> c,
                    linalg::VectorView<Scalar> y) {
    validate_tables(from, tables);
    validate_tables(to, tables);
    const Index n = from.alpha().orbital_count();
    if (from.model() != to.model() || from.twice_spin() != to.twice_spin() ||
        matrix.rows() != n || matrix.columns() != n || c.size() != from.dimension() ||
        y.size() != to.dimension() || (c.size() && y.size() && c.data() == y.data()))
        internal("incompatible one-body spaces or views");
    for (Index i = 0; i < y.size(); ++i)
        y(i) = 0;
    for (const Block& block : to.blocks()) {
        same_spin<Scalar>(from, block, true, tables.alpha, matrix, nullptr, c, y);
        same_spin<Scalar>(from, block, false, tables.beta, matrix, nullptr, c, y);
    }
    for (Index i = 0; i < y.size(); ++i)
        if (!math::is_finite(y(i)))
            throw Error(ErrorKind::numerical_failure, "ci: nonfinite one-body action");
}

template <RealScalar Scalar>
void apply_hamiltonian(const CiSpace& space, const Replacements& replacements,
                       const ActiveHamiltonian<Scalar>& ham, linalg::ConstVectorView<Scalar> c,
                       linalg::VectorView<Scalar> y) {
    detail::apply_shifted<Scalar>(space, replacements, ham, c, y, Scalar(0));
}

template <RealScalar Scalar>
void detail::apply_shifted(const CiSpace& space, const Replacements& replacements,
                           const ActiveHamiltonian<Scalar>& ham, linalg::ConstVectorView<Scalar> c,
                           linalg::VectorView<Scalar> y,
                           const typename scalar_traits<Scalar>::real_type& shift) {
    validate(space, replacements, ham);
    if (c.size() != space.dimension() || y.size() != space.dimension() ||
        (c.size() && c.data() == y.data())) {
        internal("Hamiltonian action needs two distinct coefficient vectors of the space");
    }
    const Index n = ham.two_body.dimension();
    linalg::Matrix<Scalar> slice(n, n);
    const Scalar constant = ham.core_energy - shift;
    for (Index i = 0; i < c.size(); ++i) {
        y(i) = constant * c(i);
    }
    for (const Block& block : space.blocks()) {
        same_spin<Scalar>(space, block, true, replacements.alpha, ham.one_body, &ham.two_body, c, y);
        same_spin<Scalar>(space, block, false, replacements.beta, ham.one_body, &ham.two_body, c, y);
        // DET-EQ-003: opposite spins, no half and no exchange subtraction.
        for (Index i = 0; i < block.rows; ++i) {
            excitations(replacements.alpha, block.alpha_group, i,
                        [&](Index ag, Index ai, Index p, Index q, int sa) {
                            ham.two_body.pair_slice(p, q, slice.view());
                            for (Index j = 0; j < block.columns; ++j) {
                                Scalar& sum = y(position(block, i, j));
                                excitations(replacements.beta, block.beta_group, j,
                                            [&](Index bg, Index bj, Index r, Index s, int sb) {
                                                if (const std::optional<Index> source =
                                                        space.block_of(ag, bg)) {
                                                    const Index from = position(
                                                        space.blocks()[to_size(*source)], ai, bj);
                                                    accumulate(sum, slice(r, s), sa * sb, c(from));
                                                }
                                            });
                            }
                        });
        }
    }
    for (Index i = 0; i < y.size(); ++i) {
        if (!math::is_finite(y(i))) {
            throw Error(ErrorKind::numerical_failure, "ci: nonfinite Hamiltonian action");
        }
    }
}

template <RealScalar Scalar>
linalg::Vector<typename scalar_traits<Scalar>::real_type>
diagonal(const CiSpace& space, const Replacements& replacements,
         const ActiveHamiltonian<Scalar>& ham) {
    validate(space, replacements, ham);
    linalg::Vector<Scalar> result(space.dimension());
    const auto& g = ham.two_body;
    determinants(space, [&](Index index, Occupied alpha, Occupied beta) {
        // DET-EQ-004: self terms cancel. Visit each unordered electron pair once.
        Scalar value = ham.core_energy;
        for (Occupied spin : {alpha, beta}) {
            for (Index p : spin) {
                value += ham.one_body(p, p);
                for (Index q : spin) {
                    if (q < p) {
                        value += g.value(p, p, q, q) - g.value(p, q, q, p);
                    }
                }
            }
        }
        for (Index p : alpha) {
            for (Index q : beta) {
                value += g.value(p, p, q, q);
            }
        }
        if (!math::is_finite(value)) {
            throw Error(ErrorKind::numerical_failure, "ci: nonfinite Hamiltonian diagonal");
        }
        result(index) = value;
    });
    return result;
}

template <RealScalar Scalar>
linalg::Vector<typename scalar_traits<Scalar>::real_type>
spin_averaged_diagonal(const CiSpace& space, const Replacements& replacements,
                       const ActiveHamiltonian<Scalar>& ham) {
    validate(space, replacements, ham);
    linalg::Vector<Scalar> result(space.dimension());
    std::vector<Index> closed, open, alpha_rep, beta_rep;
    // First evaluate only representatives (lowest open orbitals alpha).
    // Then gather their values by rank, including across class blocks.
    for (bool copy : {false, true}) {
        determinants(space, [&](Index index, Occupied alpha, Occupied beta) {
            closed.clear();
            open.clear();
            std::set_intersection(alpha.begin(), alpha.end(), beta.begin(), beta.end(),
                                  std::back_inserter(closed));
            std::set_symmetric_difference(alpha.begin(), alpha.end(), beta.begin(), beta.end(),
                                          std::back_inserter(open));
            const Index a = std::ssize(alpha) - std::ssize(closed);
            const std::vector<Index>::iterator split = open.begin() + a;
            const bool representative =
                std::includes(alpha.begin(), alpha.end(), open.begin(), split);
            if (representative) {
                if (!copy) {
                    result(index) = average(ham, closed, open, a);
                    if (!math::is_finite(result(index))) {
                        throw Error(ErrorKind::numerical_failure,
                                    "ci: nonfinite spin-averaged diagonal");
                    }
                }
            } else if (copy) {
                alpha_rep.clear();
                beta_rep.clear();
                std::merge(closed.begin(), closed.end(), open.begin(), split,
                           std::back_inserter(alpha_rep));
                std::merge(closed.begin(), closed.end(), split, open.end(),
                           std::back_inserter(beta_rep));
                const auto i = space.alpha().find(alpha_rep), j = space.beta().find(beta_rep);
                if (!i || !j) {
                    internal("missing configuration representative");
                }
                const Index ag = space.alpha().group_of(*i), bg = space.beta().group_of(*j);
                const auto block = space.block_of(ag, bg);
                if (!block) {
                    internal("configuration representative outside the space");
                }
                result(index) = result(position(space.blocks()[to_size(*block)],
                                                *i - space.alpha().groups()[to_size(ag)].first,
                                                *j - space.beta().groups()[to_size(bg)].first));
            }
        });
    }
    return result;
}

#define MAHOQC_CI_HAMILTONIAN(R)                                                                   \
    template void apply_one_body<R>(const CiSpace&, const CiSpace&, const Replacements&,          \
                                    linalg::ConstMatrixView<R>, linalg::ConstVectorView<R>,       \
                                    linalg::VectorView<R>);                                        \
    template void detail::apply_shifted<R>(const CiSpace&, const Replacements&,                   \
        const ActiveHamiltonian<R>&, linalg::ConstVectorView<R>, linalg::VectorView<R>, const R&); \
    template void apply_hamiltonian<R>(const CiSpace&, const Replacements&,                        \
                                       const ActiveHamiltonian<R>&, linalg::ConstVectorView<R>,    \
                                       linalg::VectorView<R>);                                     \
    template linalg::Vector<R> diagonal<R>(const CiSpace&, const Replacements&,                    \
                                           const ActiveHamiltonian<R>&);                           \
    template linalg::Vector<R> spin_averaged_diagonal<R>(const CiSpace&, const Replacements&,      \
                                                         const ActiveHamiltonian<R>&)
MAHOQC_CI_HAMILTONIAN(std::type_identity_t<Binary32>);
MAHOQC_CI_HAMILTONIAN(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CI_HAMILTONIAN(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CI_HAMILTONIAN(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_CI_HAMILTONIAN

} // namespace mahoqc::ci
