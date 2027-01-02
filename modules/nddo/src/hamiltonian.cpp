#include "mahoqc/nddo/hamiltonian.hpp"

#include "instantiate.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/integrals/slater_overlap.hpp"
#include "mahoqc/nddo/constants.hpp"
#include "mahoqc/nddo/pair_integrals.hpp"

#include <string>
#include <utility>

namespace mahoqc::nddo {

namespace {

using linalg::ConstMatrixView;
using linalg::Matrix;

std::size_t number(Index m, Index n) {
    return static_cast<std::size_t>(
        product_index[static_cast<std::size_t>(m)][static_cast<std::size_t>(n)]);
}

// The element of a symmetric matrix for a product, counted for both orders of the product.
template <RealScalar Real>
Real weight(ConstMatrixView<Real> p, Index first, const std::array<Index, 2>& product) {
    const Real& value = p(first + product[0], first + product[1]);
    return product[0] == product[1] ? value : Real(Real(2) * value);
}

template <RealScalar Real> void mirror(Matrix<Real>& a) {
    for (Index j = 0; j < a.columns(); ++j) {
        for (Index i = j + 1; i < a.rows(); ++i) { a(j, i) = a(i, j); }
    }
}

} // namespace

template <RealScalar Real>
Hamiltonian<Real>::Hamiltonian(std::vector<Element<Real>> elements, std::vector<Site<Real>> sites)
    : elements_(std::move(elements)), sites_(std::move(sites)) {
    const Real bohr = parse_decimal<Real>(mndo1977.bohr_in_angstrom);
    for (std::size_t a = 0; a < sites_.size(); ++a) {
        first_.push_back(functions_);
        functions_ += function_count(element(a));
    }
    h_ = Matrix<Real>(functions_, functions_);
    for (std::size_t a = 0; a < sites_.size(); ++a) {
        for (Index m = 0; m < function_count(element(a)); ++m) {
            h_(first_[a] + m, first_[a] + m) = element(a).u[m == 0 ? 0 : 1];
        }
    }
    // Only the lower triangle is filled, so atom b, the later one, gives the rows.
    for (std::size_t a = 0; a < sites_.size(); ++a) {
        for (std::size_t b = a + 1; b < sites_.size(); ++b) {
            const Element<Real>&ea = element(a), &eb = element(b);
            std::array<Real, 3> direction, at_a, at_b;
            Real square(0);
            for (std::size_t k = 0; k < 3; ++k) {
                direction[k] = sites_[b].position[k] - sites_[a].position[k];
                square += direction[k] * direction[k];
                at_a[k] = Real(0);
                at_b[k] = direction[k] / bohr;
            }
            const auto out_of_range = [&] {
                throw Error(ErrorKind::invalid_input,
                            "The distance of atoms " + std::to_string(a + 1) + " and " +
                                std::to_string(b + 1) + " is out of the range of the scalar type",
                            "system.geometry");
            };
            if (!math::is_finite(square) || square < scalar_traits<Real>::smallest_normal()) {
                out_of_range();
            }
            const Real distance = math::sqrt(square); // in angstrom
            const Real distance_bohr = distance / bohr;
            // Leave room in the squared distance for the charge separations.
            if (!math::is_finite(Real(Real(4) * (distance_bohr * distance_bohr)))) {
                out_of_range();
            }
            for (Real& component : direction) { component /= distance; }
            Pair pair{a, b, pair_integrals(ea, eb, distance_bohr, direction)};
            const Matrix<Real>& g = pair.integrals;
            // NDO-EQ-003: each core acts on the other atom.
            for (Index n = 0; n < function_count(ea); ++n) {
                for (Index m = n; m < function_count(ea); ++m) {
                    h_(first_[a] + m, first_[a] + n) -=
                        Real(eb.core_charge) * g(static_cast<Index>(number(m, n)), 0);
                }
            }
            for (Index n = 0; n < function_count(eb); ++n) {
                for (Index m = n; m < function_count(eb); ++m) {
                    h_(first_[b] + m, first_[b] + n) -=
                        Real(ea.core_charge) * g(0, static_cast<Index>(number(m, n)));
                }
            }
            // NDO-EQ-004 with STO-EQ-009.
            for (int l = 0; l <= (ea.has_p ? 1 : 0); ++l) {
                for (int k = 0; k <= (eb.has_p ? 1 : 0); ++k) {
                    const auto i = static_cast<std::size_t>(l), j = static_cast<std::size_t>(k);
                    const Matrix<Real> s = integrals::slater_overlap<Real>(
                        {ea.n[i], l, ea.zeta[i]}, at_a, {eb.n[j], k, eb.zeta[j]}, at_b);
                    const Real beta = (ea.beta[i] + eb.beta[j]) / Real(2);
                    for (Index n = 0; n < s.rows(); ++n) {
                        for (Index m = 0; m < s.columns(); ++m) {
                            h_(first_[b] + k + m, first_[a] + l + n) = beta * s(n, m);
                        }
                    }
                }
            }
            core_repulsion_ += core_core_energy(ea, eb, distance, g(0, 0));
            pairs_.push_back(std::move(pair));
        }
    }
    mirror(h_);
}

template <RealScalar Real>
scf::TwoElectronPart<Real> Hamiltonian<Real>::two_electron(ConstMatrixView<Real> alpha,
                                                           ConstMatrixView<Real> beta) const {
    const Index k = functions_;
    for (const ConstMatrixView<Real>& p : {alpha, beta}) {
        if (p.rows() != k || p.columns() != k) {
            throw Error(ErrorKind::internal_error, "nddo: a density of a wrong size");
        }
    }
    Matrix<Real> total(k, k);
    for (Index j = 0; j < k; ++j) {
        for (Index i = 0; i < k; ++i) { total(i, j) = alpha(i, j) + beta(i, j); }
    }
    const ConstMatrixView<Real> p = total;
    Matrix<Real> coulomb(k, k);
    std::array<Matrix<Real>, 2> exchange{Matrix<Real>(k, k), Matrix<Real>(k, k)};
    const std::array<ConstMatrixView<Real>, 2> spin{alpha, beta};
    // NDO-EQ-005, the terms on one atom.
    for (std::size_t a = 0; a < sites_.size(); ++a) {
        const Element<Real>& e = element(a);
        const Index first = first_[a], count = function_count(e), pairs = product_count(e);
        for (Index n = 0; n < count; ++n) {
            for (Index m = n; m < count; ++m) {
                for (Index q = 0; q < pairs; ++q) {
                    const auto right = static_cast<std::size_t>(q);
                    coulomb(first + m, first + n) +=
                        weight(p, first, products[right]) * one_center_integral(e, number(m, n), right);
                }
                for (Index l = 0; l < count; ++l) {
                    for (Index o = 0; o < count; ++o) {
                        const Real integral = one_center_integral(e, number(m, l), number(n, o));
                        for (std::size_t s = 0; s < 2; ++s) {
                            exchange[s](first + m, first + n) += spin[s](first + l, first + o) * integral;
                        }
                    }
                }
            }
        }
    }
    for (const Pair& pair : pairs_) {
        const Element<Real>&ea = element(pair.a), &eb = element(pair.b);
        const Index fa = first_[pair.a], fb = first_[pair.b];
        const Index na = function_count(ea), nb = function_count(eb);
        const Matrix<Real>& g = pair.integrals;
        // NDO-EQ-005, the terms with the other atom.
        for (Index i = 0; i < g.rows(); ++i) {
            const auto& left = products[static_cast<std::size_t>(i)];
            const Real here = weight(p, fa, left);
            Real potential(0);
            for (Index j = 0; j < g.columns(); ++j) {
                const auto& right = products[static_cast<std::size_t>(j)];
                potential += weight(p, fb, right) * g(i, j);
                coulomb(fb + right[1], fb + right[0]) += here * g(i, j);
            }
            coulomb(fa + left[1], fa + left[0]) += potential;
        }
        // NDO-EQ-006: mu and lambda on A, nu and kappa on B.
        for (Index mu = 0; mu < na; ++mu) {
            for (Index nu = 0; nu < nb; ++nu) {
                Real sum_alpha(0), sum_beta(0);
                for (Index lambda = 0; lambda < na; ++lambda) {
                    for (Index kappa = 0; kappa < nb; ++kappa) {
                        const Real& integral = g(static_cast<Index>(number(mu, lambda)),
                                                 static_cast<Index>(number(nu, kappa)));
                        sum_alpha += alpha(fa + lambda, fb + kappa) * integral;
                        sum_beta += beta(fa + lambda, fb + kappa) * integral;
                    }
                }
                exchange[0](fb + nu, fa + mu) = sum_alpha;
                exchange[1](fb + nu, fa + mu) = sum_beta;
            }
        }
    }
    for (Matrix<Real>& part : exchange) {
        for (Index j = 0; j < k; ++j) {
            for (Index i = j; i < k; ++i) { part(i, j) = coulomb(i, j) - part(i, j); }
        }
        mirror(part);
    }
    return {std::move(exchange[0]), std::move(exchange[1])};
}

#define MAHOQC_INSTANTIATE(Real) template class Hamiltonian<Real>;
MAHOQC_NDDO_FOR_EACH_TYPE(MAHOQC_INSTANTIATE)
#undef MAHOQC_INSTANTIATE

} // namespace mahoqc::nddo
