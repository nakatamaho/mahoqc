#pragma once
#include "mahoqc/gausslet_product/operators.hpp"
#include "mahoqc/gausslet_scf/compensated_sum.hpp"
#include "mahoqc/system/elements.hpp"
#include "mahoqc/system/molecule.hpp"

#include <cstddef>
#include <string>
#include <utility>

// Fock action, energy and residual of one closed-shell determinant with the two-index
// interaction, docs/design/gausslet-rhf.md. The orbitals are the columns of a matrix with the
// order GPB-EQ-001 of the rows. They are meant to be orthonormal; errors.hpp measures it.
// Energies in hartree.

namespace mahoqc::gausslet_scf {

using gausslet::Preparation;
using gausslet_product::ProductFactors;
using gausslet_product::Workspace;

// The parts of GRH-EQ-002. Every part has its sign.
template <RealScalar Real> struct EnergyParts {
    Real nuclear;      // E_nuc
    Real one_electron; // kinetic energy and attraction
    Real kinetic;      // contained in one_electron
    Real coulomb;
    Real exchange; // negative for a nonnegative interaction

    Real total() const {
        const Real first = nuclear + one_electron;
        const Real second = first + coulomb;
        return second + exchange;
    }
};

template <RealScalar Real> struct ClosedShellFock {
    linalg::Matrix<Real> image;   // F_C c_a in column a, GRH-EQ-004
    linalg::Matrix<Real> epsilon; // c_a . F_C c_b in row a, column b, as computed
    EnergyParts<Real> energy;
};

template <RealScalar Real> struct OccupiedResidual {
    linalg::Matrix<Real> vectors; // r_a in column a
    Real norm;                    // its own error is contained in the field of the rounding
};

namespace detail {

using gausslet_product::detail::require;

template <RealScalar Real> bool overlaps(linalg::ConstMatrixView<Real> x, const Real* y, Index n) {
    return linalg::detail::ranges_overlap<Real>(x.data(), x.extent(), y, n);
}

template <RealScalar Real>
void check_orbitals(Index functions, linalg::ConstMatrixView<Real> orbitals) {
    const auto kind = ErrorKind::invalid_input;
    require(orbitals.columns() > 0, kind, "No occupied orbital");
    require(orbitals.rows() == functions, kind, "Orbitals of the wrong length");
    require(orbitals.columns() <= functions, kind, "More occupied orbitals than functions");
    for (Index a = 0; a < orbitals.columns(); ++a)
        for (Index i = 0; i < functions; ++i)
            require(math::is_finite(orbitals(i, a)), kind, "Orbital is not finite");
}

// One product after the other, in the order of the sites.
template <RealScalar Real>
Real dot(linalg::ConstVectorView<Real> x, linalg::ConstVectorView<Real> y) {
    Real sum(0);
    for (Index i = 0; i < x.size(); ++i)
        sum += x(i) * y(i);
    return sum;
}

template <RealScalar Real>
void multiply(linalg::ConstVectorView<Real> x, linalg::ConstVectorView<Real> y,
              linalg::Vector<Real>& result) {
    for (Index i = 0; i < x.size(); ++i)
        result(i) = x(i) * y(i);
}

// Without a square above the range. The relative error is at most `norm_error` if the result is
// a normal number; below, the last product adds at most the smallest normal number.
template <RealScalar Real> Real norm(linalg::ConstMatrixView<Real> x) {
    CompensatedSum<Real> sum(x.rows() * x.columns());
    Real most(0);
    for (Index a = 0; a < x.columns(); ++a)
        for (Index i = 0; i < x.rows(); ++i)
            most = math::max(most, math::abs(x(i, a)));
    if (!(most > 0))
        return most;
    for (Index a = 0; a < x.columns(); ++a)
        for (Index i = 0; i < x.rows(); ++i) {
            const Real y = x(i, a) / most;
            sum.add(y, y);
        }
    return most * math::sqrt(sum.value());
}

// 8 eps + 2 ((n + 1) eps)^2 for n elements, eps the unit roundoff,
// docs/design/gausslet-rhf.md#compensated.
template <RealScalar Real, RealScalar Work> Work norm_error(Index elements) {
    const Work unit = math::convert<Work>(Real(scalar_traits<Real>::epsilon() / 2));
    const Work q = math::from_integer<Work>(elements + 1) * unit;
    return 8 * unit + 2 * q * q;
}

// The nuclei of the plan as a neutral molecule, for GEO-EQ-004 by the code of `system`.
template <RealScalar Real, RealScalar Work>
system::Molecule<Real> molecule(const gausslet_product::ProductPlan<Real, Work>& plan) {
    io::SystemInput<Real> input;
    Index electrons = 0;
    for (std::size_t a = 0; a < plan.charges().size(); ++a) {
        io::Atom<Real> atom;
        atom.element = std::string(system::element_symbol(static_cast<int>(plan.charges()[a])));
        atom.position = plan.positions()[a];
        input.geometry.atoms.push_back(std::move(atom));
        electrons += plan.charges()[a];
    }
    input.multiplicity = 1 + electrons % 2;
    return system::make_molecule(input);
}

// GRH-EQ-002 and GRH-EQ-004. With the sign -1 for the operator. With the sign 1, factors with
// absolute elements and absolute orbitals it is the sum of absolute terms, by the same
// operations. The order of the sums is that of docs/design/gausslet-rhf.md#rounding, which
// counts them: each orbital or pair over the sites, then the orbitals or pairs a >= b with
// ascending a and b, then the parts of the energy.
template <RealScalar Real, RealScalar Work>
ClosedShellFock<Real> closed_shell(const ProductFactors<Real, Work>& factors, const Real& sign,
                                   linalg::ConstMatrixView<Real> c) {
    const gausslet_product::Interaction<Real, Work> interaction(factors);
    const Index n = factors.plan().sizes().functions, occupied = c.columns();
    check_orbitals(n, c);
    const Real nuclear = system::nuclear_repulsion_energy(molecule(factors.plan()));
    Workspace<Real> workspace(factors.plan());
    ClosedShellFock<Real> result{linalg::Matrix<Real>(n, occupied),
                                 linalg::Matrix<Real>(occupied, occupied),
                                 {nuclear, Real(0), Real(0), Real(0), Real(0)}};
    linalg::Vector<Real> charges(n), image(n), potential(n);
    auto& energy = result.energy;
    for (Index a = 0; a < occupied; ++a) {
        const linalg::VectorView<Real> f = result.image.column(a);
        gausslet_product::detail::apply_one_body(factors, sign, c.column(a), f, workspace);
        energy.one_electron += 2 * dot<Real>(c.column(a), f);
        gausslet_product::OneBody<Real, Work>(factors).kinetic(c.column(a), image, workspace);
        energy.kinetic += 2 * dot<Real>(c.column(a), image);
    }
    // Of the pairs a >= b: q^aa . V q^bb and q^ab . V q^ab.
    linalg::Matrix<Real> direct(occupied, occupied), exchange(occupied, occupied);
    for (Index a = 0; a < occupied; ++a)
        for (Index b = 0; b <= a; ++b) {
            multiply<Real>(c.column(a), c.column(b), charges);
            interaction.apply(charges, image, workspace);
            exchange(a, b) = dot<Real>(std::as_const(charges).view(), std::as_const(image).view());
            for (Index i = 0; i < n; ++i) {
                result.image(i, a) += sign * Real(c(i, b) * image(i));
                if (a != b)
                    result.image(i, b) += sign * Real(c(i, a) * image(i));
                else
                    potential(i) += 2 * image(i);
            }
            for (Index d = b; a == b && d < occupied; ++d) {
                multiply<Real>(c.column(d), c.column(d), charges);
                direct(d, b) =
                    dot<Real>(std::as_const(charges).view(), std::as_const(image).view());
            }
        }
    for (Index a = 0; a < occupied; ++a)
        for (Index b = 0; b <= a; ++b) {
            energy.coulomb += (a == b ? 2 : 4) * direct(a, b);
            energy.exchange += (a == b ? 1 : 2) * sign * exchange(a, b);
        }
    for (Index a = 0; a < occupied; ++a)
        for (Index i = 0; i < n; ++i) {
            result.image(i, a) += potential(i) * c(i, a);
            require(math::is_finite(result.image(i, a)), ErrorKind::numerical_failure,
                    "Fock action is not finite");
        }
    for (Index b = 0; b < occupied; ++b)
        for (Index a = 0; a < occupied; ++a) {
            result.epsilon(a, b) = dot<Real>(c.column(a), std::as_const(result.image).column(b));
            require(math::is_finite(result.epsilon(a, b)), ErrorKind::numerical_failure,
                    "Fock matrix is not finite");
        }
    require(math::is_finite(energy.total()) && math::is_finite(energy.kinetic),
            ErrorKind::numerical_failure, "Energy is not finite");
    return result;
}

} // namespace detail

// The operators of Coulomb and exchange for one electron in each orbital, for any vector:
// F_C = h + 2 J - K for a closed shell, GRH-EQ-004, and h + J - K for one spin orbital,
// GRH-EQ-010. A view on factors and orbitals, which must live longer and stay as they are. It
// owns the potential of the orbitals.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
class MeanField {
  public:
    MeanField(const ProductFactors<Real, Work>& factors, linalg::ConstMatrixView<Real> orbitals,
              Workspace<Real>& workspace)
        : interaction_(factors), orbitals_(orbitals),
          potential_(checked(factors, orbitals, workspace)) {
        const Index n = potential_.size();
        linalg::Vector<Real> charges(n);
        for (Index b = 0; b < orbitals.columns(); ++b)
            for (Index i = 0; i < n; ++i)
                charges(i) += orbitals(i, b) * orbitals(i, b);
        interaction_.apply(charges, potential_, workspace);
    }
    MeanField(const ProductFactors<Real, Work>&&, linalg::ConstMatrixView<Real>,
              Workspace<Real>&) = delete;

    // out = (V sum_b c_b o c_b) o in.
    void coulomb(linalg::ConstVectorView<Real> in, linalg::VectorView<Real> out,
                 const Workspace<Real>& workspace) const {
        check(in, out, workspace);
        for (Index i = 0; i < out.size(); ++i)
            out(i) = in(i)*potential_(i);
        gausslet_product::detail::check_result(out);
    }

    // out = sum_b c_b o V (c_b o in), one application of V for each orbital. It allocates two
    // vectors. For in = c_b of a single orbital every product is that of `coulomb`.
    void exchange(linalg::ConstVectorView<Real> in, linalg::VectorView<Real> out,
                  Workspace<Real>& workspace) const {
        check(in, out, workspace);
        linalg::Vector<Real> charges(in.size()), image(in.size());
        for (Index b = 0; b < orbitals_.columns(); ++b) {
            detail::multiply<Real>(orbitals_.column(b), in, charges);
            interaction_.apply(charges, image, workspace);
            for (Index i = 0; i < out.size(); ++i) {
                const Real term = orbitals_(i, b) * image(i);
                out(i) = b == 0 ? term : Real(out(i) + term);
            }
        }
        gausslet_product::detail::check_result(out);
    }

  private:
    // The number of functions, after all refusals and before any allocation.
    static Index checked(const ProductFactors<Real, Work>& factors,
                         linalg::ConstMatrixView<Real> orbitals, const Workspace<Real>& workspace) {
        const Index n = factors.plan().sizes().functions;
        detail::check_orbitals(n, orbitals);
        for (Index b = 0; b < orbitals.columns(); ++b)
            gausslet_product::detail::check_vector<Real>(n, orbitals.column(b), workspace);
        return n;
    }
    void check(linalg::ConstVectorView<Real> in, linalg::VectorView<Real> out,
               const Workspace<Real>& workspace) const {
        gausslet_product::detail::check_vectors(orbitals_.rows(), in, out, workspace);
        detail::require(!detail::overlaps<Real>(orbitals_, out.data(), out.size()),
                        ErrorKind::invalid_input, "Output and orbitals overlap");
    }

    gausslet_product::Interaction<Real, Work> interaction_;
    linalg::ConstMatrixView<Real> orbitals_;
    linalg::Vector<Real> potential_;
};

// F_C on the occupied orbitals, its matrix among them and the energy, with n (n + 1) / 2
// applications of the interaction for n orbitals. It allocates. The nuclear repulsion belongs
// to the nuclei of the plan.
template <RealScalar Real, RealScalar Work>
    requires Preparation<Work, Real>
ClosedShellFock<Real> closed_shell_fock(const ProductFactors<Real, Work>& factors,
                                        linalg::ConstMatrixView<Real> orbitals) {
    return detail::closed_shell(factors, Real(-1), orbitals);
}

// GRH-EQ-005 from the orbitals and their images.
template <RealScalar Real>
OccupiedResidual<Real> occupied_residual(linalg::ConstMatrixView<Real> orbitals,
                                         const ClosedShellFock<Real>& fock) {
    const Index n = orbitals.rows(), occupied = orbitals.columns();
    detail::check_orbitals(n, orbitals);
    detail::require(fock.image.rows() == n && fock.image.columns() == occupied &&
                        fock.epsilon.rows() == occupied && fock.epsilon.columns() == occupied,
                    ErrorKind::invalid_input, "Fock action of other orbitals");
    detail::CompensatedSum<Real>::check(n * occupied);
    OccupiedResidual<Real> result{fock.image.clone(), Real(0)};
    for (Index a = 0; a < occupied; ++a)
        for (Index b = 0; b < occupied; ++b)
            for (Index i = 0; i < n; ++i)
                result.vectors(i, a) -= orbitals(i, b) * fock.epsilon(b, a);
    for (Index a = 0; a < occupied; ++a)
        gausslet_product::detail::check_result(result.vectors.column(a));
    result.norm = detail::norm<Real>(result.vectors);
    detail::require(math::is_finite(result.norm), ErrorKind::numerical_failure,
                    "Norm of the residual is not finite");
    return result;
}

} // namespace mahoqc::gausslet_scf
