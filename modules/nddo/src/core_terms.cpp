#include "instantiate.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/nddo/constants.hpp"
#include "mahoqc/nddo/hamiltonian.hpp"

namespace mahoqc::nddo {

namespace {

// w_XY of MND-EQ-002 times the exponential of X.
template <RealScalar Real>
Real short_range(const Element<Real>& x, const Element<Real>& y, const Real& distance) {
    const Real value = math::exp(Real(-(x.alpha * distance)));
    const bool nitrogen_or_oxygen = x.atomic_number == 7 || x.atomic_number == 8;
    return nitrogen_or_oxygen && y.atomic_number == 1 ? Real(distance * value) : value;
}

} // namespace

template <RealScalar Real>
Real core_core_energy(const Element<Real>& a, const Element<Real>& b, const Real& distance,
                      const Real& coulomb) {
    const Real charges = Real(a.core_charge * b.core_charge);
    const Real bracket = Real(1) + (short_range(a, b, distance) + short_range(b, a, distance));
    Real gaussians(0); // a number of eV times angstrom
    for (const Element<Real>* x : {&a, &b}) {
        for (const typename Element<Real>::Gaussian& term : x->gaussians) {
            const Real shift = distance - term.c;
            gaussians += term.a * math::exp(Real(-(term.b * shift * shift)));
        }
    }
    const Real hartree = parse_decimal<Real>(mndo1977.hartree_in_electronvolt);
    return charges * (coulomb * bracket + gaussians / (distance * hartree));
}

#define MAHOQC_INSTANTIATE(Real)                                                                  \
    template Real core_core_energy<Real>(const Element<Real>&, const Element<Real>&, const Real&, \
                                         const Real&);
MAHOQC_NDDO_FOR_EACH_TYPE(MAHOQC_INSTANTIATE)
#undef MAHOQC_INSTANTIATE

} // namespace mahoqc::nddo
