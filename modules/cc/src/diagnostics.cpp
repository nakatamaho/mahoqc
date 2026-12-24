#include "mahoqc/cc/diagnostics.hpp"

#include "kernel.hpp"

#include <type_traits>

namespace mahoqc::cc {

template <RealScalar Real>
std::optional<Real> t1_diagnostic(const Amplitudes<Real>& t, scf::Method method) {
    using namespace detail::kernel;
    if (method != scf::Method::rhf) {
        detail::require(!t.closed_shell(), "cc diagnostics: closed shell without RHF");
        return {};
    }
    const auto [o, v] = t.counts(Spin::alpha);
    const auto [ob, vb] = t.counts(Spin::beta);
    detail::require(o == ob && v == vb, "cc diagnostics: the spins of RHF differ");
    // The matrices can be replaced through their references; counts() cannot.
    for (const Spin s : spins) {
        if (s == Spin::beta && t.closed_shell()) {
            continue;
        }
        const auto& m = t.singles(s);
        detail::require(m.rows() == v && m.columns() == o, "cc diagnostics: shape of the singles");
    }
    if (o == 0) {
        return {};
    }
    const Index sets = t.closed_shell() ? 1 : 2;
    const auto each = [&](auto&& action) {
        for (const Spin s : spins) {
            if (s == Spin::beta && t.closed_shell()) {
                continue;
            }
            const auto& m = t.singles(s);
            for (Index i = 0; i < m.columns(); ++i) {
                for (Index a = 0; a < m.rows(); ++a) {
                    action(m(a, i));
                }
            }
        }
    };
    Real largest(0), sum(0);
    each([&](const Real& x) {
        finite(x, "singles amplitude");
        largest = math::max(largest, Real(math::abs(x)));
    });
    if (largest == Real(0)) {
        return largest;
    }
    each([&](const Real& x) {
        const Real y = x / largest;
        sum += y * y;
    });
    const Index electrons = detail::product(2, o);
    const Real result =
        largest *
        math::sqrt(Real(sum / math::from_integer<Real>(detail::product(sets, electrons))));
    finite(result, "T1 diagnostic");
    return result;
}

#define MAHOQC_CC_DIAGNOSTICS(Real)                                                                \
    template std::optional<Real> t1_diagnostic(const Amplitudes<Real>&, scf::Method);

MAHOQC_CC_DIAGNOSTICS(std::type_identity_t<Binary32>)
MAHOQC_CC_DIAGNOSTICS(std::type_identity_t<Binary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_DIAGNOSTICS(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_DIAGNOSTICS(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc
