#include "mahoqc/cc/diagnostics.hpp"

#include "kernel.hpp"
#include "solver.hpp"

#include <algorithm>
#include <type_traits>

namespace mahoqc::cc {
namespace {

template <RealScalar Real, typename Form>
AmplitudeSummary<Real> summary(const Form& form, const Amplitudes<Real>& t,
                               const ScfReference<Real>& reference, Index count) {
    std::array<std::vector<detail::Position>, 2> largest; // singles, doubles
    const auto size = [&](const detail::Position& p) -> Real {
        return math::abs(detail::element(t, p));
    };
    form.for_each([&](const detail::Position& p) {
        const Real x = size(p);
        detail::finite(x, "amplitude");
        auto& list = largest[p.single ? 0 : 1];
        if (x == Real(0)) {
            return;
        }
        list.insert(
            std::ranges::find_if(list, [&](const detail::Position& q) { return size(q) < x; }), p);
        if (std::ssize(list) > count) {
            list.pop_back();
        }
    });
    const auto part = [&](bool singles) -> Real {
        return detail::norm<Real>(form, [&](const detail::Position& p) -> Real {
            return p.single == singles ? detail::element(t, p) : Real(0);
        });
    };
    // The number of an active orbital, the occupied ones first.
    const auto number = [&](Spin s, Index p) {
        return reference.orbitals[s == Spin::alpha ? 0 : 1].active[static_cast<std::size_t>(p)];
    };
    AmplitudeSummary<Real> out{part(true), part(false), {}, {}};
    for (const auto& p : largest[0]) {
        const auto [o, v] = t.counts(p.sigma);
        out.singles.push_back({p.sigma, number(p.sigma, p.offset / v),
                               number(p.sigma, o + p.offset % v), detail::element(t, p)});
    }
    for (const auto& p : largest[1]) {
        const auto [os, vs] = t.counts(p.sigma);
        const auto [ou, vu] = t.counts(p.tau);
        const Index a = p.offset % vs, b = p.offset / vs % vu, ij = p.offset / vs / vu;
        out.doubles.push_back({{p.sigma, p.tau},
                               {number(p.sigma, ij % os), number(p.tau, ij / os)},
                               {number(p.sigma, os + a), number(p.tau, ou + b)},
                               detail::element(t, p)});
    }
    return out;
}

} // namespace

template <RealScalar Real>
AmplitudeSummary<Real> summarize(const Amplitudes<Real>& t, const ScfReference<Real>& reference,
                                 Index count) {
    const auto& space = reference.space;
    detail::require(count >= 0 && t.closed_shell() == space.closed_shell,
                    "cc diagnostics: another form of the amplitudes");
    for (const Spin s : {Spin::alpha, Spin::beta}) {
        const auto have = t.counts(s), want = space.spin(s).counts();
        detail::require(have.occupied == want.occupied && have.virtuals == want.virtuals &&
                            std::ssize(reference.orbitals[s == Spin::alpha ? 0 : 1].active) ==
                                want.occupied + want.virtuals,
                        "cc diagnostics: another number of orbitals");
    }
    // The blocks can be replaced through their references; counts() cannot.
    for (const auto& [s, u] : detail::kernel::held_pairs) {
        if (t.closed_shell() && s == u) {
            continue;
        }
        const auto [os, vs] = t.counts(s);
        const auto [ou, vu] = t.counts(u);
        const auto &one = t.singles(s), &two = t.singles(u);
        const auto& d = t.doubles(s, u);
        detail::require(one.rows() == vs && one.columns() == os && two.rows() == vu &&
                            two.columns() == ou && d.dimension(0) == vs && d.dimension(1) == vu &&
                            d.dimension(2) == os && d.dimension(3) == ou,
                        "cc diagnostics: shape of the amplitudes");
    }
    return t.closed_shell() ? summary(detail::ClosedShell<Real>(space), t, reference, count)
                            : summary(detail::SpinBlocks<Real>(space), t, reference, count);
}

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
    template std::optional<Real> t1_diagnostic(const Amplitudes<Real>&, scf::Method);              \
    template AmplitudeSummary<Real> summarize(const Amplitudes<Real>&, const ScfReference<Real>&,  \
                                              Index);

MAHOQC_CC_DIAGNOSTICS(std::type_identity_t<Binary32>)
MAHOQC_CC_DIAGNOSTICS(std::type_identity_t<Binary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_DIAGNOSTICS(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_DIAGNOSTICS(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc
