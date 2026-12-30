#include "mahoqc/cc/forbidden.hpp"

#include "solver.hpp"

#include "mahoqc/posthf/rank.hpp"

#include <algorithm>
#include <type_traits>

namespace mahoqc::cc {
namespace {

using posthf::RankStatus;

void fits(bool ok) { detail::require(ok, "cc forbidden amplitudes: inconsistent data"); }

// Whether four species have rank zero. The ranks are kept by posthf, one for each
// multiset of species that occurs.
template <RealScalar Real> class ZeroRank {
  public:
    explicit ZeroRank(const WorkingGroup<Real>& group) : ranks_(group.adapted, group.catalogue) {
        resolved(ranks_.status());
    }
    bool operator()(const posthf::Quartet& q) {
        const auto decision = ranks_(q);
        resolved(decision.status);
        return decision.rank == 0;
    }

  private:
    static void resolved(RankStatus status) {
        fits(status != RankStatus::inconsistent);
        if (status == RankStatus::product_range || status == RankStatus::sum_range) {
            throw Error(ErrorKind::unsupported, "CCSD invariant rank out of range");
        }
        if (status != RankStatus::resolved) {
            throw Error(ErrorKind::numerical_failure, "CCSD invariant rank is not resolved");
        }
    }

    posthf::InvariantRanks<Real> ranks_;
};

template <RealScalar Real, typename Form>
ForbiddenAmplitudes<Real> measure(const Form& form, const Amplitudes<Real>& t,
                                  const ScfReference<Real>& reference,
                                  const WorkingGroup<Real>& group) {
    // The species of the active orbitals, the occupied ones first.
    std::array<std::vector<std::size_t>, 2> species;
    for (std::size_t s = 0; s < 2; ++s) {
        const auto& orbitals = reference.orbitals[s];
        fits(std::ssize(orbitals.labels) == orbitals.energies.size());
        const auto [o, v] = t.counts(s == 0 ? Spin::alpha : Spin::beta);
        fits(std::ssize(orbitals.active) == o + v);
        for (const Index p : orbitals.active) {
            fits(p >= 0 && p < orbitals.energies.size());
            species[s].push_back(orbitals.labels[static_cast<std::size_t>(p)].species);
            fits(species[s].back() < group.adapted->blocks.size());
        }
    }
    const auto of = [&](Spin s, Index p) {
        return species[s == Spin::alpha ? 0 : 1][static_cast<std::size_t>(p)];
    };
    ZeroRank<Real> zero(group);
    const auto forbidden = [&](const detail::Position& p) -> bool {
        const auto [os, vs] = t.counts(p.sigma);
        if (p.single) {
            return of(p.sigma, os + p.offset % vs) != of(p.sigma, p.offset / vs);
        }
        const auto [ou, vu] = t.counts(p.tau);
        const Index a = p.offset % vs, b = p.offset / vs % vu, ij = p.offset / vs / vu;
        return zero(
            {of(p.sigma, ij % os), of(p.tau, ij / os), of(p.sigma, os + a), of(p.tau, ou + b)});
    };
    // The exchange of the particles leaves the rank of a double unchanged, so that a
    // selection keeps the weights of the form.
    form.for_each([&](const detail::Position& p) {
        detail::finite(Real(detail::element(t, p)), "amplitude");
    });
    const auto selected = [&](bool singles) -> Real {
        return detail::norm<Real>(form, [&](const detail::Position& p) -> Real {
            return p.single == singles && forbidden(p) ? detail::element(t, p) : Real(0);
        });
    };
    const Real all = detail::norm<Real>(
        form, [&](const detail::Position& p) -> Real { return detail::element(t, p); });
    const Real rough = Real(8) * math::sqrt(scalar_traits<Real>::epsilon());
    return {selected(true), selected(false), Real(rough * math::max(Real(1), all))};
}

// `kind` follows the class in the error texts.
template <RealScalar Real>
std::optional<ForbiddenAmplitudes<Real>>
checked(const Amplitudes<Real>& t, const ScfReference<Real>& reference,
        const WorkingGroup<Real>& group, const std::string& kind) {
    fits(bool(group.adapted) == bool(group.catalogue) &&
         t.closed_shell() == reference.space.closed_shell);
    for (const Spin s : {Spin::alpha, Spin::beta}) {
        const auto have = t.counts(s), want = reference.space.spin(s).counts();
        fits(have.occupied == want.occupied && have.virtuals == want.virtuals);
    }
    if (!group.adapted) {
        fits(reference.orbitals[0].labels.empty() && reference.orbitals[1].labels.empty());
        return {};
    }
    const auto out = t.closed_shell()
                         ? measure(detail::ClosedShell<Real>(reference.space), t, reference, group)
                         : measure(detail::SpinBlocks<Real>(reference.space), t, reference, group);
    const auto demand = [&](const Real& value, const char* which) {
        if (!(value <= out.limit)) {
            throw Error(ErrorKind::numerical_failure,
                        std::string("CCSD norm of the forbidden ") + which + kind + " " +
                            format_decimal(value) + " must be at most " +
                            format_decimal(out.limit));
        }
    };
    demand(out.singles, "singles");
    demand(out.doubles, "doubles");
    return out;
}

} // namespace

template <RealScalar Real>
std::optional<ForbiddenAmplitudes<Real>> check_forbidden(const Amplitudes<Real>& t,
                                                         const ScfReference<Real>& reference,
                                                         const WorkingGroup<Real>& group) {
    return checked(t, reference, group, "");
}
template <RealScalar Real>
std::optional<ForbiddenAmplitudes<Real>>
check_forbidden_multipliers(const Amplitudes<Real>& multipliers,
                            const ScfReference<Real>& reference, const WorkingGroup<Real>& group) {
    return checked(multipliers, reference, group, " multipliers");
}

#define MAHOQC_CC_FORBIDDEN(Real)                                                                  \
    template std::optional<ForbiddenAmplitudes<Real>> check_forbidden(                             \
        const Amplitudes<Real>&, const ScfReference<Real>&, const WorkingGroup<Real>&);            \
    template std::optional<ForbiddenAmplitudes<Real>> check_forbidden_multipliers(                 \
        const Amplitudes<Real>&, const ScfReference<Real>&, const WorkingGroup<Real>&);

MAHOQC_CC_FORBIDDEN(std::type_identity_t<Binary32>)
MAHOQC_CC_FORBIDDEN(std::type_identity_t<Binary64>)
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CC_FORBIDDEN(std::type_identity_t<Binary128>)
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CC_FORBIDDEN(std::type_identity_t<MultiPrecision>)
#endif

} // namespace mahoqc::cc
