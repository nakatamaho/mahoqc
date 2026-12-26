#ifndef MAHOQC_CI_ANGULAR_HPP
#define MAHOQC_CI_ANGULAR_HPP

#include "mahoqc/ci/solver.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"

#include <bit>
#include <limits>

namespace mahoqc::ci::detail {

// CI-EQ-012: bracket the nearest admissible *value*, not the nearest
// integer to a square root. Keep even the comparisons in the working type.
template <RealScalar R> R angular_square(Index n, bool atomic) {
    const R x = math::from_integer<R>(n);
    return x * (x + R(atomic ? 1 : 0));
}

template <RealScalar R> Index nearest(const R& value, bool atomic) {
    if (!math::is_finite(value))
        throw Error(ErrorKind::numerical_failure, "ci: nonfinite angular value");
    Index lo = 0, hi = 1;
    while (angular_square<R>(hi, atomic) < value) {
        if (hi > std::numeric_limits<Index>::max() / 2)
            throw Error(ErrorKind::unsupported, "ci: angular number outside index range");
        hi *= 2;
    }
    while (hi - lo > 1) {
        const Index mid = lo + (hi - lo) / 2;
        if (angular_square<R>(mid, atomic) < value)
            lo = mid;
        else
            hi = mid;
    }
    return value - angular_square<R>(lo, atomic) <= angular_square<R>(hi, atomic) - value ? lo : hi;
}

// Expand the target character as a product of the coordinate characters.
// Each bit of the result is the character under one coordinate reflection.
template <RealScalar R> unsigned reflections(const AngularRoute<R>& route, LabelCode target) {
    const auto& c = route.coordinate_codes;
    for (unsigned mask = 0; mask < (route.inversion ? 8U : 4U); ++mask) {
        LabelCode code = 0;
        for (std::size_t i = 0; i < 3; ++i)
            if (mask & (1U << i))
                code ^= c[i];
        if (code == target)
            return mask;
    }
    throw Error(ErrorKind::internal_error, "ci: missing frame character");
}

template <RealScalar R>
AngularLabel<R> angular_label(const AngularRoute<R>& route, LabelCode code, const R& v, bool cut,
                              const R& rho = R(0)) {
    if (!math::is_finite(v) || v < 0)
        throw Error(ErrorKind::numerical_failure, "ci: invalid angular norm");
    AngularLabel<R> result{v, {}, {}};
    if (cut || route.tolerance >= R(1) / 4 || !(rho <= route.tolerance))
        return result;
    const Index n = nearest(v, route.atomic);
    if (math::abs<R>(v - angular_square<R>(n, route.atomic)) > route.tolerance)
        return result;
    const unsigned mask = reflections(route, code);
    const auto inconsistent = [&](const char* check) {
        throw Error(ErrorKind::numerical_failure,
                    std::string("ci: inconsistent ") + check + " code=" + std::to_string(code) +
                        " value=" + format_decimal(v) + " number=" + std::to_string(n));
    };
    std::string name;
    if (route.atomic) {
        // CI-EQ-119: the only zero multiplicities are L=0 on B and L=1 on A.
        const bool symmetric = mask == 0 || mask == 7;
        if ((n == 0 && !symmetric) || (n == 1 && symmetric))
            inconsistent("D2 multiplicity");
        name = n < 8 ? std::string(1, "SPDFGHIK"[n]) : "L" + std::to_string(n);
    } else {
        if (std::popcount(mask & 3U) % 2 != n % 2)
            inconsistent("axial C2");
        constexpr const char* names[]{"sigma", "pi", "delta", "phi"};
        name = n < 4 ? names[n] : "m" + std::to_string(n);
    }
    if (route.inversion)
        name += std::popcount(mask) % 2 ? "_u" : "_g";
    if (!route.atomic && n == 0)
        name += mask & 2U ? '-' : '+';
    result.quantum_number = n;
    result.name = std::move(name);
    return result;
}

// CI-EQ-010/011/013. The reverse action is minus the adjoint. Form the
// Gram matrix one column at a time, never retaining a cluster of images.
template <RealScalar R> class Images {
  public:
    Images(const CiSpace& space, const Replacements& tables, const AngularRoute<R>& route)
        : space_(space), tables_(tables), route_(route) {
        for (const auto& g : route.generators)
            spaces_.emplace_back(space.alpha(), space.beta(), space.model(), space.twice_spin(),
                                 space.target() ^ g.code);
    }

    AngularLabel<R> label(linalg::ConstVectorView<R> x, bool cut) const {
        R value(0);
        linalg::Vector<R> action(x.size()), back(x.size());
        for (std::size_t k = 0; k < spaces_.size(); ++k) {
            const auto& to = spaces_[k];
            linalg::Vector<R> y(to.dimension());
            const auto& a = route_.generators[k].matrix;
            apply_one_body<R>(space_, to, tables_, a, x, y.view());
            for (Index i = 0; i < y.size(); ++i)
                value += y(i) * y(i);
            apply_one_body<R>(to, space_, tables_, a, y.view(), back.view());
            for (Index i = 0; i < x.size(); ++i)
                action(i) -= back(i);
        }
        // Test the sum in the full source block, not its cluster projection.
        const R rho = linalg::eigen_residual<R>(x, value, action.view());
        return angular_label(route_, space_.target(), value, cut, rho);
    }

    void gram(linalg::ConstMatrixView<R> x, linalg::MatrixView<R> projected) const {
        linalg::Vector<R> back(space_.dimension());
        for (std::size_t k = 0; k < spaces_.size(); ++k) {
            const auto& to = spaces_[k];
            const auto& a = route_.generators[k].matrix;
            linalg::Vector<R> y(to.dimension());
            for (Index j = 0; j < x.columns(); ++j) {
                apply_one_body<R>(space_, to, tables_, a, x.column(j), y.view());
                apply_one_body<R>(to, space_, tables_, a, y.view(), back.view());
                for (Index i = j; i < x.columns(); ++i)
                    for (Index p = 0; p < x.rows(); ++p)
                        projected(i, j) -= x(p, i) * back(p);
            }
        }
    }

  private:
    const CiSpace& space_;
    const Replacements& tables_;
    const AngularRoute<R>& route_;
    std::vector<CiSpace> spaces_;
};
} // namespace mahoqc::ci::detail
#endif
