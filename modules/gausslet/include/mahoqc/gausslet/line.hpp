#pragma once
#include "mahoqc/gausslet/ball.hpp"

#include <array>

// Evaluator infrastructure, docs/design/gausslet.md, "Evaluator".

namespace mahoqc::gausslet {

// Absolute numerical budgets in the units of docs/verification/gausslet.md,
// "Precision and tolerances": a^(r+1/2) for derivative r, a^(-1/2) for the
// area, a^(-m-1/2) for moment m, none for the row of the metric.
template <RealScalar Real> struct Budgets {
    std::array<Real, 3> point;
    Real area, moment, metric;
};

// Queries admitted by the certificate: |j| <= sites and |t| <= extent * a.
struct Domain {
    Index sites = 0, extent = 0;
};

// One final function and its translates at a destination, GLT-EQ-003. Everything
// is owned. The accepted moment orders are those of `weighted`.
template <RealScalar Real> struct Line {
    Stored<Real> spacing; // a in bohr
    Amplitudes<Real> expansion;
    std::vector<Real> weighted; // bound of the preparation error in the norms of order 0, 1, ...
    FineOverlaps<Real> fine;
    GramRow<Real> metric;
    Budgets<Real> budgets;
    Domain domain;
};

template <RealScalar Real> struct Evaluation {
    Stored<Real> value, first, second;
};

namespace detail {

// Constants of one line in units of the final spacing: phi(x) = sqrt(a) G_0(xa)
// is a sum of taps times A exp(-y^2/2) with y = (x 3^R - n)/rho.
template <RealScalar Real> struct Shape {
    Index stride;
    Ball<Real> rho, step, sigma; // step 3^-R, sigma = rho step
    Ball<Real> amplitude, area;  // of one primitive; area is its integral

    explicit Shape(const Amplitudes<Real>& line) : stride(power_of_three(line.stages)) {
        using B = Ball<Real>;
        check_width(line.width);
        rho = B::integer(line.width.numerator) / B::integer(line.width.denominator);
        step = B::integer(1) / B::integer(stride);
        sigma = rho * step;
        amplitude = B::integer(1) / root(root(B::pi() * sigma * sigma));
        area = root(B::integer(2) * root(B::pi()) * sigma);
    }
};

template <RealScalar Real> void charge(Ball<Real>& x, const Ball<Real>& bound) {
    x = widen(x, bound.upper());
}

template <RealScalar Real> Ball<Real> tap(const Amplitudes<Real>& line, Index n) {
    const Index i = n - line.taps.first;
    if (i < 0 || i >= size(line.taps.values.size()))
        return Ball<Real>();
    const auto k = static_cast<std::size_t>(i);
    return Ball<Real>(line.taps.values[k], line.storage[k]);
}

// Values of P_r(y) exp(-y^2/2), y = (f - k)/rho, for |k| <= reach and one
// offset |f| <= 33/64 (a half and its rounding), with P = 1, -y, y^2 - 1.
// `tail` bounds the sum over all other k for each r, since |P_r(y)| <= 1 + y^2;
// `ratio` bounds the successive ratios of its majorant.
template <RealScalar Real> struct Kernel {
    Index reach = 0;
    std::array<std::vector<Ball<Real>>, 3> rows;
    Real tail, ratio;
    bool limited = false; // the fine table ended before the cut
};

// The part without f is the square of the certified overlap S_k, GLT-EQ-101;
// one exponential of f and its powers give the rest. The rest begins below
// `cut`; where the fine table ends before that, below `loose`, or it fails.
template <RealScalar Real>
Kernel<Real> kernel(const Shape<Real>& shape, const FineOverlaps<Real>& fine, const Ball<Real>& f,
                    const Real& cut, const Real& loose) {
    using B = Ball<Real>;
    const B one(Real(1)), edge(Real(33) / 64), square = shape.rho * shape.rho;
    if (!(f.upper() <= edge.value))
        throw Error(ErrorKind::internal_error, "Kernel offset");
    const auto center = [&](Index k) -> B {
        const auto i = static_cast<std::size_t>(k);
        const B s(fine.values[i], fine.radii[i]);
        return s * s;
    };
    // (1 + (k/rho)^2) exp(-k^2/(2 rho^2) + |f| k/rho^2) is above both signs of k.
    const B widest = exponential(edge / square);
    B power = one, last, next = one;
    Kernel<Real> result;
    const Index end = size(fine.values.size());
    for (Index k = 1;; ++k) {
        result.limited = k >= end;
        if (result.limited) {
            --k; // the last two majorants again
        } else {
            power = power * widest;
            last = std::move(next);
            next = (one + B::integer(k * k) / square) * center(k) * power;
        }
        const Real ratio = k < 3 ? Real(1) : (next / last).upper();
        if (!(last.upper() < (result.limited ? loose : cut)) || !(ratio < Real(1) / 4)) {
            if (result.limited)
                throw Error(ErrorKind::numerical_failure, "Kernel beyond the fine table");
            continue;
        }
        result.reach = k - 2;
        result.tail = outward(Real(4 * last.upper()), 1); // both sides
        result.ratio = ratio;
        break;
    }
    const std::size_t count = static_cast<std::size_t>(2 * result.reach + 1);
    std::vector<B> gaussian(count);
    const B front = exponential(-(f * f / (square * B::integer(2))));
    const std::array<B, 2> step{exponential(f / square), exponential(-(f / square))};
    std::array<B, 2> factor{front, front};
    for (Index k = 0; k <= result.reach; ++k) {
        const B g = center(k);
        gaussian[static_cast<std::size_t>(result.reach + k)] = g * factor[0];
        gaussian[static_cast<std::size_t>(result.reach - k)] = g * factor[1];
        for (std::size_t side = 0; side < 2; ++side)
            factor[side] = factor[side] * step[side];
    }
    for (Index k = -result.reach; k <= result.reach; ++k) {
        const B& g = gaussian[static_cast<std::size_t>(k + result.reach)];
        const B y = (f - B::integer(k)) / shape.rho;
        result.rows[0].push_back(g);
        result.rows[1].push_back(-(y * g));
        result.rows[2].push_back((y * y - one) * g);
    }
    return result;
}

// Exact conversion of a small integral value.
template <RealScalar Real> Index to_index(const Real& x) {
    Real rest = math::abs(x);
    Index bit = Index(1) << 40, result = 0;
    if (!(rest < math::from_integer<Real>(bit)))
        throw Error(ErrorKind::unsupported, "Fine position range");
    for (; bit > 0; bit /= 2)
        if (const Real part = math::from_integer<Real>(bit); rest >= part) {
            rest -= part;
            result += bit;
        }
    return x < 0 ? -result : result;
}

// Largest stored tap with its radius.
template <RealScalar Real> Real peak(const Amplitudes<Real>& line) {
    Real result(0);
    for (Index n = 0; n <= -line.taps.first; ++n)
        result = std::max(result, tap(line, n).upper());
    return result;
}

// phi^(r) at the fine position center + f; the preparation error is not yet in.
template <RealScalar Real>
Ball<Real> expand(const Amplitudes<Real>& line, const Kernel<Real>& k, Index center, int r,
                  const Real& largest) {
    const auto& row = k.rows[static_cast<std::size_t>(r)];
    const Ball<Real> sum = total<Real>(0, 2 * k.reach + 1, [&](Index i) -> Ball<Real> {
        const Index n = center + i - k.reach;
        return n < line.taps.first || n > -line.taps.first
                   ? Ball<Real>()
                   : tap(line, n) * row[static_cast<std::size_t>(i)];
    });
    return widen(sum, outward(Real(largest * k.tail), 1));
}

// Nearest fine site and the offset from it, at most about one half.
template <RealScalar Real> struct Offset {
    Index center;
    Ball<Real> rest;
};

// stride D/A for D = t - ja: the rounded position y and both residuals,
// (D - quotient A)/A and stride quotient - y. No digit of them is dropped.
template <RealScalar Real>
Offset<Real> locate(const Ball<Real>& a, Index sites, Index j, const Real& t) {
    using B = Ball<Real>;
    const B d = B(t) - B::integer(j) * a, stride = B::integer(sites);
    const Real quotient = d.value / a.value, y = quotient * stride.value;
    B rest = B::residual(Real(-quotient), a.value, d.value);
    if (d.radius != 0 || a.radius != 0) {
        const B inherited = B(d.radius) + absolute(B(quotient)) * B(a.radius);
        rest = widen(rest, inherited.upper());
    }
    const Real below = math::floor(y);
    const Real site = y - below < Real(1) / 2 ? below : Real(below + 1);
    B f = B(y) - B(site) + (rest / a * stride + B::residual(quotient, stride.value, Real(-y)));
    // The small terms may cross the middle between two sites.
    const Real over = math::floor(Real(f.value + Real(1) / 2));
    f = f - B(over);
    return {add(to_index(site), to_index(over)), f};
}

template <RealScalar Real>
Stored<Real> settle(const Ball<Real>& scaled, const Ball<Real>& unit, const Real& budget,
                    const char* reason) {
    const Ball<Real> result = scaled * unit;
    // Radius in scaled units, by a lower bound of the positive unit.
    const Ball<Real> limit = Ball<Real>(budget) * unit;
    if (!(result.radius <= limit.value - limit.radius))
        throw Error(ErrorKind::numerical_failure, reason);
    return {result.value, result.radius};
}

template <RealScalar Real> void admit(const Line<Real>& line, Index site) {
    if (site < -line.domain.sites || site > line.domain.sites)
        throw Error(ErrorKind::unsupported, "Site outside the certificate");
}

// Double factorial (m-1)!! times rho^m, plus one: a bound of the mean of
// ((|n| + rho|v|)/(1+|n|))^m over the unit normal v.
template <RealScalar Real> Ball<Real> weighted_mean(const Shape<Real>& shape, int m) {
    Ball<Real> result(Real(1));
    for (int k = 1; k <= m; ++k)
        result = result * shape.rho *
                 (k < m && k % 2 ? Ball<Real>::integer(m - k) : Ball<Real>::integer(1));
    return result + Ball<Real>::integer(1);
}

// GLT-EQ-104, differentiated m times at zero.
// Moment in units a^(m+1/2). Physical area of the primitive for order zero,
// then integration by parts; the tap multiplies first to limit the range.
template <RealScalar Real> Ball<Real> centered_moment(const Line<Real>& line, int m) {
    using B = Ball<Real>;
    const Shape<Real> shape(line.expansion);
    const auto& taps = line.expansion.taps;
    const B variance = shape.sigma * shape.sigma;
    const B sum = total<Real>(taps.first, size(taps.values.size()), [&](Index n) {
        const B center = B::integer(n) * shape.step;
        B before, now = tap(line.expansion, n);
        for (int k = 0; k < m; ++k) {
            B next = center * now;
            if (k > 0)
                next = next + B::integer(k) * variance * before;
            before = std::move(now);
            now = std::move(next);
        }
        return now;
    });
    const B error = B(line.weighted[static_cast<std::size_t>(m)]) * weighted_mean(shape, m) *
                    power(shape.step, m) * shape.area;
    return widen(sum * shape.area, error.upper());
}

} // namespace detail

// Join a transferred expansion, its weighted preparation bounds and the fine
// table. The metric is formed here and must meet its budget.
template <RealScalar Real>
Line<Real> assemble(const Stored<Real>& spacing, Amplitudes<Real> expansion,
                    std::vector<Real> weighted, const FineTable& table,
                    const Budgets<Real>& budgets, Domain domain) {
    const auto refuse = [](bool bad, const char* reason) {
        if (bad)
            throw Error(ErrorKind::invalid_input, reason);
    };
    refuse(!math::is_finite(spacing.value) || !(spacing.error >= 0) ||
               !(spacing.value > spacing.error),
           "Invalid spacing");
    for (const Real& x : {budgets.point[0], budgets.point[1], budgets.point[2], budgets.area,
                          budgets.moment, budgets.metric})
        refuse(!(x > 0) || !math::is_finite(x), "Invalid budget");
    refuse(domain.sites < 0 || domain.extent < 0, "Invalid domain");
    if (domain.sites > 4096 || domain.extent > 4096)
        throw Error(ErrorKind::unsupported, "Domain limit");
    // The weights grow with the order, so valid bounds do not decrease.
    refuse(weighted.empty() || !(expansion.preparation >= weighted[0]), "Invalid weighted bounds");
    for (std::size_t m = 0; m < weighted.size(); ++m)
        refuse(!math::is_finite(weighted[m]) || !(weighted[m] >= weighted[m ? m - 1 : 0]),
               "Invalid weighted bounds");
    weighted[0] = expansion.preparation; // the same bound, widened on receipt
    Line<Real> line;
    line.fine = receive_fine<Real>(table, expansion.width);
    line.metric = gram_row(expansion, line.fine, budgets.metric);
    line.spacing = spacing;
    line.expansion = std::move(expansion);
    line.weighted = std::move(weighted);
    line.budgets = budgets;
    line.domain = domain;
    return line;
}

// Value and two physical derivatives of G_j at t, GLT-EQ-001 and GLT-EQ-003.
template <RealScalar Real>
Evaluation<Real> evaluate(const Line<Real>& line, Index j, const Real& t) {
    using B = Ball<Real>;
    if (!math::is_finite(t))
        throw Error(ErrorKind::invalid_input, "Nonfinite position");
    detail::admit(line, j);
    const B a(line.spacing), one = B::integer(1);
    const Real edge = math::from_integer<Real>(line.domain.extent) * (a.value - a.radius);
    if (!(math::abs(t) <= edge))
        throw Error(ErrorKind::unsupported, "Position outside the certificate");
    const detail::Shape<Real> shape(line.expansion);
    auto [center, f] = detail::locate(a, shape.stride, j, t);
    // The common offset error moves the whole function, not each primitive.
    const Real shift = f.radius;
    f.radius = Real(0);
    const Real cut = scalar_traits<Real>::epsilon() / 16;
    const detail::Kernel<Real> k = detail::kernel(shape, line.fine, f, cut, cut);
    const Real largest = detail::peak(line.expansion);
    // One-norm of all exact taps: a bound of the sum for every |P_r| exp <= 1.
    const B norm = detail::total<Real>(
        line.expansion.taps.first, detail::size(line.expansion.taps.values.size()),
        [&](Index n) { return absolute(detail::tap(line.expansion, n)); });
    std::array<B, 3> sums;
    for (int r = 0; r < 3; ++r)
        sums[static_cast<std::size_t>(r)] = detail::expand(line.expansion, k, center, r, largest);
    const auto settle = [&](int r) -> Stored<Real> {
        const auto i = static_cast<std::size_t>(r);
        B sum = sums[i];
        if (shift != 0) {
            // Taylor remainder in y: next derivative at the center, then the
            // supremum of the one after, at most three for orders two to four.
            const B move = B(shift) / shape.rho;
            const B next = r < 2 ? B(sums[i + 1].upper()) : B(Real(2 * norm.upper()));
            sum = widen(sum, Real((move * (next + B(Real(3 * norm.upper())) * move)).upper()));
        }
        // |P_r| exp(-y^2/2) <= 1 times the one-norm of the preparation error.
        sum = widen(sum, line.weighted[0]);
        const B unit = one / (detail::power(a, r) * root(a));
        return detail::settle(sum * shape.amplitude / detail::power(shape.sigma, r), unit,
                              line.budgets.point[i], "Point budget");
    };
    return {settle(0), settle(1), settle(2)};
}

// Integral of (t - ja)^m G_j, GLT-EQ-004. Odd orders are summed, not set to zero.
template <RealScalar Real> Stored<Real> moment(const Line<Real>& line, Index j, int m) {
    if (m < 0)
        throw Error(ErrorKind::invalid_input, "Negative moment order");
    detail::admit(line, j);
    if (detail::size(line.weighted.size()) <= m)
        throw Error(ErrorKind::unsupported, "Moment order outside the certificate");
    const Ball<Real> a(line.spacing);
    return detail::settle(detail::centered_moment(line, m), detail::power(a, m) * root(a),
                          m ? line.budgets.moment : line.budgets.area, "Moment budget");
}

// Signed area, not a norm.
template <RealScalar Real> Stored<Real> integral(const Line<Real>& line, Index j) {
    return moment(line, j, 0);
}

// Metric of the represented pair from the certified row, independent of a.
template <RealScalar Real> Stored<Real> overlap(const Line<Real>& line, Index j, Index l) {
    detail::admit(line, j);
    detail::admit(line, l);
    return overlap(line.metric, j, l);
}

} // namespace mahoqc::gausslet
