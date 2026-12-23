#pragma once
#include "mahoqc/gausslet/line.hpp"

namespace mahoqc::gausslet {

// G0 measurement tool, no interface for G1.
// Resolution and locality of phi(x) = sqrt(a) G_0(a x), x = t/a. All numbers
// are independent of the spacing.
template <RealScalar Real> struct Locality {
    Ball<Real> first, second;       // L2 norms of phi' and phi''
    Ball<Real> outside;             // squared mass at |x| >= 4
    Index radius = 0;               // least integer X with squared mass outside <= 2^-20
    Ball<Real> beyond, before;      // squared masses outside X and outside X-1
    Ball<Real> above;               // share of the Fourier squared norm at |omega| > pi/a
    Index nodes = 0, last = 0;      // intervals of the quadrature and the last tap in it
    Ball<Real> quadrature, dropped; // charges of the quadrature and of the other taps
};

namespace detail {

// Sum over n of (2 x^2)^n/(2n+1)!!, the factor of x exp(-x^2) in the error function.
template <RealScalar Real> Ball<Real> erf_series(const Ball<Real>& square) {
    using B = Ball<Real>;
    const Real eps = scalar_traits<Real>::epsilon();
    const B twice = B::integer(2) * square;
    B term(Real(1)), sum(Real(1));
    for (Index n = 1;; ++n) {
        term = term * twice / B::integer(2 * n + 1);
        // Later ratios are below 2x^2/(2n+3).
        if (2 * twice.upper() < math::from_integer<Real>(2 * n + 3) &&
            term.upper() < eps / 16 * sum.value)
            return widen(sum, Real(2 * term.upper()));
        sum = sum + term;
    }
}

// erfc(x)/2 for x >= 0 from the series of positive terms
// erf(x) = 2 x exp(-x^2)/sqrt(pi) sum_n (2 x^2)^n/(2n+1)!!.
template <RealScalar Real> Ball<Real> half_erfc(const Ball<Real>& x) {
    using B = Ball<Real>;
    const Real eps = scalar_traits<Real>::epsilon();
    const B square = x * x;
    const Index bits = Index(scalar_traits<Real>::precision());
    if (square.value - square.radius > math::from_integer<Real>(2 * bits))
        return B(Real(0), Real(eps * eps)); // erfc(x) <= exp(-x^2)
    const B gauss = exponential(-square);
    const B result = B(Real(1) / 2) - x * gauss / root(B::pi()) * erf_series(square);
    // The difference cancels for large x; erfc(x) <= exp(-x^2) is then sharper.
    const Real limit = (gauss / B::integer(2)).upper();
    return limit < result.radius ? B(Real(0), limit) : result;
}

// Integral of f over [0, 1] by n+1 Clenshaw-Curtis nodes, n even. The caller
// adds the truncation bound.
template <RealScalar Real, class F> Ball<Real> clenshaw_curtis(Index n, const F& f) {
    using B = Ball<Real>;
    const std::vector<Phase<Real>> turn = phases(B::pi() / B::integer(n), n);
    // cos(pi m/n) with the index folded into the table.
    const auto cosine = [&](Index m) -> B {
        m %= 2 * n;
        return turn[static_cast<std::size_t>(m > n ? 2 * n - m : m)].c;
    };
    return total<Real>(0, n + 1, [&](Index j) -> B {
        // Half of the usual weight, for the unit interval.
        B w = B(Real(1)) - total<Real>(1, n / 2, [&](Index k) -> B {
                  const B c = cosine(2 * j * k) / B::integer(4 * k * k - 1);
                  return 2 * k == n ? c : c + c;
              });
        w = w / B::integer(j == 0 || j == n ? 2 * n : n);
        return w * f((B(Real(1)) + turn[static_cast<std::size_t>(j)].c) / B::integer(2));
    });
}

} // namespace detail

// `tolerance` limits only the truncation of the Fourier quadrature.
template <RealScalar Real> Locality<Real> locality(const Line<Real>& line, const Real& tolerance) {
    using B = Ball<Real>;
    if (!(tolerance > 0) || !math::is_finite(tolerance))
        throw Error(ErrorKind::invalid_input, "Invalid tolerance");
    const detail::Shape<Real> shape(line.expansion);
    const Index radius = -line.expansion.taps.first, reach = detail::size(line.fine.values.size());
    const B one(Real(1)), two = B::integer(2), prepared(line.weighted[0]);
    const auto tap = [&](Index n) { return detail::tap(line.expansion, n); };
    B norm;
    for (Index n = -radius; n <= radius; ++n)
        norm = norm + absolute(tap(n));

    // A squared L2 seminorm x of the stored expansion; that of one primitive is
    // `unit`, so the exact root differs by at most the preparation error times it.
    const auto prepare = [&](const B& x, const B& unit) -> B {
        const B e = prepared * unit;
        return widen(x, (e * (two * root(B(x.upper())) + e)).upper());
    };

    Locality<Real> result;

    // <g^(r), g_k^(r)> = S_k P_r(w^2)/(2 sigma^2)^r with w^2 = k^2/(2 rho^2),
    // P_1 = 1 - w^2, P_2 = 3 - 6 w^2 + w^4.
    std::array<B, 2> derivative;
    const B width = two * shape.rho * shape.rho;
    for (Index k = 1 - reach; k < reach; ++k) {
        const std::size_t i = static_cast<std::size_t>(k < 0 ? -k : k);
        const B s(line.fine.values[i], line.fine.radii[i]), w = B::integer(k * k) / width;
        const B pairs = detail::total<Real>(-radius, 2 * radius + 1,
                                            [&](Index n) -> B { return tap(n) * tap(n + k); });
        derivative[0] = derivative[0] + pairs * s * (one - w);
        derivative[1] = derivative[1] + pairs * s * (B::integer(3) - B::integer(6) * w + w * w);
    }
    // Omitted lags: (3 + w^4) S has falling ratios beyond the table.
    const B edge = B::integer(reach * reach) / width;
    const B next = B::integer((reach + 1) * (reach + 1)) / width;
    const B ratio = exponential(-(B::integer(2 * reach + 1) / (two * width))) *
                    (B::integer(3) + next * next) / (B::integer(3) + edge * edge);
    if (!(ratio.upper() <= Real(1) / 2))
        throw Error(ErrorKind::numerical_failure, "Omitted overlap ratio");
    const B omitted = norm * norm * B(line.fine.tail) * two * (B::integer(3) + edge * edge);
    B unit = one / (two * shape.sigma * shape.sigma);
    const auto seminorm = [&](B x, const B& scale, const B& primitive) -> B {
        detail::charge(x, omitted);
        return root(prepare(x * scale, primitive));
    };
    result.first = seminorm(derivative[0], unit, root(unit));
    result.second = seminorm(derivative[1], unit * unit, root(B::integer(3)) * unit);

    // g_m g_n is S_{m-n} times a normalized Gaussian at (m+n)/2: collect by m+n.
    std::vector<B> middle;
    for (Index s = -2 * radius; s <= 2 * radius; ++s) {
        const Index parity = s < 0 ? -s % 2 : s % 2, last = (reach - 1 - parity) / 2;
        middle.push_back(
            detail::total<Real>(-last - parity, 2 * last + 1 + parity, [&](Index l) -> B {
                const Index k = 2 * l + parity, i = k < 0 ? -k : k;
                const B x = tap((s + k) / 2);
                const auto at = static_cast<std::size_t>(i);
                return x.value == 0 && x.radius == 0
                           ? B()
                           : x * tap((s - k) / 2) * B(line.fine.values[at], line.fine.radii[at]);
            }));
    }
    // Half erfc of k/(2 rho): the arguments are integers in these units.
    std::vector<B> tails;
    const Real eps = scalar_traits<Real>::epsilon(), negligible = eps * eps;
    const auto beyond = [&](Index k) -> B {
        const auto i = static_cast<std::size_t>(k < 0 ? -k : k);
        while (tails.size() <= i)
            tails.push_back(tails.size() > 1 && tails.back().upper() <= negligible
                                ? tails.back()
                                : detail::half_erfc(B::integer(detail::size(tails.size())) /
                                                    (two * shape.rho)));
        return k < 0 ? one - tails[i] : tails[i];
    };
    const auto mass = [&](Index x) -> B {
        const Index shift = 2 * shape.stride * x;
        B sum = detail::total<Real>(-2 * radius, 4 * radius + 1, [&](Index s) -> B {
            return middle[static_cast<std::size_t>(s + 2 * radius)] *
                   (beyond(shift - s) + beyond(shift + s));
        });
        detail::charge(sum, norm * norm * B(line.fine.tail));
        return prepare(sum, one);
    };
    result.outside = mass(4);
    const Real limit = detail::scale(Real(1), -20);
    B now = mass(0);
    const B whole = now;
    for (Index x = 1;; ++x) {
        const B then = std::move(now);
        now = mass(x);
        if (now.upper() <= limit) {
            if (!(then.value - then.radius > limit))
                throw Error(ErrorKind::numerical_failure, "Unresolved locality radius");
            result.radius = x;
            result.beyond = now;
            result.before = then;
            break;
        }
        if (x > radius / shape.stride + 1)
            throw Error(ErrorKind::numerical_failure, "Unresolved locality radius");
    }

    // Share below pi: 2 sigma sqrt(pi) times the integral over u in [0, 1] of
    // |D(pi u h)|^2 exp(-(pi sigma u)^2). First drop taps that change it by
    // less than half of the tolerance.
    const B pi = B::pi(), front = two * shape.sigma * root(pi);
    const auto size = [&](Index n) -> B {
        return absolute(tap(n)) + (n ? absolute(tap(-n)) : B());
    };
    Index last = radius;
    B dropped;
    for (B far; last > 1; --last) {
        far = far + size(last);
        const B change = front * far * (two * norm + far);
        if (!(2 * change.upper() < tolerance))
            break;
        dropped = change;
    }
    // GLT-EQ-109, with the dropped taps charged above. On the ellipse with
    // semi-axis sum r after mapping [0, 1] to [-1, 1], |Im u| <= (r - 1/r)/4
    // bounds the integrand by M. Its Chebyshev coefficients are at most 2M r^-k
    // and both functionals at most 1: the error is at most 4M r^-n/(r - 1).
    Index nodes = 4098;
    B rest;
    for (Index eighth = 9; eighth <= 16; ++eighth) {
        const B r = B::integer(eighth) / B::integer(8);
        const B lift = pi * (r - one / r) / B::integer(4), growth = exponential(lift * shape.step);
        B stretched, factor = one;
        for (Index n = 0; n <= last; ++n) {
            stretched = stretched + size(n) * factor;
            factor = factor * growth;
        }
        const B wide = lift * shape.sigma, shrink = one / (r * r);
        B error = front * stretched * stretched * exponential(wide * wide) * B::integer(4) /
                  (r - one) * shrink * shrink;
        for (Index n = 4; n < nodes; n += 2, error = error * shrink)
            if (2 * error.upper() < tolerance) {
                nodes = n;
                rest = error;
            }
    }
    if (nodes > 4096)
        throw Error(ErrorKind::numerical_failure, "Fourier quadrature limit");
    result.nodes = nodes;
    result.last = last;
    result.quadrature = rest;
    result.dropped = dropped;
    rest = rest + dropped;
    B below = detail::clenshaw_curtis<Real>(result.nodes, [&](const B& u) -> B {
        const std::vector<Phase<Real>> turn = phases(pi * u * shape.step, last);
        const B even = detail::total<Real>(0, last + 1, [&](Index n) -> B {
            return (n ? tap(n) + tap(-n) : tap(0)) * turn[static_cast<std::size_t>(n)].c;
        });
        const B odd = detail::total<Real>(1, last, [&](Index n) -> B {
            const B x = tap(n) - tap(-n);
            return x.value == 0 && x.radius == 0 ? B() : x * turn[static_cast<std::size_t>(n)].s;
        });
        const B y = pi * shape.sigma * u;
        return (even * even + odd * odd) * exponential(-(y * y));
    });
    below = below * front;
    detail::charge(below, rest);
    below = prepare(below, one);
    result.above = one - below / whole;
    return result;
}

} // namespace mahoqc::gausslet
