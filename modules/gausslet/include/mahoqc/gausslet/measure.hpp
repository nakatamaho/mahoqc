#pragma once
#include "mahoqc/gausslet/line.hpp"
#include "mahoqc/linalg/thin_svd.hpp"

#include <map>

namespace mahoqc::gausslet {

// G0 measurement tool, no interface for G1.
// Approximation measurements of one line, docs/verification/gausslet.md,
// "Approximation measurements (D)". Everything is dimensionless: x = t/a and
// phi(x) = sqrt(a) G_0(a x), so nothing here depends on the spacing.

// A dyadic abscissa numerator/2^shift.
struct Position {
    Index numerator = 0;
    int shift = 0;
};

namespace detail {

template <RealScalar Real> Ball<Real> abscissa(Position x) {
    return Ball<Real>::integer(x.numerator) / Ball<Real>::integer(Index(1) << x.shift);
}

template <RealScalar Real> Ball<Real> binomial(int n, int k) {
    Index result = 1;
    for (int i = 1; i <= k; ++i) {
        if (result > std::numeric_limits<Index>::max() / (n - k + i))
            throw Error(ErrorKind::unsupported, "Gausslet index overflow");
        result = result * (n - k + i) / i;
    }
    return Ball<Real>::integer(result);
}

} // namespace detail

// Values of the function at dyadic positions. Offsets repeat between
// positions, so kernels are kept for the life of this object.
template <RealScalar Real> class Shapes {
  public:
    using B = Ball<Real>;
    // `limit` cuts the kernels; what is cut is charged to every result.
    Shapes(const Line<Real>& l, const Real& limit) : Shapes(l, limit, limit) {}
    // Moments of the site sum and the coefficients multiply what is cut. The
    // short fine tables of the narrow types may allow only the second cut.
    explicit Shapes(const Line<Real>& l)
        : Shapes(l, detail::scale(scalar_traits<Real>::epsilon(), -40),
                 Real(scalar_traits<Real>::epsilon() / 256)) {}

    // Nearest fine site and kernel of the offset from it.
    std::pair<Index, const detail::Kernel<Real>*> at(Position x) {
        if (x.shift < 0)
            throw Error(ErrorKind::invalid_input, "Negative position shift");
        if (x.shift > 60 || x.numerator > farthest() || x.numerator < -farthest())
            throw Error(ErrorKind::unsupported, "Position range");
        const Index unit = Index(1) << x.shift, fine = x.numerator * shape.stride;
        Index center = (2 * fine + unit) / (2 * unit);
        if (2 * fine + unit < 0 && (2 * fine + unit) % (2 * unit) != 0)
            --center;
        const std::pair<Index, int> key{fine - center * unit, x.shift};
        auto found = kernels.find(key);
        if (found == kernels.end()) {
            const B f = detail::abscissa<Real>({key.first, x.shift});
            found = kernels.emplace(key, detail::kernel(shape, line.fine, f, cut, loose)).first;
            limited += found->second.limited ? 1 : 0;
        }
        return {center, &found->second};
    }

    // phi^(r)(x - j) with every bound included.
    B operator()(Position x, Index j, int r = 0) {
        if (r < 0 || r > 2)
            throw Error(ErrorKind::invalid_input, "Derivative order");
        if (j > farthest() || j < -farthest())
            throw Error(ErrorKind::unsupported, "Position range");
        const auto [center, k] = at(x);
        const B sum = detail::expand(line.expansion, *k, center - j * shape.stride, r, largest);
        return widen(sum, line.weighted[0]) * shape.amplitude / detail::power(shape.sigma, r);
    }

    const Line<Real>& line;
    const detail::Shape<Real> shape;
    const Real largest, cut, loose;
    Index limited = 0; // kernels that needed the second cut

    Index kernel_count() const { return detail::size(kernels.size()); }

  private:
    Shapes(const Line<Real>& l, Real first, Real second)
        : line(l), shape(l.expansion), largest(detail::peak(l.expansion)), cut(std::move(first)),
          loose(std::move(second)) {}

    // Numerators and sites whose fine positions leave room for every sum here.
    Index farthest() const { return (Index(1) << 61) / shape.stride; }

    std::map<std::pair<Index, int>, detail::Kernel<Real>> kernels;
};

// Coefficients of a polynomial in x: (x/10)^m, or T_m(x/10).
template <RealScalar Real> std::vector<Ball<Real>> scaled_polynomial(int m, bool chebyshev) {
    using B = Ball<Real>;
    if (m < 0)
        throw Error(ErrorKind::invalid_input, "Negative polynomial degree");
    std::vector<Index> before, now{1};
    for (int k = 0; k < m; ++k) {
        std::vector<Index> next(now.size() + 1, 0);
        for (std::size_t i = 0; i < now.size(); ++i)
            next[i + 1] = chebyshev && k ? detail::add(now[i], now[i]) : now[i];
        if (chebyshev)
            for (std::size_t i = 0; i < before.size(); ++i)
                next[i] -= before[i]; // the doubling above overflows first
        before = std::move(now);
        now = std::move(next);
    }
    std::vector<B> result;
    B unit(Real(1));
    for (const Index c : now) {
        result.push_back(B::integer(c) / unit);
        unit = unit * B::integer(10);
    }
    return result;
}

// Discrepancies on the holdout, their largest sample and their integrated root
// mean square. Neither is a bound on the continuum.
template <RealScalar Real> struct Discrepancy {
    std::vector<Ball<Real>> errors;
    Ball<Real> maximum, rms;
};

template <RealScalar Real> Discrepancy<Real> summarize(std::vector<Ball<Real>> errors) {
    using B = Ball<Real>;
    Real low(0), high(0);
    for (const B& e : errors) {
        low = std::max(low, Real(math::abs(e.value) - e.radius));
        high = std::max(high, e.upper());
    }
    Discrepancy<Real> result;
    const Real middle = low + (high - low) / 2;
    result.maximum =
        B(middle, detail::outward(Real((high - low) + high * scalar_traits<Real>::epsilon()), 4));
    const B sum = detail::total<Real>(0, detail::size(errors.size()), [&](Index i) -> B {
        const B& e = errors[static_cast<std::size_t>(i)];
        return e * e;
    });
    result.rms = root(sum / B::integer(detail::size(errors.size())));
    result.errors = std::move(errors);
    return result;
}

// The records of one polynomial. `images` bounds the noncentral images.
template <RealScalar Real> struct PolynomialRecord {
    Discrepancy<Real> comb, coarse, sampled;
    Real images;
};

// Records 1 to 3 on the 256 midpoints of [-1/2, 1/2].
template <RealScalar Real> class Polynomials {
    using B = Ball<Real>;

  public:
    static constexpr Index bins = 256;
    static Position bin_middle(Index i) { return {2 * i + 1 - bins, 9}; }

    Polynomials(Shapes<Real>& s, int highest) : shapes(s), degree(highest) {
        const Line<Real>& line = shapes.line;
        if (highest < 0 || detail::size(line.weighted.size()) <= highest)
            throw Error(ErrorKind::unsupported, "Polynomial degree outside the certificate");
        weight = detail::centered_moment(line, 0);
        const B two = B::integer(2);
        front = B::integer(1) / (root(two * B::pi()) * shapes.shape.rho);
        site_sums();
        analysis();
        for (Index i = 0; i < bins; ++i)
            point(bin_middle(i));
        noncentral();
    }

    PolynomialRecord<Real> operator()(const std::vector<B>& p) const {
        if (detail::size(p.size()) > degree + 1)
            throw Error(ErrorKind::unsupported, "Polynomial degree outside the certificate");
        const auto combine = [&](const std::vector<std::vector<B>>& table) -> Discrepancy<Real> {
            std::vector<B> errors;
            for (const auto& row : table)
                errors.push_back(detail::total<Real>(0, detail::size(p.size()), [&](Index k) -> B {
                    const auto i = static_cast<std::size_t>(k);
                    return p[i] * row[i];
                }));
            return summarize(std::move(errors));
        };
        B bound;
        for (std::size_t k = 0; k < p.size(); ++k)
            bound = bound + absolute(p[k]) * images[k];
        return {combine(comb), combine(coarse), combine(sampled), bound.upper()};
    }

    B weight;                    // signed area over sqrt(a)
    std::vector<B> coefficients; // mu_i of the constructed coarse polynomial

  private:
    Shapes<Real>& shapes;
    int degree;
    B front;                           // comb factor of exp(-y^2/2)
    Index window = 0;                  // fine sites |n| <= window
    std::vector<std::vector<B>> sums;  // [n+window][k]: sum over j of j^k d(n - stride j)
    std::vector<std::vector<B>> fine;  // [n+window][k]: Appell sequence at n/stride
    std::vector<std::vector<B>> loose; // [n+window][k]: ((1+|n|)/stride)^k
    std::vector<B> norms;              // of the taps with ((1+|n|)/stride)^k
    std::vector<std::vector<B>> comb, coarse, sampled; // [point][degree], monomials
    std::vector<B> images;

    // Appell sequence of GLT-EQ-105: exp(vX - sigma^2 v^2/2) at v = 0. With
    // sign +1 all terms add, a majorant increasing in |X|.
    std::vector<B> appell(const B& x, bool majorant) const {
        const B variance = shapes.shape.sigma * shapes.shape.sigma;
        std::vector<B> p{B(Real(1))};
        for (int m = 0; m < degree; ++m) {
            const auto i = static_cast<std::size_t>(m);
            B next = x * p[i];
            if (m > 0) {
                const B back = B::integer(m) * variance * p[i - 1];
                next = majorant ? next + back : next - back;
            }
            p.push_back(next);
        }
        return p;
    }

    B stretched(Index n) const { return B::integer(n < 0 ? 1 - n : 1 + n) * shapes.shape.step; }

    void site_sums() {
        const auto& line = shapes.line.expansion;
        const Index stride = shapes.shape.stride, radius = -line.taps.first;
        // One kernel reach beyond half a cell; the reach is the same up to one.
        window = stride / 2 + 2 + shapes.at({0, 0}).second->reach + 1;
        const std::size_t orders = static_cast<std::size_t>(degree) + 1;
        for (Index n = -window; n <= window; ++n) {
            fine.push_back(appell(B::integer(n) * shapes.shape.step, false));
            loose.push_back({B(Real(1))});
            for (std::size_t k = 1; k < orders; ++k)
                loose.back().push_back(loose.back().back() * stretched(n));
            sums.emplace_back();
            const Index lowest = -((radius - n) / stride) - 1, highest = (radius + n) / stride + 1;
            std::vector<B> terms;
            for (Index j = lowest; j <= highest; ++j)
                terms.push_back(detail::tap(line, n - stride * j));
            for (std::size_t k = 0; k < orders; ++k) {
                sums.back().push_back(
                    detail::total<Real>(0, detail::size(terms.size()), [&](Index i) {
                        return terms[static_cast<std::size_t>(i)];
                    }));
                for (std::size_t i = 0; i < terms.size(); ++i)
                    terms[i] = terms[i] * B::integer(lowest + detail::size(i));
            }
        }
        std::vector<B> terms;
        for (Index n = -radius; n <= radius; ++n)
            terms.push_back(absolute(detail::tap(line, n)));
        for (std::size_t k = 0; k < orders; ++k) {
            norms.push_back(detail::total<Real>(0, detail::size(terms.size()), [&](Index i) {
                return terms[static_cast<std::size_t>(i)];
            }));
            for (Index n = -radius; n <= radius; ++n) {
                B& x = terms[static_cast<std::size_t>(n + radius)];
                x = x * stretched(n);
            }
        }
    }

    // Coefficients sqrt(S) convolved, analyzed by every mask: the pairing with
    // the sequence S*d, GLT-EQ-103. Degree and translation give binomial sums.
    void analysis() {
        const auto& line = shapes.line;
        const auto& s = shapes.shape;
        const std::size_t orders = static_cast<std::size_t>(degree) + 1;
        std::vector<B> taps, overlaps(orders);
        const Index first = line.expansion.taps.first;
        const Index count = detail::size(line.expansion.taps.values.size());
        std::vector<B> terms;
        for (Index n = first; n < first + count; ++n)
            terms.push_back(detail::tap(line.expansion, n));
        for (std::size_t k = 0; k < orders; ++k) {
            B sum = detail::total<Real>(
                0, count, [&](Index i) { return terms[static_cast<std::size_t>(i)]; });
            detail::charge(sum, B(line.weighted[k]) * detail::power(s.step, static_cast<int>(k)));
            taps.push_back(sum);
            for (Index i = 0; i < count; ++i) {
                B& x = terms[static_cast<std::size_t>(i)];
                x = x * (B::integer(first + i) * s.step);
            }
        }
        const Index cutoff = detail::size(line.fine.values.size());
        for (Index n = 1 - cutoff; n < cutoff; ++n) {
            const std::size_t i = static_cast<std::size_t>(n < 0 ? -n : n);
            const B weight_n(line.fine.values[i], line.fine.radii[i]);
            const std::vector<B> p = appell(B::integer(n) * s.step, false);
            for (std::size_t k = 0; k < orders; ++k)
                overlaps[k] = overlaps[k] + weight_n * p[k];
        }
        // Omitted overlaps: half the tail bounds the first; ratios then fall.
        const B rate = B::integer(2 * cutoff + 1) / (B::integer(4) * s.rho * s.rho);
        const B growth = B::integer(cutoff + 1) / B::integer(cutoff);
        if (!((exponential(-rate) * detail::power(growth, degree)).upper() <= Real(1) / 2))
            throw Error(ErrorKind::numerical_failure, "Omitted overlap ratio");
        const std::vector<B> outer = appell(B::integer(cutoff) * s.step, true);
        for (std::size_t k = 0; k < orders; ++k)
            detail::charge(overlaps[k], B(line.fine.tail) * B::integer(2) * outer[k]);
        const B scale = front / s.amplitude;
        for (int i = 0; i <= degree; ++i)
            coefficients.push_back(scale * detail::total<Real>(0, i + 1, [&](Index l) -> B {
                                       const int k = static_cast<int>(l);
                                       return detail::binomial<Real>(i, k) *
                                              taps[static_cast<std::size_t>(i - k)] *
                                              overlaps[static_cast<std::size_t>(k)];
                                   }));
    }

    void point(Position x) {
        const auto [center, k] = shapes.at(x);
        const auto& s = shapes.shape;
        const B position = detail::abscissa<Real>(x);
        const std::size_t orders = static_cast<std::size_t>(degree) + 1;
        const Index reach = k->reach, edge = (center < 0 ? -center : center) + reach + 1;
        if (edge > window)
            throw Error(ErrorKind::internal_error, "Site sum window");
        // Beyond the reach the weights grow slower than the kernel falls.
        const B growth = B::integer(edge + 2) / B::integer(edge);
        if (!((B(k->ratio) * detail::power(growth, degree)).upper() <= Real(1) / 2))
            throw Error(ErrorKind::numerical_failure, "Omitted site ratio");
        std::vector<B> direct, spread, lattice;
        const auto outer = appell(stretched(edge), true);
        for (std::size_t m = 0; m < orders; ++m) {
            const int power = static_cast<int>(m);
            const auto sum = [&](const std::vector<std::vector<B>>& table) -> B {
                return detail::total<Real>(0, 2 * reach + 1, [&](Index i) -> B {
                    const auto n = static_cast<std::size_t>(center + i - reach + window);
                    return k->rows[0][static_cast<std::size_t>(i)] * table[n][m];
                });
            };
            const B wide = detail::power(stretched(edge), power);
            B y = sum(sums);
            // Preparation error by |n - k| <= (1+|n|)(1+|k|), then both tails.
            detail::charge(y, B(shapes.line.weighted[m]) * (sum(loose) + B(k->tail) * wide));
            detail::charge(y, norms[m] * B(k->tail) * wide);
            lattice.push_back(y * s.amplitude);
            B z = sum(fine);
            detail::charge(z, B(k->tail) * outer[m]);
            direct.push_back(z * front - detail::power(position, power));
        }
        comb.push_back(std::move(direct));
        coarse.emplace_back();
        sampled.emplace_back();
        for (int m = 0; m <= degree; ++m) {
            const B exact = detail::power(position, m);
            const B sum = detail::total<Real>(0, m + 1, [&](Index l) -> B {
                const int i = static_cast<int>(l);
                return detail::binomial<Real>(m, i) * coefficients[static_cast<std::size_t>(i)] *
                       lattice[static_cast<std::size_t>(m - i)];
            });
            coarse.back().push_back(sum - exact);
            sampled.back().push_back(weight * lattice[static_cast<std::size_t>(m)] - exact);
        }
    }

    // GLT-EQ-105: |x| + 2 pi k sigma rho in every power, for |x| <= 1/2.
    void noncentral() {
        const auto& s = shapes.shape;
        const B pi = B::pi(), half = B(Real(1) / 2), two = B::integer(2);
        const B rate = two * pi * pi * s.rho * s.rho, shift = two * pi * s.sigma * s.rho;
        const auto term = [&](Index k, int m) -> B {
            return two * exponential(-(rate * B::integer(k * k))) *
                   detail::power(half + shift * B::integer(k), m);
        };
        for (int m = 0; m <= degree; ++m) {
            B sum;
            for (Index k = 1;; ++k) {
                const B now = term(k, m), next = term(k + 1, m);
                sum = sum + now;
                // Later ratios fall: the square grows and the power flattens.
                if (next.upper() < Real(1) / 2 * (now.value - now.radius) &&
                    next.upper() < scalar_traits<Real>::epsilon() * sum.value) {
                    detail::charge(sum, two * next);
                    break;
                }
                if (now.value == 0) { // both below the range of the exponential
                    detail::charge(sum, two * now);
                    break;
                }
            }
            images.push_back(sum);
        }
    }
};

} // namespace mahoqc::gausslet
