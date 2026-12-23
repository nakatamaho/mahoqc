#pragma once
#include "mahoqc/gausslet/line.hpp"

namespace mahoqc::gausslet {

// G0 measurement tool, no interface for G1.
// Smooth tests on the scale s: 1, cos((x-c)/s) and exp(-(x-c)^2/(2 s^2)). A
// product of any two is a sum of terms factor * exp(-alpha (x-c)^2) cos(kx - q).
enum class SmoothKind { constant, cosine, gaussian };

template <RealScalar Real> struct SmoothTest {
    SmoothKind kind = SmoothKind::constant;
    Ball<Real> center;
};

namespace detail {

template <RealScalar Real> struct SmoothTerm {
    Ball<Real> factor = Ball<Real>(Real(1));
    Ball<Real> alpha, center; // of the Gaussian; alpha 0 without one
    Ball<Real> wave, angle;   // k and q; no cosine when `oscillates` is false
    bool oscillates = false;
};

template <RealScalar Real>
SmoothTerm<Real> smooth_term(const SmoothTest<Real>& f, const Ball<Real>& scale) {
    using B = Ball<Real>;
    SmoothTerm<Real> t;
    if (f.kind == SmoothKind::cosine) {
        t.oscillates = true;
        t.wave = B::integer(1) / scale;
        t.angle = f.center / scale;
    } else if (f.kind == SmoothKind::gaussian) {
        t.alpha = B::integer(1) / (B::integer(2) * scale * scale);
        t.center = f.center;
    }
    return t;
}

// The product as one or two terms.
template <RealScalar Real>
std::vector<SmoothTerm<Real>> smooth_product(const SmoothTest<Real>& f, const SmoothTest<Real>& g,
                                             const Ball<Real>& scale) {
    using B = Ball<Real>;
    const auto x = smooth_term(f, scale), y = smooth_term(g, scale);
    if (x.oscillates && y.oscillates) {
        SmoothTerm<Real> sum = x, difference;
        sum.factor = difference.factor = B(Real(1) / 2);
        sum.wave = x.wave + y.wave;
        sum.angle = x.angle + y.angle;
        difference.oscillates = true; // equal waves: cosine of a constant angle
        difference.angle = x.angle - y.angle;
        return {sum, difference};
    }
    SmoothTerm<Real> z = x.oscillates ? x : y;
    if (f.kind == SmoothKind::gaussian && g.kind == SmoothKind::gaussian) {
        const B gap = f.center - g.center, half = B(Real(1) / 2);
        z.alpha = x.alpha + y.alpha;
        z.center = (f.center + g.center) * half;
        z.factor = exponential(-(x.alpha * gap * gap * half));
    } else if (f.kind == SmoothKind::gaussian) {
        z.alpha = x.alpha;
        z.center = x.center;
    } else if (g.kind == SmoothKind::gaussian) {
        z.alpha = y.alpha;
        z.center = y.center;
    }
    return {z};
}

} // namespace detail

// Weight-normalized defects at one site, docs/verification/gausslet.md.
template <RealScalar Real> class SmoothAction {
    using B = Ball<Real>;

  public:
    explicit SmoothAction(const Line<Real>& l)
        : line(l), shape(l.expansion), weight(detail::centered_moment(l, 0)) {}

    // Integral over sqrt(a) of G_j times the terms.
    B integral(const std::vector<detail::SmoothTerm<Real>>& terms, Index j) const {
        B sum, bound;
        for (const auto& t : terms) {
            sum = sum + t.factor * term(t, j);
            bound = bound + t.factor;
        }
        // Every term is at most its factor.
        return widen(sum, (B(line.weighted[0]) * shape.area * bound).upper());
    }

    static B value(const std::vector<detail::SmoothTerm<Real>>& terms, Index j) {
        const B x = B::integer(j);
        B sum;
        for (const auto& t : terms) {
            B v = t.factor;
            if (t.alpha.value != 0)
                v = v * exponential(-(t.alpha * (x - t.center) * (x - t.center)));
            if (t.oscillates)
                v = v * phase(t.wave * x - t.angle).c;
            sum = sum + v;
        }
        return sum;
    }

    // I_j(f)/w_j.
    B mean(const SmoothTest<Real>& f, const B& scale, Index j) const {
        return integral({detail::smooth_term(f, scale)}, j) / weight;
    }

    // E_j(f)/w_j from the mean, GLT-EQ-005.
    B sample(const SmoothTest<Real>& f, const B& mean_f, const B& scale, Index j) const {
        return mean_f - value({detail::smooth_term(f, scale)}, j);
    }

    // [I_j(Uf) - I_j(U) I_j(f)/w_j]/w_j from both means, the left side of
    // GLT-EQ-107 over w_j.
    B action(const SmoothTest<Real>& u, const B& mean_u, const SmoothTest<Real>& f, const B& mean_f,
             const B& scale, Index j) const {
        return integral(detail::smooth_product(u, f, scale), j) / weight - mean_u * mean_f;
    }

    const Line<Real>& line;
    const detail::Shape<Real> shape;
    const B weight;

  private:
    // One primitive at X gives area/root(w) exp(-alpha (X-c)^2/w - k^2 v/2)
    // cos(k mu - q) with w = 1 + 2 alpha sigma^2, v = sigma^2/w and
    // mu = (X + 2 alpha sigma^2 c)/w. Powers in n replace library calls.
    B term(const detail::SmoothTerm<Real>& t, Index j) const {
        const auto& taps = line.expansion.taps;
        const Index radius = -taps.first;
        const B variance = shape.sigma * shape.sigma, one = B::integer(1);
        const B wide = one + B::integer(2) * t.alpha * variance;
        const B offset = B::integer(j) - t.center;
        std::vector<Phase<Real>> turn;
        Phase<Real> base;
        B front = shape.area;
        if (t.oscillates) {
            const B mean = t.alpha.value == 0 ? B::integer(j) : t.center + offset / wide;
            base = phase(t.wave * mean - t.angle);
            if (t.wave.value != 0) {
                turn = phases(t.wave * shape.step / wide, radius);
                front = front * exponential(-(t.wave * t.wave * variance / (B::integer(2) * wide)));
            }
        }
        std::vector<B> right, left;
        if (t.alpha.value != 0) {
            const B rate = t.alpha / wide;
            front = front * exponential(-(rate * offset * offset)) / root(wide);
            right = falling(rate, offset, radius);
            left = falling(rate, -offset, radius);
        }
        const B sum = detail::total<Real>(taps.first, 2 * radius + 1, [&](Index n) -> B {
            const std::size_t k = static_cast<std::size_t>(n < 0 ? -n : n);
            B x = detail::tap(line.expansion, n);
            if (t.alpha.value != 0)
                x = x * (n < 0 ? left[k] : right[k]);
            if (!t.oscillates)
                return x;
            if (turn.empty())
                return x * base.c;
            const B cross = base.s * turn[k].s;
            const B whole = base.c * turn[k].c;
            return x * (n < 0 ? whole + cross : whole - cross);
        });
        return sum * front;
    }

    // exp(-rate ((n h)^2 + 2 n h offset)) for 0 <= n <= last.
    std::vector<B> falling(const B& rate, const B& offset, Index last) const {
        const B square = rate * shape.step * shape.step;
        const B two = exponential(-(B::integer(2) * square));
        B ratio = exponential(-(square + B::integer(2) * rate * shape.step * offset));
        std::vector<B> result{B(Real(1))};
        for (Index n = 1; n <= last; ++n) {
            result.push_back(result.back() * ratio);
            ratio = ratio * two;
        }
        return result;
    }
};

} // namespace mahoqc::gausslet
