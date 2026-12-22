#include "mahoqc/gausslet/discovery.hpp"
#include "mahoqc/gausslet/refinement.hpp"
#include "mahoqc/linalg/thin_svd.hpp"
#include "refinement_control.hpp"

namespace mahoqc::gausslet {
namespace {
void require(bool ok, const char* message) {
    if (!ok)
        throw Error(ErrorKind::numerical_failure, message);
}

// Directed operations on the MPFR work scalar. No change to the process
// rounding mode. Denominators and radicals below are nonnegative.
template <RealScalar Real> struct Interval {
    Real lo, hi;
    Interval() : lo(0), hi(0) {}
    explicit Interval(const Real& x) : lo(x), hi(x) {}
    Interval(Real a, Real b) : lo(std::move(a)), hi(std::move(b)) {}
    Real center() const { return (lo + hi) / 2; }
    friend Interval operator-(const Interval& a) { return {Real(-a.hi), Real(-a.lo)}; }
    friend Interval operator+(const Interval& a, const Interval& b) {
        Interval z;
        mpfr_add(z.lo.get_mpfr_t(), a.lo.get_mpfr_t(), b.lo.get_mpfr_t(), MPFR_RNDD);
        mpfr_add(z.hi.get_mpfr_t(), a.hi.get_mpfr_t(), b.hi.get_mpfr_t(), MPFR_RNDU);
        return z;
    }
    friend Interval operator-(const Interval& a, const Interval& b) { return a + (-b); }
    friend Interval operator*(const Interval& a, const Interval& b) {
        Interval z;
        const auto product = [](Real& out, const Real& x, const Real& y, mpfr_rnd_t mode) {
            mpfr_mul(out.get_mpfr_t(), x.get_mpfr_t(), y.get_mpfr_t(), mode);
        };
        if (a.lo >= 0) {
            product(z.lo, b.lo < 0 ? a.hi : a.lo, b.lo, MPFR_RNDD);
            product(z.hi, b.hi < 0 ? a.lo : a.hi, b.hi, MPFR_RNDU);
        } else if (a.hi <= 0) {
            product(z.lo, b.hi < 0 ? a.hi : a.lo, b.hi, MPFR_RNDD);
            product(z.hi, b.lo < 0 ? a.lo : a.hi, b.lo, MPFR_RNDU);
        } else if (b.lo >= 0 || b.hi <= 0) {
            return b * a;
        } else {
            Real t;
            product(z.lo, a.lo, b.hi, MPFR_RNDD);
            product(t, a.hi, b.lo, MPFR_RNDD);
            z.lo = std::min(t, z.lo);
            product(z.hi, a.hi, b.hi, MPFR_RNDU);
            product(t, a.lo, b.lo, MPFR_RNDU);
            z.hi = std::max(t, z.hi);
        }
        return z;
    }
    Interval divided(const Interval& b) const {
        require(b.lo > 0, "Unresolved denominator");
        Interval z;
        mpfr_div(z.lo.get_mpfr_t(), lo.get_mpfr_t(), (lo < 0 ? b.lo : b.hi).get_mpfr_t(),
                 MPFR_RNDD);
        mpfr_div(z.hi.get_mpfr_t(), hi.get_mpfr_t(), (hi < 0 ? b.hi : b.lo).get_mpfr_t(),
                 MPFR_RNDU);
        return z;
    }
    Interval radical() const {
        require(lo >= 0, "Invalid radical");
        Interval z;
        mpfr_sqrt(z.lo.get_mpfr_t(), lo.get_mpfr_t(), MPFR_RNDD);
        mpfr_sqrt(z.hi.get_mpfr_t(), hi.get_mpfr_t(), MPFR_RNDU);
        return z;
    }
    Interval square() const {
        Interval z = *this * *this;
        if (lo <= 0 && hi >= 0)
            z.lo = 0;
        return z;
    }
};

struct Row {
    std::size_t channel;
    int degree;
    bool alternating;
};
std::vector<Row> inventory(FilterClass family) {
    constexpr int counts[] = {2, 4, 6, 1, 3, 5, 7, 9, 3};
    const auto index = static_cast<std::size_t>(family);
    if (index >= std::size(counts))
        throw Error(ErrorKind::unsupported, "Unknown filter class");
    std::vector<Row> rows;
    for (int m = 0; m < counts[index]; ++m)
        rows.push_back({m % 2 ? 2U : 1U, m, false});
    if (index >= 3)
        rows.push_back({0, 0, true});
    if (family == FilterClass::TypeI6) {
        rows.push_back({0, 2, true});
        rows.push_back({1, 1, true});
    }
    return rows;
}

template <RealScalar Real> class Search {
    using I = Interval<Real>;
    using Line = std::vector<I>;
    using Point = std::vector<Real>;
    const Trace<Real>& record;
    const std::vector<Row> rows;
    const std::size_t n;
    const I one{Real(1)}, half{Real(1) / 2}, h = I(Real(2)).radical() * half;
    std::vector<Line> weights;
    int ordinal = 0, update = 0, trial = -1;

    void emit(std::string_view name, Point values = {}) const {
        detail::check(values, ErrorKind::numerical_failure);
        record({name, ordinal, update, trial, std::move(values)});
    }
    void bounds(std::string_view name, const Line& values) const {
        Point data;
        for (const I& v : values) {
            require(v.lo <= v.hi, "Reversed enclosure");
            data.push_back(v.lo);
            data.push_back(v.hi);
        }
        emit(name, std::move(data));
    }
    static Real unit(int k) { return math::integer_power(Real(2), -Index(k)); }
    Point start() const {
        const Real pi = math::pi<Real>();
        Real remaining = math::atan2(Real(math::sqrt(Real(2))), Real(1));
        Point x(n, Real(remaining / static_cast<int>(n)));
        if (ordinal == 0)
            return x;
        constexpr int bases[] = {2, 3, 5, 7, 11, 13, 17, 19, 23};
        for (std::size_t i = 0; i + 1 < n; ++i) {
            const int b = bases[i];
            int numerator = 0, denominator = 1;
            for (int j = ordinal; j > 0; j /= b) {
                numerator = numerator * b + j % b;
                denominator *= b;
            }
            x[i] = pi * (2 * numerator - denominator) / denominator;
            remaining -= x[i];
        }
        while (remaining >= pi)
            remaining -= 2 * pi;
        while (remaining < -pi)
            remaining += 2 * pi;
        x.back() = remaining;
        return x;
    }

    using Columns = std::array<std::vector<Line>, 3>;
    struct System {
        Line residual, jacobian, scaling;
        I norm;
    };
    // TWV-EQ-001, TWV-EQ-101. At its birth a tangent has zero odd part.
    System evaluate(const Point& x, bool differentiate, Real radius = Real(0),
                    Columns* enclosure = nullptr) const {
        System result;
        std::vector<I> cosine, sine;
        for (const Real& angle : x) {
            I c, s;
            mpfr_cos(c.lo.get_mpfr_t(), angle.get_mpfr_t(), MPFR_RNDD);
            mpfr_cos(c.hi.get_mpfr_t(), angle.get_mpfr_t(), MPFR_RNDU);
            mpfr_sin(s.lo.get_mpfr_t(), angle.get_mpfr_t(), MPFR_RNDD);
            mpfr_sin(s.hi.get_mpfr_t(), angle.get_mpfr_t(), MPFR_RNDU);
            // Unit Lipschitz bounds include stationary points inside the box.
            if (radius > 0) {
                const I spread(-radius, radius);
                c = c + spread;
                s = s + spread;
            }
            cosine.push_back(c);
            sine.push_back(s);
        }
        std::array<std::vector<Line>, 3> columns;
        const Index depth = detail::size(n);
        const std::size_t origin = static_cast<std::size_t>(-detail::envelope(depth, 0).first);
        for (std::size_t channel = 0; channel < 3; ++channel) {
            if (!differentiate && std::none_of(rows.begin(), rows.end(),
                                               [channel](Row r) { return r.channel == channel; }))
                continue;
            const std::size_t count =
                static_cast<std::size_t>(detail::envelope(depth, channel).count);
            auto& lines = columns[channel];
            lines.emplace_back(count);
            if (channel == 0)
                lines[0][origin] = one;
            else {
                lines[0][origin + 1] = h;
                lines[0][origin + 2] = channel == 1 ? h : -h;
            }
            for (std::size_t k = 0; k < n; ++k) {
                const I c = cosine[k], s = sine[k] * h, dc = -sine[k], ds = c * h;
                const std::size_t first = 3 * (n - 1 - k), last = count - first;
                const std::size_t active = lines.size();
                if (differentiate)
                    lines.emplace_back(count);
                for (std::size_t t = 0; t < active; ++t) {
                    Line& line = lines[t];
                    if (k) {
                        for (std::size_t j = first + 3; j < last; j += 3)
                            std::swap(line[j - 1], line[j]);
                    }
                    // The new derivative reads the exchanged primal before rotation.
                    for (std::size_t j = first; j < last; j += 3) {
                        const I sum = line[j] + line[j + 2], mid = line[j + 1];
                        if (!t && differentiate) {
                            Line& d = lines[k + 1];
                            d[j] = d[j + 2] = half * dc * sum + ds * mid;
                            d[j + 1] = dc * mid - ds * sum;
                        }
                        const I delta = half * (c - one) * sum + s * mid;
                        line[j] = line[j] + delta;
                        line[j + 1] = c * mid - s * sum;
                        line[j + 2] = line[j + 2] + delta;
                    }
                }
            }
            for (const Line& line : lines)
                for (std::size_t j = 0; j <= count / 2; ++j) {
                    const I partner = channel == 2 ? -line[count - 1 - j] : line[count - 1 - j];
                    require(line[j].lo <= partner.hi && partner.lo <= line[j].hi,
                            "Reflection failure");
                }
        }
        // TWV-EQ-003, row-major in the evidence only.
        I squared;
        for (std::size_t r = 0; r < n; ++r) {
            const auto& lines = columns[rows[r].channel];
            for (std::size_t t = 0; t < lines.size(); ++t) {
                I value;
                for (std::size_t j = 0; j < lines[t].size(); ++j)
                    value = value + weights[r][j] * lines[t][j];
                if (t)
                    result.jacobian.push_back(value);
                else {
                    result.residual.push_back(value);
                    squared = squared + value.square();
                }
            }
        }
        result.norm = squared.radical();
        if (enclosure)
            *enclosure = std::move(columns);
        else if (differentiate)
            result.scaling = std::move(columns[0][0]);
        return result;
    }

    // Frobenius Gram defect and operator-norm distance to the polar frame.
    I correction(const linalg::Matrix<Real>& frame) const {
        I sum;
        const Index size = detail::size(n);
        for (Index i = 0; i < size; ++i)
            for (Index j = 0; j < size; ++j) {
                I dot(Real(i == j ? -1 : 0));
                for (Index k = 0; k < size; ++k)
                    dot = dot + I(frame(k, i)) * I(frame(k, j));
                sum = sum + dot.square();
            }
        const I e = sum.radical();
        require(e.hi < 1, "Invalid SVD frame");
        return e.divided(one + (one - e).radical());
    }
    bool solve(const System& system, Point& step, I& error, Point* inverse = nullptr,
               Point* spectrum = nullptr) const {
        const Index size = detail::size(n);
        linalg::Matrix<Real> matrix(size, size);
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = 0; j < n; ++j)
                matrix(static_cast<Index>(i), static_cast<Index>(j)) =
                    system.jacobian[i * n + j].center();
        const auto svd = linalg::thin_svd<Real>(matrix.view());
        const auto& u = svd.left;
        const auto& vt = svd.right_transpose;
        const auto& sigma = svd.values;
        Point singular;
        for (Index k = 0; k < size; ++k) {
            require(sigma(k) >= 0 && (!k || sigma(k) <= sigma(k - 1)), "Invalid singular values");
            singular.push_back(sigma(k));
        }
        if (spectrum)
            *spectrum = singular;
        emit("sigma", singular);
        Point frames;
        for (const auto* frame : {&u, &vt})
            for (Index i = 0; i < size; ++i)
                for (Index j = 0; j < size; ++j)
                    frames.push_back((*frame)(i, j));
        emit("frames", std::move(frames));
        I sum;
        for (Index i = 0; i < size; ++i)
            for (Index j = 0; j < size; ++j) {
                I diff = system.jacobian[static_cast<std::size_t>(i * size + j)];
                for (Index k = 0; k < size; ++k)
                    diff = diff - I(u(i, k)) * I(sigma(k)) * I(vt(k, j));
                sum = sum + diff.square();
            }
        const I left = correction(u), right = correction(vt), reconstruction = sum.radical();
        const I radius = reconstruction + I(sigma(0)) * (left + right + left * right);
        const I spread(-radius.hi, radius.hi);
        const I smallest = I(sigma(size - 1)) + spread, largest = I(sigma(0)) + spread;
        const I margin = smallest - I(unit(32)) * largest;
        bounds("rank", {reconstruction, left, right, radius, smallest, largest, margin});
        if (largest.hi == 0 || margin.hi <= 0 ||
            std::all_of(system.jacobian.begin(), system.jacobian.end(),
                        [](const I& entry) { return entry.lo == 0 && entry.hi == 0; }))
            return false;
        require(margin.lo > 0 && smallest.lo > 0, "Unresolved conditioning floor");
        for (Index k = 0; k < size; ++k) {
            Real coefficient(0);
            for (Index i = 0; i < size; ++i)
                coefficient -= u(i, k) * system.residual[static_cast<std::size_t>(i)].center();
            coefficient /= sigma(k);
            for (Index j = 0; j < size; ++j)
                step[static_cast<std::size_t>(j)] += vt(k, j) * coefficient;
        }
        if (inverse) {
            for (Index i = 0; i < size; ++i)
                for (Index j = 0; j < size; ++j) {
                    Real value(0);
                    for (Index k = 0; k < size; ++k)
                        value += vt(k, i) * u(j, k) / sigma(k);
                    inverse->push_back(value);
                }
        }
        I linear;
        for (std::size_t i = 0; i < n; ++i) {
            I diff = system.residual[i];
            for (std::size_t j = 0; j < n; ++j)
                diff = diff + system.jacobian[i * n + j] * I(step[j]);
            linear = linear + diff.square();
        }
        error = linear.radical().divided(smallest);
        emit("step", step);
        bounds("linear", {linear.radical(), error});
        return true;
    }
    bool positive(const Line& scaling) const {
        I mass, second, outer, quarter, nyquist;
        const int radius = static_cast<int>(3 * n - 2);
        int j = -radius;
        for (const I& tap : scaling) {
            mass = mass + tap;
            second = second + I(Real(j * j)) * tap.square();
            if (2 * j > radius || -2 * j > radius)
                outer = outer + tap.square();
            if (j % 2 == 0)
                quarter = quarter + (j % 4 ? -tap : tap);
            nyquist = nyquist + (j % 2 ? -tap : tap);
            ++j;
        }
        bounds("response", {mass, quarter, nyquist, second, outer});
        if (mass.hi < 0)
            return false;
        require(mass.lo > 0, "Unresolved scaling mass");
        return true;
    }
    std::string_view attempt(Point& x) {
        for (update = 0; update <= 64; ++update) {
            trial = -1;
            emit("iterate", x);
            const System system = evaluate(x, true);
            bounds("rows", system.residual);
            bounds("jacobian", system.jacobian);
            bounds("norm", {system.norm});
            Point step(n, Real(0));
            I error;
            if (!solve(system, step, error))
                return "condition";
            if (system.norm.hi <= unit(96))
                return positive(system.scaling) ? "candidate" : "negative";
            require(system.norm.lo > unit(96), "Unresolved stop");
            if (update == 64)
                return "cap";
            for (trial = 0; trial <= 16; ++trial) {
                Point y = x;
                I rounding;
                for (std::size_t j = 0; j < n; ++j) {
                    y[j] += unit(trial) * step[j];
                    rounding =
                        rounding + (I(y[j]) - I(x[j]) - I(unit(trial)) * I(step[j])).square();
                }
                emit("trial", y);
                const I bound = rounding.radical() + I(unit(trial)) * error;
                const I target = (one - I(unit(trial + 10))) * system.norm;
                const System candidate = evaluate(y, false);
                bounds("trial-rows", candidate.residual);
                const I& actual = candidate.norm;
                bounds("decrease", {bound, actual, target});
                if (y == x)
                    return "unchanged";
                if (actual.hi < target.lo) {
                    emit("accepted");
                    x = std::move(y);
                    break;
                }
                require(actual.lo >= target.hi, "Unresolved decrease");
                emit("backtrack");
            }
            if (trial > 16)
                return "stagnation";
        }
        throw Error(ErrorKind::internal_error, "Missing final stop");
    }

  public:
    Search(FilterClass family, const Trace<Real>& sink)
        : record(sink), rows(inventory(family)), n(rows.size()) {
        for (Row row : rows) {
            Line w;
            for (int j = 2 - 3 * static_cast<int>(n); j <= 3 * static_cast<int>(n) + 1; ++j) {
                I power = row.alternating && j % 2 ? -one : one;
                const I scaled = I(Real(2 * j - (row.channel ? 3 : 0)))
                                     .divided(I(Real(6 * static_cast<int>(n))));
                for (int m = 0; m < row.degree; ++m)
                    power = power * scaled;
                w.push_back(power);
            }
            weights.push_back(std::move(w));
        }
    }
    Refined<Real> refine_box(const Point& center, int exponent, int target_bits) {
        const Real radius = unit(-exponent), goal = unit(target_bits + 48);
        if (center.size() != n)
            throw Error(ErrorKind::invalid_input, "Incorrect branch dimension");
        detail::check(center, ErrorKind::invalid_input);
        Point inverse, initial(n, Real(0));
        I error;
        const System base = evaluate(center, true), box = evaluate(center, true, radius);
        require(solve(base, initial, error, &inverse), "Singular branch center");
        I mass;
        for (const I& tap : box.scaling)
            mass = mass + tap;
        require(mass.lo > 0, "Nonpositive branch mass");
        const auto magnitude = [](const I& v) -> Real { return std::max(Real(-v.lo), v.hi); };
        const auto apply = [&](const Line& values, std::size_t i, std::size_t offset,
                               std::size_t stride) {
            I sum;
            for (std::size_t j = 0; j < n; ++j)
                sum = sum + I(inverse[i * n + j]) * values[offset + stride * j];
            return sum;
        };
        Real q(0);
        for (std::size_t i = 0; i < n; ++i) {
            I defect;
            for (std::size_t j = 0; j < n; ++j) {
                const I term = I(Real(i == j ? 1 : 0)) - apply(box.jacobian, i, j, n);
                defect = defect + I(magnitude(term));
            }
            q = std::max(q, defect.hi);
            const I shift(magnitude(apply(base.residual, i, 0, 1)));
            require((shift + defect * I(radius)).hi < radius, "Branch inclusion failure");
        }
        require(q < 1, "Branch not contractive");
        emit("inverse", inverse);
        bounds("box-jacobian", box.jacobian);
        emit("contraction", {q});
        const auto inside = [&](const Point& x) {
            for (std::size_t i = 0; i < n; ++i)
                if (magnitude(I(x[i]) - I(center[i])) > radius)
                    return false;
            return true;
        };
        Refined<Real> result{};
        const auto distance = [&](const Point& x) {
            emit("point", x);
            const Line residual = evaluate(x, false).residual;
            bounds("residual", residual);
            Real norm(0);
            for (std::size_t i = 0; i < n; ++i)
                norm = std::max(norm, magnitude(apply(residual, i, 0, 1)));
            result.distance = I(norm).divided(one - I(q)).hi;
            emit("distance", {norm, result.distance});
            return result.distance;
        };
        const auto direction = [&](const Point& x) {
            if (x == center)
                return initial;
            Point step(n, Real(0));
            require(solve(evaluate(x, true), step, error), "Singular refinement step");
            return step;
        };
        const Point x = detail::descend(center, goal, direction, inside, distance);
        const System final = evaluate(x, true);
        Point step(n, Real(0));
        require(solve(final, step, error, nullptr, &result.singular), "Singular refined bank");
        result.bank.angles = x;
        result.tangents.resize(n);
        Columns columns;
        evaluate(x, true, result.distance, &columns);
        result.tap_radius = result.tangent_radius = 0;
        for (const I& r : final.residual) {
            result.residual.push_back(r.center());
            result.residual_radius.push_back(magnitude(r - I(r.center())));
        }
        for (std::size_t h0 = 0; h0 < columns.size(); ++h0)
            for (std::size_t k = 0; k <= n; ++k) {
                Sequence<Real>& col = k ? result.tangents[k - 1][h0] : result.bank.columns[h0];
                col.first = detail::envelope(detail::size(n), h0).first;
                Real& cost = k ? result.tangent_radius : result.tap_radius;
                for (const I& v : columns[h0][k]) {
                    col.values.push_back(v.center());
                    cost = std::max(cost, magnitude(v - I(col.values.back())));
                }
            }
        return result;
    }
    Point run() {
        for (ordinal = 0; ordinal < 256; ++ordinal) {
            Point x = start();
            const std::string_view disposition = attempt(x);
            emit(disposition);
            if (disposition == "candidate")
                return x;
        }
        throw Error(ErrorKind::not_converged, "Exhausted v1 search");
    }
};
} // namespace

Refined<MultiPrecision> refine(FilterClass family, const std::vector<MultiPrecision>& center,
                               int exponent, int target_bits, const Trace<MultiPrecision>& trace) {
    const long bits = scalar_traits<MultiPrecision>::precision();
    if (family == FilterClass::W1092)
        throw Error(ErrorKind::unsupported, "Unresolved extended branch");
    if (bits < 256 || bits > 4096 || exponent != -40 || target_bits < 24 || target_bits > bits ||
        !trace)
        throw Error(ErrorKind::invalid_input, "Invalid v1 refinement request");
    return Search<MultiPrecision>(family, trace).refine_box(center, exponent, target_bits);
}

std::vector<MultiPrecision> replay(FilterClass family, const Trace<MultiPrecision>& record) {
    const long bits = scalar_traits<MultiPrecision>::precision();
    if ((bits != 256 && bits != 512) || !record)
        throw Error(ErrorKind::invalid_input, "Invalid v1 replay context");
    return Search<MultiPrecision>(family, record).run();
}
} // namespace mahoqc::gausslet
