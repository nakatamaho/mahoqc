#include "mahoqc/gausslet/fit.hpp"
#include "mahoqc/gausslet/line.hpp"
#include "mahoqc/gausslet/locality.hpp"
#include "mahoqc/gausslet/measure.hpp"
#include "mahoqc/gausslet/smooth.hpp"

#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace mahoqc;
using namespace mahoqc::gausslet;

std::string word() {
    std::string text;
    if (!(std::cin >> text))
        throw std::runtime_error("Missing probe input");
    return text;
}

Index count() { return std::stol(word()); }

std::vector<Dyadic> dyadics(Index n) {
    std::vector<Dyadic> result;
    for (; n > 0; --n)
        result.push_back(parse_dyadic(word()));
    return result;
}

// Each input is rounded once here; the checker reads back what was used.
template <RealScalar Real> Stored<Real> number() { return store<Real>(parse_dyadic(word())); }

// Upper bound of a transferred nonnegative bound.
template <RealScalar Real> Real bound() {
    const Stored<Real> x = number<Real>();
    return x.error == 0 ? x.value : mahoqc::gausslet::detail::outward(Real(x.value + x.error), 1);
}

// MPFR radii near the least number would need its whole exponent as digits, so
// a larger bound is printed.
template <RealScalar Real> void print(const Stored<Real>& x) {
    static const Real least = mahoqc::gausslet::detail::scale(Real(1), -60000);
    const Real& error = x.error > 0 && x.error < least ? least : x.error;
    std::cout << ' ' << text(exact_dyadic(x.value)) << ' ' << text(exact_dyadic(error));
}

WidthRatio width() {
    const int numerator = static_cast<int>(count());
    return {numerator, static_cast<int>(count())};
}

// Declared changes of one assembled line, after its checks: raw data for the
// separate charges, never a certified line.
template <RealScalar Real> void change(Line<Real>& line) {
    for (Index n = count(); n > 0; --n) {
        const std::string name = word();
        const Index at = count();
        const Real x = number<Real>().value;
        const auto k = static_cast<std::size_t>(at);
        const std::size_t tap = static_cast<std::size_t>(at - line.expansion.taps.first);
        if (name == "tap")
            line.expansion.taps.values.at(tap) = x;
        else if (name == "storage")
            line.expansion.storage.at(tap) = x;
        else if (name == "spacing")
            line.spacing.error = x;
        else if (name == "weighted")
            line.weighted.at(k) = x;
        else if (name == "fine")
            line.fine.values.at(k) = x;
        else if (name == "fine-radius")
            line.fine.radii.at(k) = x;
        else if (name == "fine-tail")
            line.fine.tail = x;
        else if (name == "fine-end") { // one more overlap on both sides
            line.fine.values.push_back(x);
            line.fine.radii.push_back(Real(0));
        } else
            throw std::runtime_error("Unknown change " + name);
    }
}

template <RealScalar Real> Line<Real> read_line() {
    const Stored<Real> spacing = number<Real>();
    const WidthRatio ratio = width();
    const int stages = static_cast<int>(count());
    Domain domain;
    domain.sites = count();
    domain.extent = count();
    Budgets<Real> budgets;
    for (Real* x : {&budgets.point[0], &budgets.point[1], &budgets.point[2], &budgets.area,
                    &budgets.moment, &budgets.metric})
        *x = number<Real>().value;
    std::vector<Real> weighted;
    const Index orders = count();
    std::vector<Dyadic> prepared = dyadics(orders);
    for (const Dyadic& x : prepared) {
        const Stored<Real> y = store<Real>(x);
        weighted.push_back(
            y.error == 0 ? y.value : mahoqc::gausslet::detail::outward(Real(y.value + y.error), 1));
    }
    FineTable table;
    table.width = width();
    table.precision = count();
    table.cutoff = count();
    table.lower = dyadics(count());
    table.upper = dyadics(count());
    table.omitted = parse_dyadic(word());
    table.tail = parse_dyadic(word());
    const Index first = count();
    Amplitudes<Real> taps =
        receive<Real>(first, dyadics(1 - 2 * first), stages, ratio, prepared.at(0));
    Line<Real> line =
        assemble(spacing, std::move(taps), std::move(weighted), table, budgets, domain);
    change(line);
    return line;
}

template <RealScalar Real> void print(const Ball<Real>& x) {
    print(Stored<Real>{x.value, x.radius});
}

template <RealScalar Real> void print(const Discrepancy<Real>& x) {
    print(x.maximum);
    print(x.rms);
    for (const Ball<Real>& e : x.errors)
        print(e);
}

// Both polynomial families through one degree.
template <RealScalar Real> void records(const Line<Real>& line, int degree, const Real& cut) {
    Shapes<Real> shapes = cut > 0 ? Shapes<Real>(line, cut) : Shapes<Real>(line);
    const Polynomials<Real> table(shapes, degree);
    std::cout << "cuts " << shapes.kernel_count() << ' ' << shapes.limited << "\nweight";
    print(table.weight);
    for (int chebyshev = 0; chebyshev < 2; ++chebyshev)
        for (int m = 0; m <= degree; ++m) {
            const auto x = table(scaled_polynomial<Real>(m, chebyshev == 1));
            std::cout << "\nimages";
            print(Stored<Real>{x.images, Real(0)});
            for (const auto* record : {&x.comb, &x.coarse, &x.sampled}) {
                std::cout << "\nrecord";
                print(*record);
            }
        }
}

// Declared violations of the assumptions on supplied factors. `by` changes a
// dimension; the entries that remain are kept, so an unchecked size goes unseen.
template <RealScalar Real>
bool spoil(linalg::ThinSvd<Real>& svd, const std::string& kind, Index by) {
    const Index rows = svd.left.rows(), n = svd.values.size();
    const auto resized = [](const linalg::Matrix<Real>& x, Index m, Index k) {
        linalg::Matrix<Real> y(m, k);
        for (Index j = 0; j < k; ++j)
            for (Index i = 0; i < m; ++i)
                y(i, j) = i < x.rows() && j < x.columns() ? x(i, j) : Real(0);
        return y;
    };
    const Real infinite = scalar_traits<Real>::largest() * 2;
    if (kind == "zero")
        for (Index k = 0; k < n; ++k)
            svd.values(k) = Real(0);
    else if (kind == "rising")
        svd.values(n - 1) = 2 * svd.values(0);
    else if (kind == "negative")
        svd.values(n - 1) = -svd.values(n - 1);
    else if (kind == "infinite")
        svd.values(0) = infinite;
    else if (kind == "nan")
        svd.values(1) = infinite - infinite;
    else if (kind == "left-nan")
        svd.left(rows - 1, n - 1) = infinite - infinite;
    else if (kind == "right-nan")
        svd.right_transpose(n - 1, n - 1) = infinite - infinite;
    else if (kind == "swap") { // the product and both Gram matrices stay
        std::swap(svd.values(1), svd.values(n - 1));
        for (Index i = 0; i < rows; ++i)
            std::swap(svd.left(i, 1), svd.left(i, n - 1));
        for (Index j = 0; j < n; ++j)
            std::swap(svd.right_transpose(1, j), svd.right_transpose(n - 1, j));
    } else if (kind == "left-empty")
        svd.left = linalg::Matrix<Real>();
    else if (kind == "left-rows")
        svd.left = resized(svd.left, rows + by, n);
    else if (kind == "left-columns")
        svd.left = resized(svd.left, rows, n + by);
    else if (kind == "right-rows")
        svd.right_transpose = resized(svd.right_transpose, n + by, n);
    else if (kind == "right-columns")
        svd.right_transpose = resized(svd.right_transpose, n, n + by);
    else if (kind == "values-size") {
        linalg::Vector<Real> values(n + by);
        for (Index k = 0; k < n + by; ++k)
            values(k) = k < n ? svd.values(k) : Real(0);
        svd.values = std::move(values);
    } else
        return false;
    return true;
}

// A nonzero `error` spoils the factors before their defects are measured.
template <RealScalar Real>
LeastSquares<Real> solver_of(Shapes<Real>& shapes, Index sites, Index bits, const std::string& kind,
                             const Real& error) {
    LeastSquares<Real> solver(shapes, sites, bits);
    if (error == 0)
        return solver;
    linalg::ThinSvd<Real> svd = std::move(solver.svd);
    if (spoil(svd, kind, error < 0 ? -1 : 1))
        return LeastSquares<Real>(shapes, sites, bits, std::move(svd));
    // A scaled orthonormal factor keeps the product by a scaled value.
    const Real one(1), scale(one + error);
    for (Index k = 0; k < svd.values.size(); ++k) {
        if (kind == "value") {
            svd.values(k) *= scale;
            continue;
        }
        svd.values(k) /= scale;
        if (kind == "left")
            for (Index i = 0; i < svd.left.rows(); ++i)
                svd.left(i, k) *= scale;
        else if (kind == "right")
            for (Index j = 0; j < svd.right_transpose.columns(); ++j)
                svd.right_transpose(k, j) *= scale;
        else
            throw std::runtime_error("Unknown factor " + kind);
    }
    return LeastSquares<Real>(shapes, sites, bits, std::move(svd));
}

template <RealScalar Real>
void fits(const Line<Real>& line, int degree, Index sites, Index bits, const std::string& kind,
          const Real& error) {
    Shapes<Real> shapes(line);
    const LeastSquares<Real> solver = solver_of(shapes, sites, bits, kind, error);
    std::cout << "rank " << solver.rank << "\nsingular";
    for (Index k = 0; k < solver.columns; ++k)
        print(Stored<Real>{solver.svd.values(k), solver.eta.value});
    std::cout << "\ncharge"; // upper bounds behind every distance below
    for (const Ball<Real>* x : {&solver.matrix, &solver.product, &solver.charge.left,
                                &solver.charge.right, &solver.eta, &solver.charge.angle})
        print(*x);
    for (int chebyshev = 0; chebyshev < 2; ++chebyshev)
        for (int m = 0; m <= degree; ++m) {
            const auto fit = solver(scaled_polynomial<Real>(m, chebyshev == 1));
            std::cout << "\ncoefficients";
            for (const Real& c : fit.coefficients)
                print(Stored<Real>{c, fit.uncertainty});
            std::cout << "\nnorms";
            for (const Ball<Real>& x : fit.norms)
                print(x);
            std::cout << "\nrecord";
            print(fit.holdout);
        }
}

// Constant, then cosine and Gaussian at centers 0 and 1/3: all sampling
// defects, then all pairs (multiplier, function).
template <RealScalar Real> void smooth(const Line<Real>& line, Index scale, Index j) {
    using B = Ball<Real>;
    const SmoothAction<Real> measure(line);
    const B s = B::integer(scale), third = B::integer(1) / B::integer(3);
    const std::vector<SmoothTest<Real>> tests{{SmoothKind::constant, B()},
                                              {SmoothKind::cosine, B()},
                                              {SmoothKind::cosine, third},
                                              {SmoothKind::gaussian, B()},
                                              {SmoothKind::gaussian, third}};
    std::vector<B> means;
    std::cout << "smooth";
    for (const auto& f : tests) {
        means.push_back(measure.mean(f, s, j));
        print(measure.sample(f, means.back(), s, j));
    }
    for (std::size_t u = 0; u < tests.size(); ++u)
        for (std::size_t f = 0; f < tests.size(); ++f)
            print(measure.action(tests[u], means[u], tests[f], means[f], s, j));
}

template <RealScalar Real> void command(const Line<Real>& line, const std::string& name) {
    if (name == "point") {
        const Index j = count();
        const std::string t = word();
        const Real huge = scalar_traits<Real>::largest(), infinite = huge * 2;
        const Evaluation<Real> x = evaluate(line, j,
                                            t == "infinite" ? infinite
                                            : t == "nan"    ? Real(infinite - infinite)
                                                            : store<Real>(parse_dyadic(t)).value);
        std::cout << name;
        print(x.value);
        print(x.first);
        print(x.second);
    } else if (name == "moment") {
        const Index j = count();
        const Stored<Real> x = moment(line, j, static_cast<int>(count()));
        std::cout << name;
        print(x);
    } else if (name == "integral") {
        const Stored<Real> x = integral(line, count());
        std::cout << name;
        print(x);
    } else if (name == "metric") {
        const auto& x = line.metric;
        std::cout << name << ' ' << x.values.size();
        for (const Real* y : {&x.arithmetic, &x.omitted, &x.transfer, &x.defect})
            print(Stored<Real>{*y, Real(0)});
    } else if (name == "overlap") {
        const Index j = count();
        const Stored<Real> x = overlap(line, j, count());
        std::cout << name;
        print(x);
    } else if (name == "records") {
        const int degree = static_cast<int>(count());
        records(line, degree, number<Real>().value);
    } else if (name == "coarse") { // the coefficients behind record 2
        Shapes<Real> shapes(line);
        std::cout << name;
        for (const Ball<Real>& x :
             Polynomials<Real>(shapes, static_cast<int>(count())).coefficients)
            print(x);
    } else if (name == "integrals") { // before division by the area
        const SmoothAction<Real> measure(line);
        const Ball<Real> scale = Ball<Real>::integer(count());
        const Index j = count();
        std::cout << name;
        for (const SmoothKind kind :
             {SmoothKind::constant, SmoothKind::cosine, SmoothKind::gaussian})
            print(measure.integral(
                {mahoqc::gausslet::detail::smooth_term<Real>({kind, Ball<Real>()}, scale)}, j));
    } else if (name == "fit") {
        const int degree = static_cast<int>(count());
        const Index sites = count();
        const Index bits = count();
        const std::string kind = word();
        fits(line, degree, sites, bits, kind, number<Real>().value);
    } else if (name == "smooth") {
        const Index scale = count();
        smooth(line, scale, count());
    } else if (name == "locality") {
        const Locality<Real> x = locality(line, number<Real>().value);
        std::cout << name << ' ' << x.radius;
        for (const Ball<Real>* y :
             {&x.first, &x.second, &x.outside, &x.beyond, &x.before, &x.above})
            print(*y);
        std::cout << "\nquadrature " << x.nodes << ' ' << x.last;
        print(x.quadrature);
        print(x.dropped);
    } else if (name == "shape") { // one shape at a dyadic position
        const Index numerator = count();
        const int shift = static_cast<int>(count());
        const Index j = count();
        const int r = static_cast<int>(count());
        Shapes<Real> shapes(line);
        const Ball<Real> x = shapes({numerator, shift}, j, r);
        std::cout << name;
        print(x);
    } else if (name == "lag") { // the row without the domain of the line
        const Index j = count();
        const Stored<Real> x = overlap(line.metric, j, count());
        std::cout << name;
        print(x);
    } else if (name == "polynomial") {
        const int m = static_cast<int>(count());
        const auto p = scaled_polynomial<Real>(m, count() == 1);
        std::cout << name;
        for (const Ball<Real>& x : p)
            print(x);
    } else if (name == "binomial") {
        const int n = static_cast<int>(count());
        const Ball<Real> x = mahoqc::gausslet::detail::binomial<Real>(n, static_cast<int>(count()));
        std::cout << name;
        print(x);
    } else if (name == "receive") { // one tap declared at this first site
        const Dyadic one{false, "1", 0};
        const auto x = receive<Real>(count(), {one}, 1, line.expansion.width, {});
        std::cout << name << ' ' << x.taps.values.size() << '\n';
        return;
    } else if (name == "row") {
        Amplitudes<Real> taps = line.expansion;
        taps.taps.first = count();
        const auto x = gram_row(taps, line.fine, line.budgets.metric);
        std::cout << name << ' ' << x.values.size() << '\n';
        return;
    } else if (name == "store" || name == "less" || name == "more") {
        const Dyadic x{false, "1", count()}, one{false, "1", 0};
        using mahoqc::gausslet::detail::magnitude_less;
        const Real y = name == "store"  ? store<Real>(x).value
                       : name == "less" ? Real(magnitude_less(x, one) ? 1 : 0)
                                        : Real(magnitude_less(one, x) ? 1 : 0);
        std::cout << name;
        print(Stored<Real>{y, Real(0)});
    } else if (name == "kernel") { // one kernel at an offset; cut 0 is that of the measurements
        const Real f = number<Real>().value, cut = number<Real>().value;
        const Shapes<Real> shapes = cut > 0 ? Shapes<Real>(line, cut) : Shapes<Real>(line);
        const auto k = mahoqc::gausslet::detail::kernel(shapes.shape, line.fine, Ball<Real>(f),
                                                        shapes.cut, shapes.loose);
        std::cout << name << ' ' << k.reach << ' ' << k.limited;
        print(Stored<Real>{k.tail, k.ratio});
        for (const auto& row : k.rows)
            for (const Ball<Real>& x : row)
                print(x);
    } else {
        throw std::runtime_error("Unknown probe command " + name);
    }
    std::cout << '\n';
}

template <RealScalar Real> Ball<Real> ball() {
    const Real x = store<Real>(parse_dyadic(word())).value;
    return Ball<Real>(x, store<Real>(parse_dyadic(word())).value);
}

// Single operations for exact replay.
template <RealScalar Real> void operations() {
    using B = Ball<Real>;
    for (std::string name; std::cin >> name;) {
        const B x = ball<Real>(), y = ball<Real>();
        // left, right, kept, next (radii zero) and the matrix defect; four norms
        std::vector<B> more;
        if (name == "distance")
            for (int k = 0; k < 7; ++k)
                more.push_back(ball<Real>());
        const Index stride = name == "locate" ? count() : 0, site = stride ? count() : 0;
        try {
            B z;
            if (name == "locate") {
                const auto at = mahoqc::gausslet::detail::locate(x, stride, site, y.value);
                std::cout << name << ' ' << at.center;
                print(at.rest);
                std::cout << '\n';
                continue;
            }
            if (name == "distance")
                z = B(mahoqc::gausslet::detail::Perturbation<Real>(x, y, more[0], more[1], more[2])
                          .distance(more[3], more[4], more[5], more[6]));
            else if (name == "add")
                z = x + y;
            else if (name == "subtract")
                z = x - y;
            else if (name == "multiply")
                z = x * y;
            else if (name == "divide")
                z = x / y;
            else if (name == "root")
                z = root(x);
            else if (name == "exponential")
                z = exponential(x);
            else if (name == "cosine")
                z = phase(x).c;
            else if (name == "sine")
                z = phase(x).s;
            else if (name == "half-erfc")
                z = mahoqc::gausslet::detail::half_erfc(x);
            else if (name == "erf-series")
                z = mahoqc::gausslet::detail::erf_series(x);
            else if (name == "pi")
                z = B::pi();
            else if (name == "widen")
                z = widen(x, y.value);
            else
                throw std::runtime_error("Unknown operation " + name);
            std::cout << name;
            print(z);
            std::cout << '\n';
        } catch (const Error& e) {
            std::cout << "error " << to_string(e.kind()) << ' ' << e.what() << '\n';
        }
    }
}

// Commands read all their input before they can fail.
template <RealScalar Real> void run(bool line_probe) {
    if (!line_probe)
        return operations<Real>();
    const Line<Real> line = read_line<Real>();
    std::cout << "line\n";
    for (std::string name; std::cin >> name;) {
        try {
            command(line, name);
        } catch (const Error& e) {
            std::cout << "error " << to_string(e.kind()) << ' ' << e.what() << '\n';
        }
    }
}
} // namespace

// An error of the line itself is reported on standard output with status 3.
int main(int argc, char** argv) try {
    if (argc != 2 && argc != 3)
        return 2;
    const bool line_probe = argc == 2; // any further word: single operations
    std::ios::sync_with_stdio(false);
    const int bits = std::stoi(argv[1]);
    establish_numerical_context({bits >= 256 ? bits : 256});
#if defined(MAHOQC_ENABLE_MPFR)
    if (bits >= 256)
        run<MultiPrecision>(line_probe);
    else
#endif
#if defined(MAHOQC_ENABLE_BINARY128)
        if (bits == 113)
        run<Binary128>(line_probe);
    else
#endif
        if (bits == 24)
        run<Binary32>(line_probe);
    else if (bits == 53)
        run<Binary64>(line_probe);
    else
        return 2;
    return std::cout.flush() ? 0 : 1;
} catch (const Error& e) {
    std::cout << "error " << to_string(e.kind()) << ' ' << e.what() << '\n';
    return 3;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
