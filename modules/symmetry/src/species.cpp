#include "spaces.hpp"

namespace mahoqc::symmetry {
namespace detail {
// SYM-EQ-003. Check the handover before indexing by any product.
template <RealScalar R> Indices partition(const PointGroup<R>& g) {
    Index n = std::ssize(g.operations);
    require(n > 0 && std::ssize(g.products) == n && std::ssize(g.inverses) == n,
            "Missing group algebra");
    auto mul = [&](Index i, Index j) { return g.products[slot(i)][slot(j)]; };
    for (Index i = 0; i < n; ++i) {
        const auto& row = g.products[slot(i)];
        Index inv = g.inverses[slot(i)];
        require(std::ssize(row) == n && inv >= 0 && inv < n && row[0] == i && row[slot(inv)] == 0,
                "Invalid inverse or identity");
        for (Index h : row)
            require(h >= 0 && h < n, "Invalid product");
    }
    Indices cls(slot(n), -1);
    Index next = 0;
    for (Index i = 0; i < n; ++i) {
        std::set<Index> orbit;
        for (Index j = 0; j < n; ++j) {
            orbit.insert(mul(mul(j, i), g.inverses[slot(j)]));
            for (Index k = 0; k < n; ++k)
                if (mul(mul(i, j), k) != mul(i, mul(j, k)))
                    require(false, "Nonassociative group product");
        }
        if (cls[slot(i)] >= 0)
            continue;
        require(next < std::ssize(g.classes) &&
                    g.classes[slot(next)] == Indices(orbit.begin(), orbit.end()),
                "Incorrect conjugacy class");
        for (Index x : orbit)
            cls[slot(x)] = next;
        ++next;
    }
    require(next == std::ssize(g.classes), "Excess classes");
    return cls;
}
// SYM-EQ-104. Count products first; each normalized class indicator
// contributes one inverse square root, the averaging class one inverse size.
template <RealScalar R>
Matrix<R> central(const PointGroup<R>& g, const Indices& cls, const Indices& c) {
    Index k = std::ssize(g.classes);
    Matrix<R> m(k, k);
    for (Index h : c)
        for (Index x = 0; x < std::ssize(cls); ++x)
            m(cls[slot(g.products[slot(h)][slot(x)])], cls[slot(x)]) += R(1);
    auto size = [&](Index i) { return number<R>(std::ssize(g.classes[slot(i)])); };
    for (Index i = 0; i < k; ++i)
        for (Index j = 0; j < k; ++j)
            m(i, j) /= number<R>(std::ssize(c)) * math::sqrt(R(size(i) * size(j)));
    return m;
}
template <RealScalar R>
std::vector<Member<R>> characters(const PointGroup<R>& g, const Indices& cls, R& gap) {
    Index n = std::ssize(cls), k = std::ssize(g.classes), stride = 1;
    auto paired = [&](Index i) { return cls[slot(g.inverses[slot(i)])] != cls[slot(i)]; };
    for (Index i = 0; i < n; ++i)
        if (paired(i))
            stride = 2;
    Index dim = stride * k;
    R tol = gate<R>(dim);
    std::vector<Matrix<R>> spaces;
    spaces.push_back(eye<R>(dim));
    for (const auto& c : g.classes) {
        if (std::ssize(spaces) == k)
            break;
        if (!c.front() || cls[slot(g.inverses[slot(c.front())])] < cls[slot(c.front())])
            continue;
        auto a = central(g, cls, c);
        for (int sine = 0; sine <= int(paired(c.front())); ++sine) {
            Matrix<R> h(dim, dim);
            for (Index i = 0; i < k; ++i)
                for (Index j = 0; j < k; ++j) {
                    if (sine) {
                        h(i, j + k) = (a(i, j) - a(j, i)) / R(2);
                        h(i + k, j) = -h(i, j + k);
                    } else {
                        h(i, j) = (a(i, j) + a(j, i)) / R(2);
                        if (stride == 2)
                            h(i + k, j + k) = h(i, j);
                    }
                }
            std::vector<Matrix<R>> refined;
            for (auto& w : spaces) {
                if (w.columns() == stride) {
                    refined.push_back(std::move(w));
                    continue;
                }
                auto b = mm(w, mm(h, w), true);
                auto v = diagonalize(b, tol);
                auto steps = clusters(v.size(), [&](Index i) { return v(i); }, tol, &gap);
                if (steps.size() == 2) {
                    refined.push_back(std::move(w));
                    continue;
                }
                auto split = mm(w, b);
                for (std::size_t i = 1; i < steps.size(); ++i) {
                    Index width = steps[i] - steps[i - 1];
                    require(width % stride == 0, "Broken complex eigenspace");
                    Matrix<R> u = columns(split, steps[i - 1], width);
                    if (stride == 2)
                        u = seeds(mm(u, u, false, true), width / 2, tol, true);
                    refined.push_back(std::move(u));
                }
            }
            spaces = std::move(refined);
        }
    }
    require(std::ssize(spaces) == k, "Unresolved joint character spaces");
    std::vector<Member<R>> rows(slot(k));
    for (const auto& c : g.classes) {
        auto a = central(g, cls, c);
        for (Index t = 0; t < k; ++t) {
            auto& w = spaces[slot(t)];
            Entry<R> z;
            Vector<R> image(dim);
            for (Index i = 0; i < k; ++i)
                for (Index j = 0; j < k; ++j)
                    if (a(i, j) != 0) {
                        image(i) += a(i, j) * w(j, 0);
                        if (stride == 2)
                            image(i + k) += a(i, j) * w(j + k, 0);
                    }
            R length = balanced<R>(0, dim, [&](Index i) -> R { return w(i, 0) * w(i, 0); });
            z.real = balanced<R>(0, dim, [&](Index i) -> R { return w(i, 0) * image(i); }) / length;
            if (stride == 2)
                z.imag = balanced<R>(0, k,
                                     [&](Index i) -> R {
                                         return w(i, 0) * image(i + k) - w(i + k, 0) * image(i);
                                     }) /
                         length;
            rows[slot(t)].characters.push_back(z);
        }
    }
    for (auto& row : rows) {
        R sum = 0;
        for (Index i : cls) {
            auto z = row.characters[slot(i)];
            sum += z.real * z.real + z.imag * z.imag;
        }
        R d = math::sqrt(R(number<R>(n) / sum));
        row.degree = integer(d, n, R(gate<R>(n) * d));
        require(row.degree > 0 && row.degree <= n / row.degree, "Invalid degree");
        for (auto& z : row.characters) {
            z.real *= number<R>(row.degree);
            z.imag *= number<R>(row.degree);
        }
    }
    return rows;
}
// SYM-EQ-105. Right restrictions split multiplicities; left restrictions
// on the selected copy give the actual matrices in operation order.
template <RealScalar R>
void model(Member<R>& row, const PointGroup<R>& g, const Indices& cls, R& gap) {
    Index n = std::ssize(cls), d = row.degree;
    R tol = gate<R>(n);
    Matrix<R> p(n, n);
    for (Index i = 0; i < n; ++i) {
        auto z = row.characters[slot(cls[slot(i)])];
        require(math::abs(z.imag) <= number<R>(d) * tol, "Nonreal character for real model");
        for (Index j = 0; j < n; ++j)
            p(g.products[slot(i)][slot(j)], j) = number<R>(d) * z.real / number<R>(n);
    }
    require(skew_norm(p) <= tol && frob(difference(mm(p, p), p)) <= tol,
            "Regular projector defect");
    Matrix<R> w = seeds(std::move(p), d * d, tol);
    while (w.columns() > d) {
        Index old = w.columns();
        for (Index h = 1; h < n; ++h) {
            Matrix<R> moved(n, old);
            for (Index i = 0; i < n; ++i)
                for (Index j = 0; j < old; ++j)
                    moved(i, j) = (w(g.products[slot(i)][slot(h)], j) +
                                   w(g.products[slot(i)][slot(g.inverses[slot(h)])], j)) /
                                  R(2);
            auto b = mm(w, moved, true);
            auto v = diagonalize(b, tol);
            auto cuts = clusters(old, [&](Index i) { return v(i); }, tol, &gap);
            if (cuts.size() == 2)
                continue;
            require(cuts[1] % d == 0, "Invalid regular split");
            auto u = mm(w, columns(b, 0, cuts[1]));
            w = seeds(mm(u, u, false, true), cuts[1], tol);
            break;
        }
        require(w.columns() < old, "Stalled regular split");
    }
    for (const auto& map : g.products)
        for (Index j = 0; j < d; ++j)
            for (Index i = 0; i < d; ++i) {
                R s = balanced<R>(0, n, [&](Index x) -> R { return w(map[slot(x)], i) * w(x, j); });
                row.matrices.push_back({s, R(0)});
            }
}
template <RealScalar R>
void certify(Member<R>& r, const PointGroup<R>& g, const Indices& cls, SpeciesSet<R>& out) {
    Index d = r.degree, n = std::ssize(cls);
    R tol = gate<R>(d), scale = number<R>(d);
    auto m = [&](Index x, Index i, Index j) -> const Entry<R>& {
        return r.matrices[slot((x * d + j) * d + i)];
    };
    for (Index x = 0; x < n; ++x) {
        Entry<R> tr;
        R adj = 0, id = 0, unitary = 0;
        for (Index i = 0; i < d; ++i) {
            tr.real += m(x, i, i).real;
            tr.imag += m(x, i, i).imag;
            for (Index j = 0; j < d; ++j) {
                auto a = m(x, i, j), b = m(g.inverses[slot(x)], j, i);
                R u = a.real - b.real, v = a.imag + b.imag;
                adj += u * u + v * v;
                // Models of degree greater than one are real; for a
                // complex scalar the Gram entry is its squared modulus.
                R gram = R(i == j ? -1 : 0);
                for (Index k = 0; k < d; ++k)
                    gram += m(x, k, i).real * m(x, k, j).real + m(x, k, i).imag * m(x, k, j).imag;
                unitary += gram * gram;
                if (!x) {
                    u = a.real - R(i == j ? 1 : 0);
                    id += u * u + a.imag * a.imag;
                }
            }
        }
        require(math::sqrt(unitary) <= tol, "Representation unitarity failure");
        require(math::sqrt(adj) <= tol && math::sqrt(id) <= tol,
                "Inverse adjoint or identity failure");
        auto z = r.characters[slot(cls[slot(x)])];
        R err = math::abs(R(z.real - tr.real)) + math::abs(R(z.imag - tr.imag));
        require(err <= gate<R>(n) * scale, "Representation trace failure");
        out.trace_defect = math::max(out.trace_defect, err);
        for (Index y = 0; y < n; ++y) {
            Index xy = g.products[slot(x)][slot(y)];
            R sum = 0;
            for (Index j = 0; j < d; ++j)
                for (Index i = 0; i < d; ++i) {
                    R u = -m(xy, i, j).real, v = -m(xy, i, j).imag;
                    for (Index k = 0; k < d; ++k) {
                        const auto& a = m(x, i, k);
                        const auto& b = m(y, k, j);
                        u += a.real * b.real;
                        if (d == 1) {
                            u -= a.imag * b.imag;
                            v += a.imag * b.real + a.real * b.imag;
                        }
                    }
                    sum += u * u + v * v;
                }
            R residual = math::sqrt(sum);
            if (!(residual <= tol))
                require(false, "Representation product failure at (" + std::to_string(x) + "," +
                                   std::to_string(y) + ") defect=" + format_decimal(residual) +
                                   " gate=" + format_decimal(tol));
            out.product_defect = math::max(out.product_defect, residual);
        }
    }
}
// SYM-EQ-004. One column per matrix coefficient. Check the entire
// complex catalogue, not the merged real species.
template <RealScalar R> void coefficients(const std::vector<Member<R>>& rows, Index n) {
    Matrix<R> real(n, n), imaginary(n, n);
    Index col = 0;
    bool complex = false;
    for (const auto& row : rows) {
        const Index width = row.degree * row.degree;
        R factor = math::sqrt(R(number<R>(row.degree) / number<R>(n)));
        for (Index j = 0; j < width; ++j, ++col)
            for (Index x = 0; x < n; ++x) {
                const Entry<R>& z = row.matrices[slot(x * width + j)];
                real(x, col) = factor * z.real;
                imaginary(x, col) = factor * z.imag;
                complex = complex || z.imag != 0;
            }
    }
    auto gram = mm(real, real, true);
    if (complex) {
        accumulate(gram, mm(imaginary, imaginary, true), R(1));
        require(skew_norm(mm(real, imaginary, true)) <= gate<R>(n),
                "Imaginary coefficient overlap");
    }
    require(frob(difference(std::move(gram), eye<R>(n))) <= gate<R>(n),
            "Coefficient orthogonality failure");
}
} // namespace detail

template <RealScalar R> SpeciesSet<R> decompose(const PointGroup<R>& g) {
    using namespace detail;
    SpeciesSet<R> result;
    if (g.continuous) {
        result.rule = g.rank ? "axial_frequency" : "harmonic_degree";
        return result;
    }
    auto cls = partition(g);
    Index n = std::ssize(cls);
    R tol = gate<R>(n), order = number<R>(n);
    auto rows = characters(g, cls, result.minimum_gap);
    std::stable_sort(rows.begin(), rows.end(),
                     [](const auto& a, const auto& b) { return a.degree < b.degree; });
    // Refine equal prefixes only. Never put a fuzzy comparison into sort.
    for (Index start = 0; start < std::ssize(rows);) {
        Index end = start, d = rows[slot(start)].degree;
        while (end < std::ssize(rows) && rows[slot(end)].degree == d)
            ++end;
        Indices bounds{start, end};
        for (Index key = 0; key < 2 * std::ssize(g.classes) && std::ssize(bounds) <= end - start;
             ++key) {
            auto field = [&](const auto& r) -> R {
                const auto& z = r.characters[slot(key / 2)];
                return (key % 2 ? z.imag : z.real) / number<R>(d);
            };
            Indices finer{start};
            for (std::size_t a = 1; a < bounds.size(); ++a) {
                Index lo = bounds[a - 1], hi = bounds[a];
                std::stable_sort(rows.begin() + lo, rows.begin() + hi,
                                 [&](const auto& x, const auto& y) { return field(x) < field(y); });
                Indices cuts =
                    clusters(hi - lo, [&](Index i) -> R { return field(rows[slot(lo + i)]); }, tol);
                for (Index i : cuts)
                    if (i)
                        finer.push_back(lo + i);
            }
            bounds = std::move(finer);
        }
        require(std::ssize(bounds) == end - start + 1, "Indistinguishable characters");
        for (Index i = start; i < end; ++i)
            rows[slot(i)].label = "R" + std::to_string(d) + "." + std::to_string(i - start + 1);
        start = end;
    }
    Index total = 0;
    Indices partners(rows.size(), -1);
    for (Index i = 0; i < std::ssize(rows); ++i) {
        auto& r = rows[slot(i)];
        Index d = r.degree;
        require(d * d <= n - total, "Degree sum overflow");
        total += d * d;
        R fs = 0, imag = 0;
        for (Index x = 0; x < n; ++x) {
            auto z = r.characters[slot(cls[slot(g.products[slot(x)][slot(x)])])];
            fs += z.real;
            imag += z.imag;
        }
        require(math::abs(imag) <= order * tol, "Nonreal indicator");
        Index indicator = integer(R(fs / order), 1, tol);
        for (Index j = 0; j < std::ssize(rows); ++j) {
            R a = 0, b = 0;
            bool conjugate = true;
            for (Index h : cls) {
                auto x = r.characters[slot(h)], y = rows[slot(j)].characters[slot(h)];
                a += x.real * y.real + x.imag * y.imag;
                b += x.real * y.imag - x.imag * y.real;
                if (math::abs(R(x.real - y.real)) + math::abs(R(x.imag + y.imag)) > tol)
                    conjugate = false;
            }
            R e = math::abs(R(a / order - R(i == j ? 1 : 0))) + math::abs(R(b / order));
            require(e <= tol, "Character orthogonality failure");
            result.character_defect = math::max(result.character_defect, e);
            if (!indicator && conjugate && i != j)
                partners[slot(i)] = j;
        }
        if (indicator)
            model(r, g, cls, result.minimum_gap);
        else {
            require(d == 1 && partners[slot(i)] >= 0, "Missing scalar conjugate");
            for (Index h : cls)
                r.matrices.push_back(r.characters[slot(h)]);
        }
        certify(r, g, cls, result);
    }
    require(total == n, "Incomplete degree sum");
    coefficients(rows, n);
    for (Index i = 0; i < std::ssize(rows); ++i) {
        Index j = partners[slot(i)];
        if (j >= 0 && j < i)
            continue;
        auto& r = rows[slot(i)];
        Species<R> s{r.label, r.degree, {}};
        s.members.push_back(std::move(r));
        if (j >= 0) {
            require(partners[slot(j)] == i, "Inconsistent pairing");
            s.dimension = 2;
            s.label = "E(" + s.label + "," + rows[slot(j)].label + ")";
            s.members.push_back(std::move(rows[slot(j)]));
        }
        result.species.push_back(std::move(s));
    }
    return result;
}
#define INSTANTIATE(R) template SpeciesSet<R> decompose(const PointGroup<R>&)
INSTANTIATE(std::type_identity_t<Binary32>);
INSTANTIATE(std::type_identity_t<Binary64>);
#ifdef MAHOQC_ENABLE_BINARY128
INSTANTIATE(std::type_identity_t<Binary128>);
#endif
#ifdef MAHOQC_ENABLE_MPFR
INSTANTIATE(std::type_identity_t<MultiPrecision>);
#endif
#undef INSTANTIATE
} // namespace mahoqc::symmetry
