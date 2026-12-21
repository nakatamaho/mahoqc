#include "shells.hpp"

namespace mahoqc::symmetry {
namespace detail {
template <RealScalar R>
void check_catalogue(const PointGroup<R>& g, const SpeciesSet<R>& catalogue) {
    if (g.continuous) {
        require(catalogue.species.empty() &&
                    catalogue.rule == (g.rank ? "axial_frequency" : "harmonic_degree"),
                "Wrong continuous catalogue");
        return;
    }
    Index n = std::ssize(g.operations);
    require(n > 0 && catalogue.rule.empty(), "Wrong finite catalogue");
    const R tol = gate<R>(n);
    auto conjugates = [&](const auto& a, const auto& b) {
        for (std::size_t i = 0; i < a.size(); ++i)
            require(math::abs(R(a[i].real - b[i].real)) + math::abs(R(a[i].imag + b[i].imag)) <=
                        tol,
                    "Inconsistent conjugate members");
    };
    std::set<std::string> labels, members;
    for (const auto& species : catalogue.species) {
        require(labels.insert(species.label).second, "Duplicate species label");
        bool pair = species.members.size() == 2;
        require(pair || species.members.size() == 1, "Wrong species member count");
        for (const auto& model : species.members) {
            require(members.insert(model.label).second, "Duplicate member label");
            Index d = model.degree;
            require(d > 0 && d <= n / d && species.dimension == (pair ? 2 : d) &&
                        (!pair || d == 1) && std::ssize(model.matrices) / n == d * d &&
                        std::ssize(model.matrices) % n == 0 &&
                        model.characters.size() == g.classes.size(),
                    "Wrong representation dimensions");
        }
        if (pair) {
            const auto& a = species.members.front();
            const auto& b = species.members.back();
            conjugates(a.characters, b.characters);
            conjugates(a.matrices, b.matrices);
        }
    }
}

// SYM-EQ-009. Preserve every positive weight in the leakage test, even
// below the canonical cutoff. The metric and the retained span are distinct.
template <RealScalar R> struct Builder {
    const BasisSet<R>& basis;
    const Matrix<R>& s;
    Matrix<R> x;
    Index k, rank, offset = 0;
    R tol;
    Matrix<R> sx, root;
    Adaptation<R> out;
    std::string diagnostic(const R& defect, const R& bound) const {
        return " rank=" + std::to_string(rank) + " defect=" + format_decimal(defect) +
               " gate=" + format_decimal(bound);
    }
    void check(const char* message, const R& defect, const R& bound) const {
        if (!(defect <= bound))
            require(false, message + diagnostic(defect, bound));
    }
    Builder(const BasisSet<R>& b, const Matrix<R>& overlap, const Matrix<R>& transform,
            FrameMode mode)
        : basis(b), s(overlap), x(transform.clone()), k(s.rows()), rank(x.columns()),
          tol(gate<R>(k)), sx(mm(s, x)), root(s.clone()) {
        out.retained = Matrix<R>(rank, rank);
        Vector<R> values = diagonalize(root, R(tol * frob(s)), true);
        require(values(0) >= -R(64) * scalar_traits<R>::epsilon() * math::max(R(1), values(k - 1)),
                "Indefinite AO metric");
        for (Index j = 0; j < k; ++j) {
            R weight = math::sqrt(math::max(R(0), values(j)));
            for (Index i = 0; i < k; ++i)
                root(i, j) *= weight;
        }
        // SYM-EQ-009: correct only within the retained span. Even an
        // initially passing Gram defect can double in A_g^T A_g - I.
        auto id = eye<R>(rank);
        auto error = difference(mm(x, sx, true), id);
        R defect = frob(error);
        if (mode == FrameMode::refine) {
            for (int step = 0; step < 2; ++step) {
                auto correction = id.clone();
                accumulate(correction, error, -R(1) / R(2));
                auto next = mm(x, correction), snext = mm(s, next);
                auto residual = difference(mm(next, snext, true), id);
                R updated = frob(residual);
                if (step && updated >= defect)
                    break;
                x = std::move(next);
                sx = std::move(snext);
                error = std::move(residual);
                defect = updated;
                if (R(2) * defect <= tol)
                    break;
            }
        }
        check("Invalid retained metric", defect, tol);
    }
    enum class Test { operation, generator, unit };
    Matrix<R> compress(const Matrix<R>& t, Test test = Test::operation, Index scale = 1) {
        auto tx = mm(t, x), a = mm(sx, tx, true);
        R bound = number<R>(scale) * tol;
        R leakage = frob(mm(root, difference(std::move(tx), mm(x, a)), true));
        out.leakage = math::max(out.leakage, leakage);
        R limit = bound * math::sqrt(number<R>(rank));
        if (leakage > limit) {
            if (rank == k)
                throw Error(ErrorKind::numerical_failure,
                            "Full-rank action lost numerical closure" + diagnostic(leakage, limit));
            throw Error(ErrorKind::invalid_input,
                        "Nonclosed overlap cutoff; leakage" + diagnostic(leakage, limit), "basis");
        }
        if (test == Test::operation) {
            check("AO metric is not invariant", frob(difference(mm(t, mm(s, t), true), s)),
                  tol * frob(s));
            check("Retained orthogonality failure", frob(difference(mm(a, a, true), eye<R>(rank))),
                  tol);
        }
        if (test == Test::generator) {
            check("Retained generator metric failure", skew_norm(a, 1), bound);
            check("AO generator metric failure", skew_norm(mm(s, t), 1), bound * frob(s));
        }
        return a;
    }
    void append(const std::string& name, const std::vector<Matrix<R>>& rows, bool paired = false) {
        Index d = std::ssize(rows), m = rows.front().columns();
        require(m <= (rank - offset) / d, "Excess adapted columns");
        out.blocks.push_back({name, d, m, offset, paired});
        for (const auto& row : rows)
            for (Index j = 0; j < m; ++j) {
                for (Index i = 0; i < rank; ++i)
                    out.retained(i, offset) = row(i, j);
                ++offset;
            }
    }
    // SYM-EQ-007,011. Only units in the first column are needed.
    void transfer(const std::string& label, std::vector<Matrix<R>>& units, Index copies) {
        auto first = seeds(units.front().clone(), copies, tol);
        std::vector<Matrix<R>> rows;
        rows.push_back(std::move(first));
        for (std::size_t i = 1; i < units.size(); ++i)
            rows.push_back(mm(units[i], rows.front()));
        append(label, rows);
    }
    void finite(const PointGroup<R>& g, const SpeciesSet<R>& catalogue) {
        std::vector<Matrix<R>> actions;
        for (const auto& op : g.operations) {
            auto& map = out.shell_maps.emplace_back(match(basis, op.permutation));
            actions.push_back(compress(action(basis, op.matrix, map)));
        }
        Index order = std::ssize(actions);
        R allowance = gate<R>(std::max(k, order));
        for (const auto& members : g.classes)
            out.class_sizes.push_back(std::ssize(members));
        Indices classes(slot(order), -1);
        for (Index c = 0; c < std::ssize(g.classes); ++c)
            for (Index h : g.classes[slot(c)]) {
                require(h >= 0 && h < order && classes[slot(h)] < 0, "Invalid operation in class");
                classes[slot(h)] = c;
            }
        for (const auto& species : catalogue.species) {
            const auto& model = species.members.front();
            Index d = model.degree;
            bool pair = species.members.size() == 2;
            std::vector<Matrix<R>> units;
            for (Index i = 0; i < d; ++i)
                units.emplace_back(rank, rank);
            Matrix<R> imag(rank, rank);
            R count = 0, imag_count = 0;
            for (Index h = 0; h < order; ++h) {
                const auto& a = actions[slot(h)];
                R tr = trace(a) / number<R>(order);
                require(classes[slot(h)] >= 0, "Missing operation in class partition");
                const Entry<R>& chi = model.characters[slot(classes[slot(h)])];
                count += chi.real * tr;
                imag_count -= chi.imag * tr;
                for (Index i = 0; i < d; ++i) {
                    const Entry<R>& z = model.matrices[slot(h * d * d + i)];
                    accumulate(units[slot(i)], a, R(z.real * number<R>(d) / number<R>(order)));
                    if (pair)
                        accumulate(imag, a, R(-z.imag / number<R>(order)));
                }
            }
            R budget = allowance * number<R>(rank);
            Index copies = integer(count, rank, budget);
            require(math::abs(imag_count) <= budget, "Complex multiplicity");
            if (!pair)
                transfer(species.label, units, copies);
            else { // SYM-EQ-005: sqrt(2) Re v and -sqrt(2) Im v.
                require(d == 1 && copies <= rank / 2, "Invalid paired multiplicity");
                Matrix<R> p(2 * rank, rank);
                for (Index i = 0; i < rank; ++i)
                    for (Index j = 0; j < rank; ++j) {
                        p(i, j) = units[0](i, j);
                        p(i + rank, j) = imag(i, j);
                    }
                Matrix<R> v = seeds(std::move(p), copies, gate<R>(2 * k), true);
                std::vector<Matrix<R>> rows;
                for (Index b = 0; b < 2; ++b) {
                    auto& row = rows.emplace_back(rank, copies);
                    R factor = math::sqrt(R(2)) * R(b ? -1 : 1);
                    for (Index j = 0; j < copies; ++j)
                        for (Index i = 0; i < rank; ++i)
                            row(i, j) = factor * v(i + b * rank, 2 * j);
                }
                append(species.label, rows, true);
            }
            // Certify the common copy frame, not just its span.
            auto& block = out.blocks.back();
            block.descriptor = FiniteSpecies{out.blocks.size() - 1};
            Index width = block.dimension * copies;
            if (!width)
                continue;
            auto v = columns(out.retained, block.offset, width);
            for (Index h = 0; h < order; ++h) {
                auto residual = mm(actions[slot(h)], v);
                for (Index j = 0; j < block.dimension; ++j)
                    for (Index i = 0; i < block.dimension; ++i) {
                        Entry<R> z = model.matrices[slot(pair ? h : h * d * d + j * d + i)];
                        R coeff = pair && i != j ? (i ? z.imag : R(-z.imag)) : z.real;
                        for (Index c = 0; c < copies; ++c)
                            for (Index u = 0; u < rank; ++u)
                                residual(u, j * copies + c) -= coeff * v(u, i * copies + c);
                    }
                check("Partner transfer failure", frob(residual),
                      allowance * math::sqrt(number<R>(width)));
            }
        }
        for (auto& a : actions) out.checks.emplace_back(std::move(a), 1);
    }
    // One set of radial combinations for all 2l+1 rows. Elimination on
    // the first row is simultaneously applied to each partner matrix.
    void atom(const std::vector<Index>& degrees, const Matrix<R>& polys, int maximum) {
        for (int axis = 0; axis < 2; ++axis) {
            Frame<R> q{};
            q[slot(axis + 1)][slot((axis + 2) % 3)] = 1;
            q[slot((axis + 2) % 3)][slot(axis + 1)] = -1;
            const Index scale = std::max(1, maximum);
            out.checks.emplace_back(compress(action(basis, q, out.shell_maps.front(), true),
                                             Test::generator, scale), scale);
        }
        auto inv = identity<R>();
        for (std::size_t i = 0; i < 3; ++i)
            inv[i][i] = -1;
        out.checks.emplace_back(compress(action(basis, inv, out.shell_maps.front())), 1);
        auto projected = mm(sx, polys, true);
        for (int l = 0; l <= maximum; ++l) {
            Indices first;
            Index d = 2 * l + 1;
            for (Index j = 0; j < k;) {
                Index degree = degrees[slot(j)];
                if (degree == l)
                    first.push_back(j);
                j += 2 * degree + 1;
            }
            Index n = std::ssize(first);
            if (!n)
                continue;
            std::vector<Matrix<R>> rows;
            for (Index b = 0; b < d; ++b) {
                auto& a = rows.emplace_back(rank, n);
                for (Index j = 0; j < n; ++j)
                    for (Index i = 0; i < rank; ++i)
                        a(i, j) = projected(i, first[slot(j)] + b);
            }
            auto& a = rows.front();
            Index m = 0;
            for (; m < n; ++m) {
                Vector<R> lengths(n);
                R best = 0;
                for (Index j = m; j < n; ++j) {
                    R s2 = 0;
                    for (Index i = 0; i < rank; ++i)
                        s2 += a(i, j) * a(i, j);
                    lengths(j) = math::sqrt(s2);
                    best = math::max(best, lengths(j));
                }
                if (best <= R(2) * tol)
                    break;
                require(best > R(4) * tol, "Unresolved radial seed");
                Index pivot = m;
                while (best - lengths(pivot) > R(2) * tol)
                    ++pivot;
                R largest = 0;
                for (Index i = 0; i < rank; ++i)
                    largest = math::max(largest, math::abs(a(i, pivot)));
                Index phase = 0;
                while (largest - math::abs(a(phase, pivot)) > R(2) * tol * lengths(pivot))
                    ++phase;
                R divisor = lengths(pivot) * R(a(phase, pivot) < 0 ? -1 : 1);
                for (auto& row : rows)
                    for (Index i = 0; i < rank; ++i) {
                        std::swap(row(i, m), row(i, pivot));
                        row(i, m) /= divisor;
                    }
                for (int pass = 0; pass < 2; ++pass)
                    for (Index j = m + 1; j < n; ++j) {
                        R dot = 0;
                        for (Index i = 0; i < rank; ++i)
                            dot += a(i, m) * a(i, j);
                        for (auto& row : rows)
                            for (Index i = 0; i < rank; ++i)
                                row(i, j) -= dot * row(i, m);
                    }
            }
            if (m) {
                for (auto& row : rows)
                    row = columns(row, 0, m);
                append("l" + std::to_string(l), rows);
                out.blocks.back().descriptor = AtomicSpecies{l, l % 2 ? -1 : 1};
            }
        }
    }
    void continuous(const PointGroup<R>& g) {
        out.shell_maps.push_back(sequence(std::ssize(basis.shells())));
        if (!g.reversal.empty())
            out.shell_maps.push_back(match(basis, g.reversal));
        if (g.rank) {
            axial(g);
            return;
        }
        Indices degrees;
        Matrix<R> polys(k, k);
        Index start = 0;
        int maximum = 0;
        for (const auto& shell : basis.shells()) {
            int l = shell.angular_momentum;
            maximum = std::max(maximum, l);
            Index col = start;
            bool spherical = basis.requested() == FunctionKind::spherical;
            for (int h = l; h >= 0; h -= 2) {
                Matrix<R> u = spherical ? eye<R>(2 * h + 1) : radial<R>(l, h);
                for (Index j = 0; j < u.columns(); ++j) {
                    degrees.push_back(h);
                    for (Index i = 0; i < u.rows(); ++i)
                        polys(start + i, col) = u(i, j);
                    ++col;
                }
                if (spherical)
                    break;
            }
            start = col;
        }
        atom(degrees, polys, maximum);
    }
    void axial(const PointGroup<R>& g) {
        // SYM-EQ-008,108. In GBS-EQ-009 the even/odd k sums are the
        // cosine/sine parts of (x+i y)^m; radial factors have weight zero.
        std::map<int, AxialBlock<R>> blocks;
        for (const auto& shell : basis.shells()) {
            int l = shell.angular_momentum;
            blocks.try_emplace(l, g.axes, l, basis.requested());
        }
        int maximum = blocks.rbegin()->first;
        bool parity = !g.reversal.empty();
        Matrix<R> inversion;
        if (parity) {
            auto inv = identity<R>();
            for (std::size_t i = 0; i < 3; ++i)
                inv[i][i] = -1;
            inversion = action(basis, inv, out.shell_maps.back());
            out.checks.emplace_back(compress(inversion), 1);
        }
        for (int m = 0; m <= maximum; ++m)
            for (int sign = 1; sign >= (parity ? -1 : 1); sign -= 2) {
                std::vector<Matrix<R>> units;
                R count = 0;
                for (int b = 0; b <= (m ? 1 : 0); ++b) {
                    Matrix<R> unit(k, k);
                    Index start = 0;
                    for (const auto& shell : basis.shells()) {
                        const auto& block = blocks.at(shell.angular_momentum);
                        block.add_unit(unit, start, m, b);
                        start += block.polys.rows();
                    }
                    if (parity) {
                        accumulate(unit, mm(inversion, unit), R(sign));
                        for (Index i = 0; i < k * k; ++i)
                            unit.data()[i] /= R(2);
                    }
                    units.push_back(compress(unit, Test::unit));
                }
                count = trace(units.front());
                Index copies = integer(count, rank, R(tol * number<R>(rank)));
                if (!copies)
                    continue;
                const char* names[] = {"sigma", "pi", "delta", "phi"};
                std::string name = m < 4 ? names[m] : "m" + std::to_string(m);
                if (parity)
                    name += sign == 1 ? "_g" : "_u";
                if (!m)
                    name += "+";
                transfer(name, units, copies);
                out.blocks.back().descriptor = AxialSpecies{
                    m, parity ? std::optional(sign) : std::nullopt,
                    m == 0 ? std::optional(1) : std::nullopt};
                for (auto& unit : units) out.checks.emplace_back(std::move(unit), 1);
            }
    }
};
} // namespace detail

template <RealScalar R>
Adaptation<R> adapt(const PointGroup<R>& group, const SpeciesSet<R>& catalogue,
                    const basis::BasisSet<R>& basis, const linalg::Matrix<R>& s,
                    const linalg::Matrix<R>& x, FrameMode mode) {
    using namespace detail;
    if (basis.requested() == FunctionKind::both)
        throw Error(ErrorKind::invalid_input, "Expected one function kind", "basis.functions");
    require(s.rows() == basis.function_count(basis.requested()) && s.columns() == s.rows() &&
                x.rows() == s.rows() && x.columns() > 0 && x.columns() <= x.rows(),
            "Invalid adaptation dimensions");
    check_catalogue(group, catalogue);
    Builder<R> b(basis, s, x, mode);
    if (group.continuous)
        b.continuous(group);
    else
        b.finite(group, catalogue);
    require(b.offset == b.rank, "Incomplete adapted space");
    auto& out = b.out;
    out.frame = std::move(b.x);
    out.coefficients = mm(out.frame, out.retained);
    out.metric_defect =
        frob(difference(mm(out.coefficients, mm(s, out.coefficients), true), eye<R>(b.rank)));
    b.check("Adapted metric failure", out.metric_defect, b.tol);
    b.check("Adapted retained metric failure",
            frob(difference(mm(out.retained, out.retained, true), eye<R>(b.rank))), b.tol);
    return std::move(out);
}

// CI-EQ-113: columns of the infinitesimal active rotation; shell_action
// differentiates the pullback, including the Cartesian normalization ratio.
template <RealScalar R>
linalg::Matrix<R> rotation_derivative(const basis::BasisSet<R>& basis, const Site<R>& axis) {
    Frame<R> q{};
    for (std::size_t k = 0; k < 3; ++k) {
        const std::size_t i = (k + 1) % 3, j = (k + 2) % 3;
        q[i][j] = axis[k];
        q[j][i] = -axis[k];
    }
    return detail::action(basis, q, detail::sequence(std::ssize(basis.shells())), true);
}
#define INSTANTIATE(R)                                                                             \
    template linalg::Matrix<R> rotation_derivative(const basis::BasisSet<R>&, const Site<R>&);     \
    template Adaptation<R> adapt(const PointGroup<R>&, const SpeciesSet<R>&,                       \
                                 const basis::BasisSet<R>&, const linalg::Matrix<R>&,              \
                                 const linalg::Matrix<R>&, FrameMode)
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
