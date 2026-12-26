// Included in scf.cpp's private namespace. All operators and action checks
// below use the same retained frame, including across an aufbau descent.
template <class R> R allowance(Index q) {
    const R x = math::from_integer<R>(q) * scalar_traits<R>::epsilon();
    if (x >= R(1) || R(128) * x >= R(1) - x)
        numerical("vacuous symmetry gate");
    return R(32) * x / (R(1) - x);
}

template <class R> R spectral(const Matrix<R>& a) {
    if (!finite<R>(a))
        numerical("nonfinite symmetry operator");
    const R norm = linalg::thin_svd<R>(a).values(0);
    if (!math::is_finite(norm))
        numerical("nonfinite spectral norm");
    return norm;
}

// The Frobenius test of C^T S C - 1, with metric_image = S C (or C in X).
template <class R>
bool isometric(ConstMatrixView<R> c, ConstMatrixView<R> metric_image, const R& limit) {
    const auto defect = linalg::gram_defect<R>(c, metric_image);
    return defect && *defect <= limit;
}

template <class R>
void validate_blocks(const Blocking<R>& b, Index n, Method method,
                     const std::array<Index, 2>& counts) {
    if (!b.transform || b.transform->rows() != n || b.transform->columns() != n ||
        !finite<R>(*b.transform) || (b.fixed && b.fixed->size() != b.blocks.size()))
        invalid("Invalid symmetry transform or allocation");
    if (!math::is_finite(b.invariance) || b.invariance < R(0) || !(b.invariance < R(1) / R(4)))
        invalid("Invalid limit for the invariance under symmetry");
    if (!isometric<R>(*b.transform, *b.transform, allowance<R>(n)))
        invalid("Non-isometric retained symmetry transform");
    for (const auto& [a, scale] : b.actions)
        if (a.rows() != n || a.columns() != n || scale < 1 || !finite<R>(a))
            invalid("Invalid symmetry action");
    Index offset = 0;
    std::array<Index, 2> totals{};
    for (std::size_t t = 0; t < b.blocks.size(); ++t) {
        const auto [d, m, start, pair] = b.blocks[t];
        if (d < 1 || m < 0 || start != offset || m > (n - offset) / d || (pair && d != 2))
            invalid("Invalid species block");
        offset += d * m;
        if (!b.fixed)
            continue;
        const auto& a = b.fixed.value()[t];
        for (std::size_t s = 0; s < 2; ++s) {
            if (a[s] < 0 || a[s] > m * d || a[s] % d)
                invalid("Invalid whole-copy count");
            totals[s] += a[s];
        }
        if ((method == Method::rhf && a[0] != a[1]) || (method == Method::rohf && a[0] < a[1]))
            invalid("Incompatible restricted counts");
    }
    if (offset != n || (b.fixed && totals != counts))
        invalid("Inconsistent symmetry totals");
}

// SYM-EQ-010/011 and SYM-EQ-110. Compare raw row blocks, including the
// signed off-diagonal pair, before taking any equivalent-row averages.
template <class R>
Matrix<R> checked_operator(const Blocking<R>& b, const Matrix<R>& h, const R& scale,
                           const std::string& stage) {
    Matrix<R> a = project<R>(*b.transform, h);
    auto defect = a.clone();
    for (const auto& [d, m, o, pair] : b.blocks) {
        for (Index r = 0; r < d; ++r)
            for (Index i = 0; i < m; ++i)
                for (Index j = 0; j < m; ++j) {
                    defect(o + r * m + i, o + r * m + j) -= a(o + i, o + j);
                    if (pair && r == 0) {
                        defect(o + m + i, o + j) += a(o + i, o + m + j);
                        defect(o + i, o + m + j) = R(0);
                    }
                }
    }
    const R error = spectral(defect);
    const R limit = math::max(allowance<R>(h.rows()), b.invariance) * scale;
    if (error > limit)
        numerical(stage + ": forbidden symmetry blocks, defect=" + format_decimal(error) +
                  " gate=" + format_decimal(limit));
    return a;
}

template <class R>
void check_projector(const Blocking<R>& b, ConstMatrixView<R> cols, const SpeciesBlock* species,
                     bool restart) {
    const Index n = cols.rows(), r = cols.columns();
    if (!r)
        return;
    // That a copy lies in its species is no commutator and keeps the gate; the actions are
    // orthogonal only to the invariance limit (SYM-EQ-114).
    const R gate = allowance<R>(2 * n), root = math::sqrt(math::from_integer<R>(r));
    const R contained = gate * root, commuting = math::max(gate, b.invariance) * root;
    const auto check = [&](const Matrix<R>& a, const auto& expected, const R& limit) {
        R sum = 0;
        for (Index j = 0; j < a.columns(); ++j)
            for (Index i = 0; i < n; ++i) {
                R delta = a(i, j) - expected(i, j);
                sum += delta * delta;
            }
        if (!math::is_finite(sum) || math::sqrt(sum) > limit) {
            if (restart)
                invalid("Starting orbitals violate species or projector invariance",
                        "method.guess");
            numerical("occupied spin projector violates symmetry");
        }
    };
    if (species) {
        ConstMatrixView<R> v =
            b.transform->block(0, species->offset, n, species->dimension * species->copies);
        const auto projected = product<R>(v, cols, transposed);
        check(product<R>(v, projected), cols, contained);
    }
    auto p = product<R>(cols, cols, normal, transposed);
    for (const auto& [a, scale] : b.actions)
        check(product<R>(a, p), product<R>(p, a), commuting * math::from_integer<R>(scale));
}

// Rows of a source copy may be rotated or permuted. Only the range is
// invariant; neither phases nor the new solve's copy order are prescribed.
template <class R>
void check_start(const Blocking<R>& b, const Matrix<R>& c, const std::vector<OrbitalLabel>& labels,
                 Index closed) {
    const auto bad = [] { invalid("Invalid occupied symmetry labels", "method.guess"); };
    if (std::ssize(labels) != c.columns())
        bad();
    std::map<std::pair<std::size_t, Index>, std::map<Index, Index>> copies;
    for (Index j = 0; j < c.columns(); ++j) {
        const auto [t, k, r] = labels[static_cast<std::size_t>(j)];
        if (t >= b.blocks.size() || k < 0 || k >= b.blocks[t].copies || r < 0 ||
            r >= b.blocks[t].dimension || !copies[{t, k}].emplace(r, j).second)
            bad();
    }
    for (const auto& [key, rows] : copies) {
        const auto& block = b.blocks[key.first];
        if (std::ssize(rows) != block.dimension)
            bad();
        Matrix<R> v(c.rows(), block.dimension);
        for (auto [r, j] : rows) {
            if ((j < closed) != (rows.begin()->second < closed))
                bad();
            for (Index i = 0; i < c.rows(); ++i)
                v(i, r) = c(i, j);
        }
        check_projector<R>(b, v, &block, true);
    }
}

template <class R> struct Level {
    R energy;
    std::size_t species;
    Index seed, start, width;
    int occupation = 2; // 0 closed (or occupied), 1 open, 2 virtual
};

// Doubled Hermitian solve (SYM-EQ-110). Within repeated eigenvalues remove
// both accepted directions before selecting another independent vector.
template <class R> void paired_frame(Matrix<R>& u, Vector<R>& values, const R& scale) {
    const Index n = u.rows(), m = n / 2;
    Matrix<R> frame(n, n);
    for (Index j = 0; j < m; ++j) {
        R best = 0;
        const R limit = R(2) * allowance<R>(n) * scale;
        if (values(2 * j + 1) - values(2 * j) > limit)
            numerical("unpaired Hermitian eigenvalue");
        for (Index k = 0; k < n && values(k) - values(2 * j) <= limit; ++k) {
            if (values(2 * j) - values(k) > limit)
                continue;
            Vector<R> v(n);
            for (Index i = 0; i < n; ++i)
                v(i) = u(i, k);
            for (int pass = 0; pass < 2; ++pass)
                for (Index col = 0; col < 2 * j; ++col) {
                    R dot = 0;
                    for (Index i = 0; i < n; ++i)
                        dot += v(i) * frame(i, col);
                    for (Index i = 0; i < n; ++i)
                        v(i) -= dot * frame(i, col);
                }
            R norm = 0;
            for (Index i = 0; i < n; ++i)
                norm += v(i) * v(i);
            norm = math::sqrt(norm);
            if (norm <= best + allowance<R>(n))
                continue;
            best = norm;
            for (Index i = 0; i < n; ++i)
                frame(i, 2 * j) = v(i) / norm;
        }
        if (!positive(best))
            numerical("lost conjugate-pair eigenvector");
        for (Index i = 0; i < m; ++i) {
            frame(i, 2 * j + 1) = -frame(m + i, 2 * j);
            frame(m + i, 2 * j + 1) = frame(i, 2 * j);
        }
    }
    u = std::move(frame);
}

// Solve one multiplicity matrix. With a class restriction, columns have
// first been gathered from the accepted orbitals in row-major copy order.
template <class R>
void solve_species(const Matrix<R>& a, ConstMatrixView<R> basis, std::size_t t, Index d, bool pair,
                   const R& scale, Matrix<R>& vectors, std::vector<Level<R>>& levels, Index& next,
                   const std::string& stage) {
    const Index m = a.rows() / d;
    const Index size = pair ? 2 * m : m;
    Matrix<R> u(size, size);
    for (Index i = 0; i < m; ++i)
        for (Index j = 0; j < m; ++j) {
            for (Index r = 0; r < d; ++r)
                u(i, j) += a(r * m + i, r * m + j) / math::from_integer<R>(d);
            if (pair) {
                u(i + m, j + m) = u(i, j);
                u(i + m, j) = a(i + m, j) / R(2) - a(i, j + m) / R(2);
                u(i, j + m) = -u(i + m, j);
            }
        }
    symmetrize(u);
    const auto op = u.clone();
    Vector<R> values = eigen(u, stage + " species eigensolve");
    if (pair)
        paired_frame(u, values, scale);
    auto residual = product<R>(op, u);
    for (Index j = 0; j < size; ++j)
        for (Index i = 0; i < size; ++i)
            residual(i, j) -= u(i, j) * values(pair ? j - j % 2 : j);
    if (spectral(residual) > allowance<R>(2 * vectors.rows()) * scale)
        numerical(stage + ": species eigenpair residual");
    for (Index j = 0; j < m; ++j) {
        levels.push_back({values(pair ? 2 * j : j), t, j, next, d});
        for (Index r = 0; r < d; ++r, ++next)
            for (Index i = 0; i < vectors.rows(); ++i)
                for (Index k = 0; k < size; ++k)
                    vectors(i, next) += basis(i, pair ? k : r * m + k) * u(k, pair ? 2 * j + r : j);
    }
}

// Count feasible suffixes, saturating at two. The first feasible branch
// gives the lexicographic answer. Both ROHF boundaries share the same DP.
template <class R> bool assign(std::span<Level<R>> tie, Index closed, Index open, bool& ambiguous) {
    std::map<std::array<Index, 3>, int> memo;
    auto ways = [&](auto& self, Index i, Index c, Index o) -> int {
        if (c < 0 || o < 0)
            return 0;
        if (!c && !o)
            return 1;
        if (i == std::ssize(tie))
            return 0;
        auto [it, fresh] = memo.try_emplace({i, c, o}, 0);
        if (fresh) {
            const Index d = tie[static_cast<std::size_t>(i)].width;
            it->second = std::min(2, self(self, i + 1, c - d, o) + self(self, i + 1, c, o - d) +
                                         self(self, i + 1, c, o));
        }
        return it->second;
    };
    int count = ways(ways, 0, closed, open);
    if (!count)
        return false;
    ambiguous |= count > 1;
    Index i = 0;
    for (auto& v : tie) {
        ++i;
        if (ways(ways, i, closed - v.width, open)) {
            v.occupation = 0;
            closed -= v.width;
        } else if (ways(ways, i, closed, open - v.width)) {
            v.occupation = 1;
            open -= v.width;
        }
    }
    return true;
}

template <class R>
std::optional<PartialFill> fill(std::vector<Level<R>>& levels, const Blocking<R>& b,
                                const R& tie_limit, const std::array<Index, 2>& counts, bool rohf,
                                std::size_t spin, Index step, bool& ambiguous) {
    std::stable_sort(levels.begin(), levels.end(), [&](const auto& a, const auto& z) {
        if (b.fixed && a.species != z.species)
            return a.species < z.species;
        return a.energy < z.energy;
    });
    Index filled = counts[spin], closed = rohf ? counts[1] : filled;
    for (std::size_t i = 0, end; i < levels.size(); i = end) {
        const auto t = levels[i].species;
        if (b.fixed && (!i || levels[i - 1].species != t)) {
            filled = (*b.fixed)[t][spin];
            closed = rohf ? (*b.fixed)[t][1] : filled;
        }
        Index width = 0;
        for (end = i; end < levels.size() && (!b.fixed || levels[end].species == t) &&
                      levels[end].energy - levels[i].energy <= tie_limit;
             ++end)
            width += levels[end].width;
        std::span<Level<R>> tie = std::span(levels).subspan(i, end - i);
        std::sort(tie.begin(), tie.end(), [](const auto& a, const auto& z) {
            return std::tie(a.species, a.seed) < std::tie(z.species, z.seed);
        });
        const Index c = std::min(width, closed), f = std::min(width, filled);
        if (!assign(tie, c, f - c, ambiguous)) {
            for (bool beta : {true, false}) {
                Index remaining = beta ? c : f;
                for (const auto& v : tie) {
                    if (remaining > 0 && remaining < v.width)
                        return PartialFill{step, rohf && beta ? 1U : spin, v.species, remaining};
                    remaining -= v.width;
                }
            }
            numerical("inconsistent whole-copy boundary");
        }
        closed -= c;
        filled -= f;
    }
    return {};
}

template <class R>
void emit(std::vector<Level<R>>& levels, const Matrix<R>& vectors, Matrix<R>& out,
          std::vector<OrbitalLabel>& labels, Vector<R>* energies = nullptr) {
    std::sort(levels.begin(), levels.end(), [](const auto& a, const auto& z) {
        return std::tie(a.occupation, a.energy, a.species, a.seed) <
               std::tie(z.occupation, z.energy, z.species, z.seed);
    });
    std::map<std::size_t, Index> next;
    labels.clear();
    Index col = 0;
    for (const auto& v : levels) {
        const Index copy = next[v.species]++;
        for (Index r = 0; r < v.width; ++r, ++col) {
            labels.push_back({v.species, copy, r});
            if (energies)
                (*energies)(col) = v.energy;
            for (Index i = 0; i < out.rows(); ++i)
                out(i, col) = vectors(i, v.start + r);
        }
    }
}

template <class R>
void blocked_step(const Blocking<R>& b, std::array<Matrix<R>, 2>& ops, Method method,
                  const std::array<Index, 2>& counts, Index step, Labels& labels, bool& ambiguous) {
    const Index n = ops[0].rows();
    const std::string stage = step ? "trial " + std::to_string(step) : "core";
    for (int attempt = 0; attempt < 2; ++attempt) {
        std::array<Matrix<R>, 2> out;
        bool retry = false;
        Matrix<R> vectors;
        std::vector<Level<R>> spectrum;
        R scale = 0;
        for (std::size_t s = 0; s < (method == Method::uhf ? 2U : 1U); ++s) {
            // UHF starts from one shared core eigensystem, but may use
            // different occupations. Trial operators remain independent.
            if (step || !s) {
                const auto& h = ops[s];
                scale = spectral(h);
                const auto a = checked_operator(b, h, scale, stage);
                vectors = Matrix<R>(n, n);
                spectrum.clear();
                Index next = 0;
                for (std::size_t t = 0; t < b.blocks.size(); ++t) {
                    const auto [d, m, o, pair] = b.blocks[t];
                    if (!m)
                        continue;
                    Matrix<R> sub(d * m, d * m);
                    for (Index j = 0; j < d * m; ++j)
                        for (Index i = 0; i < d * m; ++i)
                            sub(i, j) = a(o + i, o + j);
                    solve_species<R>(sub, b.transform->block(0, o, n, d * m), t, d, pair, scale,
                                     vectors, spectrum, next, stage);
                }
            }
            auto levels = spectrum;
            const R tie_limit = R(2) * allowance<R>(2 * n) * scale;
            if (auto failure = fill(levels, b, tie_limit, counts, method == Method::rohf, s, step,
                                    ambiguous)) {
                if (attempt || b.fixed || !b.descend)
                    numerical("cannot descend after partial multiplet");
                b.descend(*failure);
                validate_blocks(b, n, method, counts);
                retry = true;
                break;
            }
            out[s] = Matrix<R>(n, n);
            emit(levels, vectors, out[s], labels[s]);
        }
        if (!retry) {
            ops = std::move(out);
            return;
        }
    }
}

template <class R>
Matrix<R> canonical(const Blocking<R>& b, const Matrix<R>& orbitals, const Matrix<R>& h,
                    Index closed, Index filled, Vector<R>& energies,
                    std::vector<OrbitalLabel>& labels, const std::string& stage) {
    const Index n = h.rows();
    const R scale = spectral(h);
    Matrix<R> vectors(n, n), out(n, n);
    Index next = 0;
    std::vector<Level<R>> levels;
    for (int cls = 0; cls < 3; ++cls) {
        for (std::size_t t = 0; t < b.blocks.size(); ++t) {
            const auto& block = b.blocks[t];
            std::vector<Index> first;
            for (Index j = 0; j < n; ++j) {
                const auto& label = labels[static_cast<std::size_t>(j)];
                if ((j < closed   ? 0
                     : j < filled ? 1
                                  : 2) == cls &&
                    label.species == t && !label.row)
                    first.push_back(j);
            }
            if (first.empty())
                continue;
            const Index m = std::ssize(first), d = block.dimension;
            Matrix<R> basis(n, d * m);
            for (Index r = 0; r < d; ++r)
                for (Index j = 0; j < m; ++j)
                    for (Index i = 0; i < n; ++i)
                        basis(i, r * m + j) = orbitals(i, first[static_cast<std::size_t>(j)] + r);
            auto begin = levels.size();
            solve_species<R>(project<R>(basis, h), basis, t, d, block.paired, scale, vectors,
                             levels, next, stage);
            for (; begin < levels.size(); ++begin)
                levels[begin].occupation = cls;
        }
    }
    emit(levels, vectors, out, labels, &energies);
    return out;
}
