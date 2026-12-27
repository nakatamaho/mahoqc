// The second-order energy of an ROHF determinant, MP2-EQ-009 to MP2-EQ-014, on hand-made
// SCF records with unit overlap. The components of the fixture are exact solutions of the
// equation between determinants, tools/reference/rohf-mp2-test-values.py. Budgets, cases and
// limits: docs/verification/mp2.md, "ROHF energy (M10, part A0): plan".
#include "builder_check.hpp"
#include "energy.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/posthf/open_shell.hpp"

#include <algorithm>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace {
using namespace mahoqc;
using namespace mahoqc::posthf;
using namespace mahoqc::posthf::detail;
using linalg::Matrix;
using linalg::Vector;
using enum ErrorKind;

void check(bool ok, const std::string& what) {
    if (!ok)
        throw std::runtime_error(what);
}
template <class F>
void reject(F&& f, std::string_view text, ErrorKind kind = numerical_failure,
            std::string_view location = "") {
    try {
        f();
    } catch (const Error& e) {
        check(e.kind() == kind && e.location() == location &&
                  std::string_view(e.what()).find(text) != std::string_view::npos,
              "wanted: " + std::string(text) + "; found: " + e.what());
        return;
    }
    check(false, "not refused: " + std::string(text));
}
template <RealScalar R> R eps() { return scalar_traits<R>::epsilon(); }
template <RealScalar R> R whole(Index i) { return math::from_integer<R>(i); }
template <RealScalar R> Matrix<R> eye(Index n) {
    Matrix<R> a(n, n);
    for (Index i = 0; i < n; ++i)
        a(i, i) = 1;
    return a;
}

// ---- fixture ----------------------------------------------------------------------------
constexpr std::array<const char*, 5> component_names{"a", "b", "aa", "bb", "ab"};

struct Case {
    std::string name;
    Index n = 0, n_alpha = 0, n_beta = 0, frozen = 0;
    long bits = 0;
    struct Element {
        std::vector<Index> at;
        std::string value;
    };
    std::vector<Element> h, eri;
    std::array<std::vector<Element>, 2> orbitals, levels;
    std::string largest, scale, gap;
    std::array<std::array<std::string, 3>, 5> components; // value, weight, count
};

// A fraction of long integers. Both are read as numbers below one, so that none of them
// leaves the range of a small type.
template <RealScalar R> R fraction(const std::string& text) {
    if (text == "0")
        return R(0);
    const bool negative = text.starts_with('-');
    const std::size_t from = negative ? 1 : 0, bar = std::min(text.find('/'), text.size());
    const std::string p = text.substr(from, bar - from),
                      q = bar < text.size() ? text.substr(bar + 1) : "1";
    const R ratio = parse_decimal<R>("0." + p) / parse_decimal<R>("0." + q);
    const R value = ratio * parse_decimal<R>("1e" + std::to_string(std::ssize(p) - std::ssize(q)));
    return negative ? R(-value) : value;
}

std::vector<Case> read_fixture(const std::string& path) {
    std::ifstream file(path);
    check(file.good(), "cannot read " + path);
    std::vector<Case> cases;
    for (std::string line; std::getline(file, line);) {
        std::istringstream words(line);
        std::vector<std::string> w;
        for (std::string word; words >> word;)
            w.push_back(word);
        if (w.empty() || w[0].starts_with('#'))
            continue;
        const std::string kind = w[0];
        const auto number = [&](std::size_t i) -> Index { return std::stoll(w.at(i)); };
        const auto element = [&](std::size_t first) {
            Case::Element x{{}, w.back()};
            for (std::size_t i = first; i + 1 < w.size(); ++i)
                x.at.push_back(number(i));
            return x;
        };
        if (kind == "case") {
            check(w.size() == 7, "fixture: case");
            cases.push_back({w[1],
                             number(2),
                             number(3),
                             number(4),
                             number(5),
                             number(6),
                             {},
                             {},
                             {},
                             {},
                             "",
                             "",
                             "",
                             {}});
            continue;
        }
        check(!cases.empty(), "fixture: a record outside a case");
        Case& c = cases.back();
        const std::size_t spin = w.at(1) == "beta" ? 1 : 0;
        if (kind == "h")
            c.h.push_back(element(1));
        else if (kind == "eri")
            c.eri.push_back(element(1));
        else if (kind == "orbital")
            c.orbitals[spin].push_back(element(2));
        else if (kind == "level")
            c.levels[spin].push_back(element(2));
        else if (kind == "budget")
            c.largest = w.at(1), c.scale = w.at(2), c.gap = w.at(3);
        else if (kind == "component") {
            const std::ptrdiff_t at =
                std::ranges::find(component_names, w.at(1)) - component_names.begin();
            c.components.at(static_cast<std::size_t>(at)) = {w.at(2), w.at(3), w.at(4)};
        } else
            check(kind == "end" && w[1] == c.name, "fixture: " + line);
    }
    return cases;
}

// ---- records ----------------------------------------------------------------------------
// A species of the hand-made groups: `orbitals` lists its copies, each by its rows.
struct Species {
    std::vector<std::vector<Index>> orbitals;
    int sign = 1;
    bool paired = false;
};

// The parts of a finished SCF run over functions that are orthonormal. The orbitals are the
// functions until they are changed.
template <RealScalar R> struct Record {
    Index n;
    Matrix<R> s, h, zero;
    std::vector<R> eri;
    scf::ScfOptions<R> options = scf::default_options<R>();
    scf::ScfResult<R> state{};
    scf::ScfProblem<R> problem;
    symmetry::Adaptation<R> adapted;
    symmetry::SpeciesSet<R> catalogue;
    scf::Blocking<R> blocking;
    bool symmetric = false;

    Record(Index k, Index a, Index b, scf::Method method = scf::Method::rohf)
        : n(k), s(eye<R>(k)), h(k, k), zero(k, k), eri(static_cast<std::size_t>(k * k * k * k)),
          problem{s, h, zero, eri, {k, k, k, k}, a, b, 0} {
        options.method = method;
        state.n_alpha = a;
        state.n_beta = b;
        state.cutoff = options.overlap_eigenvalue;
        state.overlap_eigenvalues = Vector<R>(k);
        state.orbital_energies = Vector<R>(k);
        state.coefficients = eye<R>(k);
        state.density = Matrix<R>(k, k);
        state.total = R(-8);
        state.history = {{1, R(-7), std::nullopt, R(1)}, {2, R(-8), R(0), R(0)}};
        Matrix<R> alpha(k, k), beta(k, k);
        for (Index i = 0; i < k; ++i) {
            state.overlap_eigenvalues(i) = 1;
            h(i, i) = whole<R>(i);
            alpha(i, i) = R(int(i < a));
            beta(i, i) = R(int(i < b));
            state.density(i, i) = alpha(i, i) + beta(i, i);
        }
        if (method == scf::Method::rohf)
            state.restricted_open.emplace(std::move(alpha), std::move(beta), R(0));
        if (method == scf::Method::uhf)
            state.unrestricted.emplace(std::move(alpha), std::move(beta), eye<R>(k), Vector<R>(k),
                                       R(0));
    }
    Record(const Record&) = delete;
    Record& operator=(const Record&) = delete;

    void couple(Index p, Index q, const R& x) { h(p, q) = h(q, p) = x; }
    // (pq|rs) and its equivalents.
    void repulsion(Index p, Index q, Index r, Index t, const R& x) {
        for (int i = 0; i < 8; ++i) {
            eri[static_cast<std::size_t>(p + n * (q + n * (r + n * t)))] = x;
            std::swap(p, q);
            if (i % 2)
                std::swap(r, t);
            if (i == 3)
                std::swap(p, r), std::swap(q, t);
        }
    }
    // Adds -x to f_pq of the spins that occupy i; for p, q and i all different.
    void exchange(Index p, Index q, Index i, const R& x) { repulsion(p, i, i, q, x); }

    // A group for which the functions are adapted. Without `sizes` it is continuous and has
    // the species 0+ and 0-; otherwise a finite group whose catalogue the caller fills.
    void group(const std::vector<Species>& all, symmetry::Indices sizes = {}) {
        symmetric = true;
        adapted = {};
        adapted.frame = eye<R>(n);
        adapted.retained = Matrix<R>(n, n);
        adapted.class_sizes = std::move(sizes);
        auto action = eye<R>(n);
        std::vector<scf::OrbitalLabel> labels(static_cast<std::size_t>(n));
        Index offset = 0;
        for (std::size_t t = 0; t < all.size(); ++t) {
            const Index copies = std::ssize(all[t].orbitals),
                        rows = std::ssize(all[t].orbitals.front());
            symmetry::Block block{"", rows, copies, offset, all[t].paired, {}};
            if (adapted.class_sizes.empty())
                block.descriptor = rows == 1 ? symmetry::AxialSpecies{0, {}, all[t].sign}
                                             : symmetry::AxialSpecies{1, {}, {}};
            else
                block.descriptor = symmetry::FiniteSpecies{t};
            adapted.blocks.push_back(block);
            for (Index c = 0; c < copies; ++c)
                for (Index r = 0; r < rows; ++r) {
                    const Index p =
                        all[t].orbitals[static_cast<std::size_t>(c)][static_cast<std::size_t>(r)];
                    adapted.retained(p, offset + r * copies + c) = 1;
                    labels[static_cast<std::size_t>(p)] = {t, c, r};
                    action(p, p) = R(all[t].sign);
                }
            offset += rows * copies;
        }
        adapted.coefficients = adapted.retained.clone();
        adapted.checks.emplace_back(std::move(action), 1);
        state.labels[0] = labels;
        if (state.unrestricted)
            state.labels[1] = labels;
        options.prepare = [this](auto&) -> const scf::Blocking<R>& { return blocking; };
    }
    Mp2Reference<R> ref() const {
        return {problem, state, options, symmetric ? &adapted : nullptr,
                symmetric ? &catalogue : nullptr};
    }
    Mp2Result<R> run(Index core = 0) const { return test::with_builder(ref(), {core}); }
};

template <RealScalar R> void rotate(Matrix<R>& c, Index p, Index q) {
    for (Index i = 0; i < c.rows(); ++i) {
        const R a = c(i, p), b = c(i, q);
        c(i, p) = (R(3) * a + R(4) * b) / R(5);
        c(i, q) = (R(3) * b - R(4) * a) / R(5);
    }
}

template <RealScalar R> struct Filled : Record<R> {
    explicit Filled(const Case& c, scf::Method method = scf::Method::rohf)
        : Record<R>(c.n, c.n_alpha, c.n_beta, method) {
        for (Index i = 0; i < c.n; ++i)
            this->h(i, i) = 0;
        for (const auto& x : c.h)
            this->couple(x.at[0], x.at[1], fraction<R>(x.value));
        for (const auto& x : c.eri)
            this->repulsion(x.at[0], x.at[1], x.at[2], x.at[3], fraction<R>(x.value));
        if (method != scf::Method::uhf)
            return;
        // The semicanonical orbitals are those of UHF where f_ia vanishes.
        auto& u = this->state.unrestricted.value();
        this->state.coefficients = Matrix<R>(c.n, c.n);
        u.coefficients_beta = Matrix<R>(c.n, c.n);
        for (std::size_t spin = 0; spin < 2; ++spin) {
            for (const auto& x : c.orbitals[spin])
                (spin ? u.coefficients_beta : this->state.coefficients)(x.at[0], x.at[1]) =
                    fraction<R>(x.value);
            for (const auto& x : c.levels[spin])
                (spin ? u.orbital_energies_beta : this->state.orbital_energies)(x.at[0]) =
                    fraction<R>(x.value);
        }
    }
};

template <RealScalar R> std::array<R, 5> components(const Mp2Result<R>& r) {
    const bool open = r.open_shell.has_value();
    return {open ? r.open_shell->spin_singles[0] : R(0),
            open ? r.open_shell->spin_singles[1] : R(0), r.alpha_alpha, r.beta_beta,
            r.opposite_spin};
}

// 64 K e (L / gap) A_x with A_x = sum w (|x| + 64 K e M) M / |D|.
template <RealScalar R> R budget(const Case& c, std::size_t i) {
    const R count = parse_decimal<R>(c.components[i][2]);
    if (count == 0)
        return R(0);
    const R unit = R(64) * whole<R>(c.n) * eps<R>();
    return unit * parse_decimal<R>(c.scale) / parse_decimal<R>(c.gap) *
           (parse_decimal<R>(c.components[i][1]) + unit * parse_decimal<R>(c.largest) * count);
}

template <RealScalar R> struct Worst {
    std::array<R, 5> share{};
    void compare(const Case& c, const std::array<R, 5>& found, const std::array<R, 5>& wanted,
                 const std::string& what) {
        for (std::size_t i = 0; i < 5; ++i) {
            const R limit = budget<R>(c, i), off = math::abs(R(found[i] - wanted[i]));
            check(off <= limit, c.name + ", " + what + ", component " + component_names[i] +
                                    ": off by " + format_decimal(off) + ", budget " +
                                    format_decimal(limit));
            check(found[i] <= 0, c.name + ": the sign of a component");
            if (limit > 0)
                share[i] = math::max(share[i], R(off / limit));
        }
    }
    void print(const char* what) const {
        std::cout << scalar_traits<R>::precision() << " bits, " << what << ", share of the budget:";
        for (std::size_t i = 0; i < 5; ++i)
            std::cout << ' ' << component_names[i] << ' ' << format_decimal(share[i]);
        std::cout << '\n';
    }
};
template <RealScalar R> std::array<R, 5> exact(const Case& c) {
    std::array<R, 5> out;
    for (std::size_t i = 0; i < 5; ++i)
        out[i] = fraction<R>(c.components[i][0]);
    return out;
}

template <RealScalar R> void sums(const Mp2Result<R>& r) {
    const auto& open = r.open_shell.value();
    check(open.singles == open.spin_singles[0] + open.spin_singles[1] &&
              r.same_spin == r.alpha_alpha + r.beta_beta &&
              r.correlation == R(r.same_spin + r.opposite_spin) + open.singles &&
              r.total == R(-8) + r.correlation,
          "order of the sums");
    check(r.denominator.has_value() == (r.transformed > 0) &&
              (!r.denominator || *r.denominator == R(2) * r.gap),
          "limit of the denominators");
}

const Case& named(const std::vector<Case>& all, std::string_view name) {
    const auto it = std::ranges::find(all, name, &Case::name);
    check(it != all.end(), "no case " + std::string(name));
    return *it;
}

template <RealScalar R> void fixture(const std::vector<Case>& all) {
    const long bits = scalar_traits<R>::precision();
    Worst<R> plain, turned;
    int count = 0;
    for (const Case& c : all) {
        if (c.bits != 0 && c.bits != bits)
            continue;
        ++count;
        Filled<R> m(c);
        const auto first = m.run(c.frozen);
        sums(first);
        plain.compare(c, components(first), exact<R>(c), "fixture");
        const auto& open = first.open_shell.value();
        for (std::size_t spin = 0; spin < 2; ++spin) {
            std::vector<R> level;
            for (const auto& x : c.levels[spin])
                level.push_back(fraction<R>(x.value));
            const typename std::vector<R>::iterator middle =
                level.begin() + (spin ? c.n_beta : c.n_alpha);
            std::sort(level.begin(), middle);
            std::sort(middle, level.end());
            for (Index p = 0; p < c.n; ++p)
                check(math::abs(R(open.energies[spin](p) - level[static_cast<std::size_t>(p)])) <=
                          R(64) * whole<R>(c.n) * eps<R>() * parse_decimal<R>(c.scale),
                      c.name + ": semicanonical energies");
        }
        const auto active = [&](const Mp2Selection<R>& s, Index occupied) -> bool {
            return std::ssize(s.frozen) == c.frozen && s.active_occupied == occupied - c.frozen &&
                   s.active_virtual == c.n - occupied &&
                   s.freeze_gap.has_value() == (c.frozen > 0 && c.frozen < occupied);
        };
        check(active(first.alpha, c.n_alpha) && active(first.beta, c.n_beta), c.name + ": core");
        // Other orbitals inside the closed, open and virtual class, the same determinant.
        for (const auto& [from, to] :
             {std::pair{Index{0}, c.n_beta}, {c.n_beta, c.n_alpha}, {c.n_alpha, c.n}})
            for (Index p = from; p + 1 < to; ++p)
                rotate(m.state.coefficients, p, p + 1);
        const auto second = m.run(c.frozen);
        turned.compare(c, components(second), exact<R>(c), "rotated classes against the fixture");
        turned.compare(c, components(second), components(first), "rotated classes");
    }
    check(count > 20, "too few cases");
    // Cores of the two spins that differ: not the same space, although both are orbital 0.
    const auto& c = named(all, "open-core");
    const Filled<R> m(c);
    const auto other = m.run(1);
    check(other.alpha.frozen == std::vector<Index>{0} && other.beta.frozen == other.alpha.frozen,
          "numbers of the core");
    plain.print("fixture");
    turned.print("rotated classes");
}

// Two systems without a common element: every component adds, with the union of the cores.
template <RealScalar R> void additivity(const std::vector<Case>& all) {
    Worst<R> worst;
    for (const std::string core : {"0", "1"}) {
        std::array<R, 5> sum{};
        for (const std::string part : {"1", "2"}) {
            const Case& c = named(all, "system-" + part + "-" + core);
            const auto one = components(Filled<R>(c).run(c.frozen));
            for (std::size_t i = 0; i < 5; ++i)
                sum[i] += one[i];
        }
        const Case& c = named(all, "systems-" + core);
        worst.compare(c, components(Filled<R>(c).run(c.frozen)), sum, "sum of two systems");
    }
    worst.print("two systems");
}

// The group C4 of tools/symbolic/verify_rohf_mp2.py: closed (x, y), open z, virtual (x, y).
template <RealScalar R> void quarter_turn(Record<R>& m) {
    m.group({{{{0, 1}, {3, 4}}, 1, true}, {{{2}}, 1, false}}, {1, 1, 1, 1});
    auto& action = m.adapted.checks.front().first;
    action = Matrix<R>(5, 5);
    action(2, 2) = 1;
    for (const Index p : {0, 3}) {
        action(p + 1, p) = 1;
        action(p, p + 1) = -1;
    }
    symmetry::Member<R> up, down, unit;
    up.degree = down.degree = unit.degree = 1;
    up.characters = {{1, 0}, {0, 1}, {-1, 0}, {0, -1}};
    down.characters = {{1, 0}, {0, -1}, {-1, 0}, {0, 1}};
    unit.characters = {{1, 0}, {1, 0}, {1, 0}, {1, 0}};
    m.catalogue.species = {{"", 2, {up, down}}, {"", 1, {unit}}};
}

// The mask against dense sums. The singles of a conjugate pair lie mostly between different
// rows, and no mask by rows may touch them (MP2, "Symmetry of the singles").
template <RealScalar R> void conjugate_pair(const std::vector<Case>& all) {
    Worst<R> worst;
    for (const char* name : {"conjugate-pair", "pair-uncoupled"}) {
        const Case& c = named(all, name);
        Filled<R> m(c);
        const auto dense = m.run();
        const std::vector<scf::OrbitalLabel> none;
        quarter_turn(m);
        const auto masked = m.run();
        worst.compare(c, components(masked), components(dense), "mask");
        worst.compare(c, components(masked), exact<R>(c), "mask against the fixture");
        check(masked.forbidden > 0 && dense.forbidden == 0, "nothing is masked: the test is empty");
        if (c.name == "pair-uncoupled")
            continue;
        std::vector<scf::SpeciesBlock> blocks;
        for (const auto& b : m.adapted.blocks)
            blocks.push_back({b.dimension, b.copies, b.offset, b.paired});
        const auto& density = m.state.restricted_open.value();
        const auto f = scf::spin_fock<R>(m.problem, m.options.method, density.density_alpha,
                                         density.density_beta, true);
        for (const auto& [fock, occupied] : {std::pair{&f.alpha, Index{3}}, {&f.beta, Index{2}}}) {
            const SemicanonicalSpin<R> step = semicanonical_spin<R>(
                m.state.coefficients, *fock, over_orbitals<R>(*fock, m.state.coefficients), m.s,
                blocks, m.state.labels[0], occupied, "test step");
            R across = 0, equal = 0;
            for (Index i = 0; i < occupied; ++i)
                for (Index a = occupied; a < 5; ++a) {
                    const auto &x = step.labels[static_cast<std::size_t>(i)],
                               &y = step.labels[static_cast<std::size_t>(a)];
                    if (x.species == 0 && y.species == 0)
                        (x.row == y.row ? equal : across) += step.fock(i, a) * step.fock(i, a);
                }
            check(across > R(1) / R(4) && equal < across / R(4),
                  "f_ia between different rows of the pair");
            // An orbital put out of its species, inside the space of the lone one.
            auto wrong = step.coefficients.clone();
            const R sn = R(1) / R(128), cs = math::sqrt(R(R(1) - sn * sn));
            const Index z = 2, partner = occupied == 3 ? 0 : 3; // both occupied, or both virtual
            check(step.labels[2].species == 1, "the place of the lone orbital");
            for (Index k = 0; k < 5; ++k) {
                const R a = wrong(k, partner), b = wrong(k, z);
                wrong(k, partner) = cs * a + sn * b;
                wrong(k, z) = cs * b - sn * a;
            }
            const auto gather = [&](const Matrix<R>& orbitals,
                                    const std::vector<scf::OrbitalLabel>& labels) {
                slices<R>(m.s, orbitals, occupied, {}, &m.adapted, labels);
            };
            gather(step.coefficients, step.labels);
            reject([&] { gather(wrong, step.labels); }, "off-species leakage");
        }
    }
    worst.print("mask");
}

// A determinant that solves ROHF and UHF, with and without symmetry: the same components and
// the same plan, since the orbitals of the two spins are treated alike.
template <RealScalar R> void unrestricted(const std::vector<Case>& all) {
    Worst<R> worst;
    for (const char* name : {"uhf-too", "uhf-too-core", "pair-uncoupled"}) {
        const Case& c = named(all, name);
        Filled<R> rohf(c), uhf(c, scf::Method::uhf);
        if (c.name == "pair-uncoupled") {
            quarter_turn(rohf);
            quarter_turn(uhf);
        }
        const auto a = rohf.run(c.frozen), b = uhf.run(c.frozen);
        check(!b.open_shell && b.correlation == b.same_spin + b.opposite_spin,
              "UHF has no singles");
        worst.compare(c, components(a), components(b), "ROHF against UHF");
        check(a.plan.batch_width == b.plan.batch_width &&
                  a.plan.peak_payload_bytes == b.plan.peak_payload_bytes &&
                  a.candidates == b.candidates && a.forbidden == b.forbidden &&
                  a.transformed == b.transformed && a.plan.batch_width > 0,
              "the plan is that of UHF");
        // Every width gives the same numbers; one byte below the least is refused.
        const Index width = a.plan.batch_width, rate = a.plan.peak_payload_bytes / width;
        for (Index w = 1; w <= width; ++w)
            for (const Index limit : {w * rate, (w + 1) * rate - 1}) {
                Payload payload{limit}, other{limit};
                const auto x = evaluate(rohf.ref(), c.frozen, payload),
                           y = evaluate(uhf.ref(), c.frozen, other);
                check(x.plan.batch_width == w && y.plan.batch_width == w &&
                          payload.peak == w * rate && other.peak == payload.peak &&
                          payload.live == 0 && x.plan.peak_payload_bytes == w * rate,
                      "plan at a limit");
                check(components(x) == components(a) && x.total == a.total &&
                          x.correlation == a.correlation &&
                          x.open_shell->singles == a.open_shell->singles,
                      "the numbers depend on the width");
            }
        const std::string text =
            "MP2 transformation needs at least " + std::to_string(rate) + " bytes";
        for (const auto* m : {&rohf, &uhf}) {
            Payload payload{rate - 1};
            reject([&] { evaluate(m->ref(), c.frozen, payload); }, text, invalid_input,
                   "mp2.memory_mib");
        }
    }
    worst.print("ROHF against UHF");
}

// MP2-EQ-120: near a stationary closed shell the singles are of second order in a rotation of
// the orbitals and the change of the doubles is of first order.
template <RealScalar R> void turned_closed_shell(const std::vector<Case>& all) {
    if (scalar_traits<R>::precision() != 256)
        return;
    const Case& c = named(all, "closed");
    std::array<std::array<R, 2>, 4> found;
    for (int step = 0; step < 4; ++step) {
        Filled<R> m(c);
        const R angle = step ? math::integer_power(R(R(1) / R(2)), Index(131 + step)) : R(0);
        // exp(-angle K) to fourth order, K antisymmetric between occupied and virtual.
        Matrix<R> k(4, 4), turn = eye<R>(4), power = eye<R>(4);
        const std::array<int, 4> element{1, -2, 2, 1};
        for (Index i = 0; i < 2; ++i)
            for (Index a = 0; a < 2; ++a) {
                k(i, 2 + a) = -angle * R(element[static_cast<std::size_t>(2 * i + a)]);
                k(2 + a, i) = -k(i, 2 + a);
            }
        for (int order = 1; order <= 4; ++order) {
            Matrix<R> next(4, 4);
            for (Index p = 0; p < 4; ++p)
                for (Index q = 0; q < 4; ++q) {
                    for (Index r = 0; r < 4; ++r)
                        next(p, q) += power(p, r) * k(r, q);
                    next(p, q) /= R(order);
                    turn(p, q) += next(p, q);
                }
            power = std::move(next);
        }
        auto& density = m.state.restricted_open.value();
        for (Index p = 0; p < 4; ++p)
            for (Index q = 0; q < 4; ++q) {
                const R d = turn(p, 0) * turn(q, 0) + turn(p, 1) * turn(q, 1);
                density.density_alpha(p, q) = density.density_beta(p, q) = d;
                m.state.density(p, q) = R(2) * d;
            }
        m.state.coefficients = std::move(turn);
        const auto r = m.run();
        const auto& open = r.open_shell.value();
        check(open.stationarity_sum < open.stationarity_limit &&
                  (step == 0 || open.stationarity_sum > R(0)),
              "the residual of the turned orbitals");
        found[static_cast<std::size_t>(step)] = {open.singles, R(r.same_spin + r.opposite_spin)};
    }
    const auto ratio = [](const R& x, const R& y, int wanted) {
        check(y != 0 && math::abs(R(x / y - R(wanted))) <= R(1) / R(100),
              "order " + std::to_string(wanted) + ": " + format_decimal(R(x / y)));
        std::cout << "turned closed shell: ratio " << format_decimal(R(x / y)) << '\n';
    };
    check(math::abs(found[0][0]) <= budget<R>(c, 0) && found[1][0] < 0, "singles at the solution");
    for (std::size_t i = 1; i < 3; ++i) {
        ratio(found[i][0], found[i + 1][0], 4);
        ratio(R(found[i][1] - found[0][1]), R(found[i + 1][1] - found[0][1]), 2);
    }
}

// ---- limits -----------------------------------------------------------------------------
// Between an accepted and a refused value of x two neighbouring numbers are found, so that a
// limit is seen at its place. Returns the accepted one.
template <RealScalar R, class Run>
R boundary(R good, R bad, Run&& run, std::string_view text, ErrorKind kind = numerical_failure,
           std::string_view location = "") {
    run(good);
    reject([&] { run(bad); }, text, kind, location);
    for (;;) {
        const R middle = (good + bad) / R(2);
        if (middle == good || middle == bad)
            return good;
        bool accepted = true;
        try {
            run(middle);
        } catch (const Error&) {
            accepted = false;
        }
        (accepted ? good : bad) = middle;
        if (!accepted)
            reject([&] { run(middle); }, text, kind, location);
    }
}
template <RealScalar R> void at_limit(const R& value, const R& limit, const char* what) {
    check(math::abs(R(value - limit)) <= R(8) * eps<R>() * limit, what);
}

template <RealScalar R> void gates() {
    const R near = R(1) - R(32) * eps<R>(), far = R(1) + R(32) * eps<R>();
    const R rough = R(8) * math::sqrt(eps<R>());
    Mp2Result<R> r;
    // Five orbitals: 0, 1 closed, 2 open, 3, 4 virtual, with the levels 0 to 4.
    const auto around = [&](const R& x, auto&& run, std::string_view text) -> R {
        return boundary<R>(x * near, x * far, run, text);
    };
    struct Block {
        Index p, q;
        const char* text;
        int factor; // of the coupling in the norm
    };
    for (const Block& c :
         {Block{2, 3, "MP2 alpha open-virtual Fock block=", 1},
          Block{1, 2, "MP2 beta closed-open Fock block=", 1},
          Block{1, 3, "MP2 sum of the alpha and beta closed-virtual Fock blocks=", 2}}) {
        Record<R> m(5, 3, 2);
        const auto run = [&](const R& x) {
            m.couple(c.p, c.q, x);
            r = m.run();
        };
        run(around(R(rough * R(4) / R(c.factor)), run, c.text));
        const auto& open = r.open_shell.value();
        const R value = c.factor == 2 ? open.stationarity_sum : open.stationarity[c.p == 2 ? 0 : 1];
        check(open.stationarity_limit == rough * R(4) && open.stationarity_scale == R(4) &&
                  value == open.stationarity_limit,
              "the limit of the stationarity itself is accepted");
    }
    // A closed shell: f_ia of one spin at half the limit, since the sum of both is tested.
    {
        Record<R> m(4, 2, 2);
        const auto run = [&](const R& x) {
            m.couple(1, 2, x);
            r = m.run();
        };
        run(around(R(rough * R(3) / R(2)), run,
                   "MP2 sum of the alpha and beta closed-virtual Fock blocks="));
        const auto& open = r.open_shell.value();
        check(open.stationarity_sum == open.stationarity_limit && open.singles < R(0) &&
                  open.fock_coupling[0] == open.fock_coupling[1],
              "a closed shell at the limit");
    }
    // Metric of the SCF orbitals and of those after the step, with a condition number of 2^16,
    // for which the limit is 2048 e, far above 32 K e / (1 - K e).
    const auto wide = [](Record<R>& m) { m.state.overlap_eigenvalues(0) = R(1) / R(65536); };
    for (const bool ill : {false, true}) {
        Record<R> m(5, 3, 2);
        if (ill)
            wide(m);
        const R limit = scf::metric_limit<R>(m.state).value();
        check(!ill || limit == R(2048) * eps<R>(), "metric limit");
        const auto run = [&](const R& x) {
            m.s(0, 1) = m.s(1, 0) = m.s(3, 4) = m.s(4, 3) = x / R(2);
            r = m.run();
        };
        run(around(limit, run, "MP2 alpha metric="));
        check(r.metric == limit && r.open_shell->metric[0] <= limit &&
                  r.open_shell->metric[1] == r.open_shell->metric[0],
              "metric");
        at_limit(r.open_shell->metric[0], limit, "metric at its limit");
        at_limit(r.open_shell->semicanonical_metric[1], limit, "metric after the step");
    }
    // After the step alone: a rotation in the class of one spin moves a defect at the limit
    // above it by its rounding, for some of many angles.
    for (const std::size_t spin : {0U, 1U}) {
        bool refused = false;
        for (int i = 1; i <= 64 && !refused; ++i) {
            Record<R> m(5, 3, 2);
            wide(m);
            m.s(0, 1) = m.s(1, 0) = m.s(3, 4) = m.s(4, 3) = R(1024) * eps<R>();
            if (spin == 0)
                m.exchange(0, 1, 2, R(i) / R(64)); // f_01 of alpha
            else
                m.repulsion(2, 2, 2, 3, R(i) / R(64)); // f_23 of beta
            try {
                m.run();
            } catch (const Error& e) {
                const std::string text = std::string("MP2 ") + (spin ? "beta" : "alpha") +
                                         " semicanonical metric defect=";
                check(std::string_view(e.what()).starts_with(text), e.what());
                refused = true;
            }
        }
        check(refused, "the metric after the step is never above its limit");
    }
    // Both after the step of one spin: a rotation of two copies as before, and a coupling of two
    // species, which the reduction refuses at every angle. The metric is judged first.
    {
        bool metric = false, reduction = false;
        for (int i = 1; i <= 64 && !(metric && reduction); ++i) {
            Record<R> m(6, 4, 3);
            m.group({{{{0}, {1}}}, {{{2}}}, {{{3}}}, {{{4}}}, {{{5}}}});
            wide(m);
            m.s(0, 1) = m.s(1, 0) = m.s(4, 5) = m.s(5, 4) = R(1024) * eps<R>();
            m.exchange(0, 1, 3, R(i) / R(64));
            m.exchange(1, 2, 3, R(1) / R(4));
            try {
                m.run();
            } catch (const Error& e) {
                const std::string_view text = e.what();
                (text.starts_with("MP2 alpha semicanonical metric defect=") ? metric : reduction) =
                    true;
            }
        }
        check(metric && reduction, "the metric after the step is judged before the reduction");
    }
    // Reduction: orbitals of two species that f couples. The limit keeps 32 K e / (1 - K e).
    for (const std::size_t spin : {0U, 1U}) {
        Record<R> m(5, 3, 2);
        m.group({{{{0}}, 1}, {{{1}}, 1}, {{{2}}, 1}, {{{3}}, 1}, {{{4}}, 1}});
        wide(m);
        const R norm = math::sqrt(R(30)), limit = allowance<R>(5) * norm;
        const auto run = [&](const R& x) {
            if (spin == 0)
                m.exchange(0, 1, 2, x);
            else
                m.repulsion(2, 2, 2, 3, x);
            r = m.run();
        };
        run(around(R(limit / math::sqrt(R(2))), run,
                   spin ? "MP2 beta semicanonical reduction defect="
                        : "MP2 alpha semicanonical reduction defect="));
        const auto& open = r.open_shell.value();
        at_limit(open.reduction_limit[spin], limit, "limit of the reduction");
        at_limit(open.reduction[spin], limit, "reduction at its limit");
        check(open.reduction[spin] <= open.reduction_limit[spin] &&
                  r.canonical_defect == open.reduction[spin] && open.reduction[1 - spin] == R(0),
              "reduction of one spin");
    }
    // Gaps and cuts of one spin. (2 2|2 2) = y raises the open level of beta alone.
    const R g = rough * R(4);
    for (const std::size_t spin : {0U, 1U}) {
        Record<R> m(5, 3, 2);
        const std::string name = spin ? "beta" : "alpha";
        m.repulsion(2, 2, 2, 2, R(1)); // open level: 2 for alpha, 3 for beta
        // The level that closes the gap: 3 for alpha, 1 for beta.
        m.h(3, 3) = R(4);
        const auto gap = [&](const R& level) {
            (spin ? m.h(1, 1) : m.h(3, 3)) = level;
            r = m.run();
        };
        const R least = R(8) * eps<R>(); // of numbers up to 4
        const R at = spin ? R(R(3) - g) : R(R(2) + g), step = spin ? R(-least) : least;
        gap(boundary<R>(R(at + step), R(at - step), gap, "MP2 " + name + " reference gap="));
        const auto& chosen = spin ? r.beta : r.alpha;
        check(*chosen.gap > r.gap && *chosen.gap <= g + least && r.gap == g, "gap at its limit");
        // Inverted in this spin only.
        reject([&] { gap(R(spin ? R(7) / R(2) : R(3) / R(2))); },
               "MP2 " + name + " reference gap=-");
    }
    for (const std::size_t spin : {0U, 1U}) {
        // (0 2|2 0) = 1 lowers level 0 of alpha by one, so that the levels 0 and 1 are close
        // for one spin only.
        Record<R> m(5, 3, 2);
        const std::string name = spin ? "beta" : "alpha";
        m.repulsion(0, 2, 2, 0, R(1));
        m.h(2, 2) = R(2);
        const auto cut = [&](const R& level) {
            m.h(1, 1) = level;
            r = m.run(1);
        };
        const R at = spin ? g : R(g - R(1)), step = R(8) * eps<R>() * (spin ? g : R(1));
        cut(boundary<R>(R(at + step), R(at - step), cut,
                        name + " frozen boundary 1 gap=", invalid_input, "mp2.frozen_core"));
        const auto& chosen = spin ? r.beta : r.alpha;
        const auto& other = spin ? r.alpha : r.beta;
        check(*chosen.freeze_gap > r.gap && *chosen.freeze_gap <= g + R(8) * eps<R>() &&
                  *other.freeze_gap > R(1) / R(2),
              "cut at its limit");
        check(!m.run(2).beta.freeze_gap && m.run(2).beta.active_occupied == 0,
              "all of beta frozen");
        // Rows 0, 1 of one copy are the lowest orbitals of this spin; that of the other spin is
        // the closed orbital 2.
        Record<R> pair(6, 4, 3);
        pair.group({{{{0, 1}}}, {{{2}}}, {{{3}}}, {{{4}}}, {{{5}}}});
        pair.h(1, 1) = R(0);
        pair.h(4, 4) = R(6);
        pair.h(5, 5) = R(7);
        if (spin == 0) {
            pair.exchange(0, 0, 3, R(1)); // rows at -1 for alpha, 0 for beta
            pair.exchange(1, 1, 3, R(1));
            pair.h(2, 2) = -R(1) / R(2);
        } else {
            pair.exchange(2, 2, 3, R(1)); // orbital 2 at -1/2 for alpha, 1/2 for beta
            pair.h(2, 2) = R(1) / R(2);
        }
        reject([&] { pair.run(1); }, name + " frozen boundary 1 splits a symmetry copy",
               invalid_input, "mp2.frozen_core");
    }
    // No limit without a spectrum that fits the cutoff.
    Record<R> m(5, 3, 2);
    m.state.overlap_eigenvalues(0) = m.state.cutoff / R(2);
    reject([&] { m.run(); }, "MP2 reference: the overlap spectrum gives no metric limit");
}

// The scale of the reduction limit is tested itself. The reduction is exact, but the norm of
// both blocks leaves the range: two large levels in one class give NaN, one in each infinity.
template <RealScalar R> void scales() {
    const R top = scalar_traits<R>::largest(), huge = top / R(4) * R(3);
    const auto refused = [&](auto&& change, const char* spin) {
        Record<R> m(5, 3, 2);
        change(m);
        reject([&] { m.run(); }, std::string("MP2 nonfinite limit of the ") + spin +
                                     " semicanonical reduction defect");
    };
    refused([&](auto& m) { m.h(3, 3) = m.h(4, 4) = huge; }, "alpha");
    refused([&](auto& m) { m.h(2, 2) = -huge, m.h(4, 4) = huge; }, "alpha");
    // (2 2|2 2) acts on the open level of beta alone.
    refused([&](auto& m) { m.h(4, 4) = huge, m.repulsion(2, 2, 2, 2, huge); }, "beta");
    refused(
        [&](auto& m) {
            m.h(0, 0) = -top / R(16) * R(7);
            m.repulsion(2, 2, 2, 2, R(top / R(16) * R(15)));
        },
        "beta");
}

// Two faults: the earlier one is reported.
template <RealScalar R> void order() {
    // All faults that one record can have, removed from the first one on.
    const R bad = R(1) / R(4);
    Record<R> m(6, 4, 3);
    const std::vector<Species> singles{{{{0}}}, {{{1}}}, {{{2}}}, {{{3}}}, {{{4}}}, {{{5}}}};
    m.group(singles);
    m.state.history.back().energy_change = R(1);
    m.state.history.back().max_residual = R(1);
    m.s(0, 5) = m.s(5, 0) = bad;
    m.couple(3, 4, bad);          // f_ov of alpha
    m.couple(2, 3, bad);          // f_co of beta
    m.couple(2, 4, bad);          // sum of f_cv
    m.exchange(0, 1, 3, bad);     // reduction of alpha
    m.repulsion(3, 3, 3, 5, bad); // reduction of beta: f_35
    m.h(4, 4) = m.h(3, 3) - R(1); // gap of alpha
    m.h(5, 5) = m.h(2, 2) - R(1); // and of beta
    // The memory limit, then the frozen count, before anything of the reference.
    reject([&] { mp2(m.ref(), {7, 0}); }, "MP2 memory limit out of range", invalid_input,
           "mp2.memory_mib");
    reject([&] { m.run(7); }, "MP2 frozen count", invalid_input, "mp2.frozen_core");
    const auto now = [&](std::string_view text) { reject([&] { m.run(1); }, text); };
    now("MP2 achieved energy change=");
    m.state.history.back().energy_change = R(0);
    now("MP2 achieved orbital gradient=");
    m.state.history.back().max_residual = R(0);
    now("MP2 alpha metric=");
    m.s(0, 5) = m.s(5, 0) = R(0);
    now("MP2 alpha open-virtual Fock block=");
    m.couple(3, 4, R(0));
    now("MP2 beta closed-open Fock block=");
    m.couple(2, 3, R(0));
    now("MP2 sum of the alpha and beta closed-virtual Fock blocks=");
    m.couple(2, 4, R(0));
    now("MP2 alpha semicanonical reduction defect=");
    m.exchange(0, 1, 3, R(0));
    now("MP2 beta semicanonical reduction defect=");
    m.repulsion(3, 3, 3, 5, R(0));
    now("MP2 alpha reference gap=");
    m.h(4, 4) = m.h(5, 5) = R(9);
    m.h(3, 3) = R(8);
    m.repulsion(3, 3, 3, 3, -R(7)); // the open level of beta below the closed ones
    now("MP2 beta reference gap=");
    m.repulsion(3, 3, 3, 3, R(0));
    // A split copy, then a small separation, alpha before beta.
    m.h(1, 1) = R(0);
    m.group({{{{0, 1}}}, {{{2}}}, {{{3}}}, {{{4}}}, {{{5}}}});
    const auto core = [&](std::string_view text) {
        reject([&] { m.run(1); }, text, invalid_input, "mp2.frozen_core");
    };
    core("alpha frozen boundary 1 splits");
    m.group(singles);
    core("alpha frozen boundary 1 gap=");
    m.repulsion(0, 3, 3, 0, R(1)); // level 0 of alpha one lower
    core("beta frozen boundary 1 gap=");
    m.h(1, 1) = R(1);
    // The memory comes after the core, the doubles before the singles.
    Payload none{1};
    reject([&] { evaluate(m.ref(), 1, none); }, "MP2 transformation needs", invalid_input,
           "mp2.memory_mib");
    m.run(1);
    reject([&] { m.run(4); }, "MP2 frozen count", invalid_input, "mp2.frozen_core");
}

// One pair of the singles, and tiny and large f_ia through the whole calculation.
template <RealScalar R> void range() {
    const auto pair = [](const R& difference, const R& gate, const R& f) {
        return single_contribution<R>(difference, gate, f, "beta", 1, 2);
    };
    const R top = scalar_traits<R>::largest(), tiny = math::adjacent(R(0), true), one = R(1);
    check(pair(math::adjacent(one, true), one, R(0)) == 0, "just beyond the limit");
    reject([&] { pair(one, one, R(0)); }, "MP2 singles: denominator=-");
    reject([&] { pair(-one, one, one); }, "must be below -");
    reject([&] { pair(top * R(2), one, one); },
           "MP2 singles: nonfinite denominator, beta (i,a)=1,2");
    check(pair(one, R(0), tiny) == 0, "a lost product is no error");
    check(pair(R(top / R(2)), R(0), R(top / R(4))) == -top / R(8), "a square beyond the range");
    reject([&] { pair(one, R(0), R(top / R(2))); }, "MP2 singles: nonfinite term, beta (i,a)=1,2");
    reject([&] { pair(one, R(0), R(top * R(2) - top * R(2))); }, "MP2 singles: nonfinite term");
    check(pair(R(2), R(0), R(-3)) == R(-9) / R(2), "f^2 / D");
    // Orbital 0 (even) and 2 (odd) are inequivalent. f_02 = +-x stands for a rounding error.
    Record<R> m(3, 2, 1);
    m.group({{{{0}, {1}}, 1}, {{{2}}, -1}});
    const auto coupled = [&](const R& x) {
        m.exchange(0, 2, 1, x);
        m.couple(0, 2, R(x / R(2)));
    };
    // No pair is left out for its species or its size, as long as its square is a number.
    coupled(eps<R>());
    const R single = m.run().open_shell->spin_singles[0], wanted = -eps<R>() * eps<R>() / R(8);
    check(math::abs(R(single - wanted)) <= R(64) * eps<R>() * math::abs(wanted),
          "a small coupling between species");
    const R small = math::sqrt(scalar_traits<R>::smallest_normal()) * eps<R>();
    check(small > R(0) && small * small == R(0), "the square is lost");
    coupled(small);
    const auto r = m.run();
    check(r.open_shell->fock_coupling[0] > R(0) && r.open_shell->singles == R(0),
          "a tiny coupling between species");
    // The sum of the denominators of the doubles is not needed for a single.
    // With the pair frozen only one alpha electron is active: no doubles. f_01 of alpha turns
    // the core, so that the active orbital couples to the virtual one with 4/5 of x / 2.
    Record<R> large(3, 2, 1);
    large.h(0, 0) = R(-9) / R(5) - R(4);
    large.h(1, 1) = R(9) / R(5) - R(4);
    large.h(2, 2) = R(4);
    large.repulsion(0, 1, 1, 1, R(12) / R(5));
    large.couple(0, 1, -R(12) / R(5));
    const auto strong = [&](const R& x) {
        large.exchange(0, 2, 1, x);
        large.couple(0, 2, R(x / R(2)));
        return large.run(1);
    };
    const R root = math::sqrt(top);
    const Mp2Result<R> fine = strong(R(root / R(4)));
    check(!fine.denominator && fine.beta.active_occupied == 0 &&
              fine.open_shell->singles < -top / R(4096) &&
              fine.open_shell->spin_singles[1] == R(0) && math::is_finite(fine.total),
          "singles near the end of the range");
    reject([&] { strong(R(root * R(32))); }, "MP2 singles: nonfinite term, alpha (i,a)=1,2");
}

// One pair with 1/4 and eight with a quarter of its last digit each. The coupled orbital is
// closed; the open one lies below it for alpha and is virtual for beta.
template <RealScalar R> void compensation() {
    const long p = scalar_traits<R>::precision();
    Record<R> m(11, 2, 1);
    m.h(0, 0) = R(0);
    m.h(1, 1) = R(-1);
    m.repulsion(1, 1, 1, 1, R(3));
    const R tiny = math::integer_power(R(R(1) / R(2)), Index((p + 4) / 2));
    for (Index k = 0; k < 9; ++k) {
        const R f = k ? tiny : R(R(1) / R(4));
        m.h(2 + k, 2 + k) = k == 0 ? R(R(1) / R(4)) : p % 2 ? R(1) : R(R(1) / R(2));
        m.exchange(0, 2 + k, 1, R(R(2) * f));
        m.couple(0, 2 + k, f);
    }
    check(m.run().open_shell->spin_singles[0] == -(R(1) + R(2) * eps<R>()) / R(4),
          "compensated sum of the singles");
}

template <RealScalar R> void special() {
    // One electron, one alpha orbital, no virtual orbital, everything frozen.
    for (const auto& [n, a, b, core] : {std::array<Index, 4>{3, 1, 0, 0},
                                        {1, 1, 0, 0},
                                        {2, 2, 1, 0},
                                        {2, 2, 2, 0},
                                        {3, 2, 2, 2},
                                        {2, 0, 0, 0}}) {
        const auto r = Record<R>(n, a, b).run(core);
        check(components(r) == std::array<R, 5>{} && r.total == R(-8) && !r.denominator &&
                  r.plan.peak_payload_bytes == 0 && r.transformed == 0 && r.open_shell,
              "no doubles and no singles");
        check(r.alpha.gap.has_value() == (a > 0 && a < n) &&
                  r.beta.gap.has_value() == (b > 0 && b < n),
              "gaps that exist");
    }
    // The new orbitals have their own labels: the open level of species 1 lies below the
    // closed one for alpha, whose levels are then in another order than those of the SCF.
    Record<R> m(5, 3, 2);
    m.group({{{{0}, {1}, {3}}, 1}, {{{2}, {4}}, -1}});
    m.h(2, 2) = R(1) / R(2);
    m.repulsion(2, 2, 2, 2, R(2));
    m.couple(1, 0, R(1) / R(8)); // two coupled copies
    m.repulsion(1, 3, 0, 3, R(1) / R(8));
    const auto masked = m.run(1);
    m.symmetric = false;
    m.options.prepare = {};
    const auto labels = std::move(m.state.labels[0]);
    m.state.labels[0].clear();
    const auto dense = m.run(1);
    check(masked.opposite_spin < 0 && masked.forbidden > 0 &&
              math::abs(R(masked.total - dense.total)) <= R(64) * eps<R>() * R(8),
          "labels of the new orbitals");
    // Data that do not fit the method.
    const auto wrong = [](auto&& change) {
        Record<R> x(4, 2, 1);
        change(x);
        reject([&] { x.run(); }, "Inconsistent", internal_error);
    };
    wrong([](auto& x) { x.state.restricted_open.reset(); });
    wrong([](auto& x) { x.options.method = scf::Method::uhf; });
    wrong([](auto& x) { x.state.orbital_energies = Vector<R>(3); });
    wrong([](auto& x) { x.state.restricted_open->density_beta = Matrix<R>(3, 3); });
    wrong([](auto& x) {
        x.state.n_alpha = x.problem.n_alpha = 1, x.state.n_beta = x.problem.n_beta = 2;
    });
    Record<R> x(4, 2, 1);
    x.state.restricted_open->density_beta(0, 0) = scalar_traits<R>::largest() * R(2);
    reject([&] { x.run(); }, "MP2 nonfinite beta density");
}

template <RealScalar R> void energies(const std::vector<Case>& all) {
    fixture<R>(all);
    additivity<R>(all);
    conjugate_pair<R>(all);
    unrestricted<R>(all);
    turned_closed_shell<R>(all);
}
template <RealScalar R> void limits() {
    gates<R>();
    scales<R>();
    order<R>();
    range<R>();
    compensation<R>();
    special<R>();
}
} // namespace

// Usage: test_mp2_rohf FIXTURE binary|256|512 energies|limits
int main(int argc, char** argv) {
    try {
        check(argc == 4, "wrong arguments");
        const std::string_view type = argv[2];
        const bool numbers = std::string_view(argv[3]) == "energies";
        establish_numerical_context({.mpfr_precision_bits = type == "512" ? 512 : 256});
        const auto all = read_fixture(argv[1]);
        const auto run = [&]<RealScalar R>() {
            if (numbers)
                energies<R>(all);
            else
                limits<R>();
        };
        if (type == "binary") {
            run.operator()<Binary32>();
            run.operator()<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
            run.operator()<Binary128>();
#endif
            return 0;
        }
#if defined(MAHOQC_ENABLE_MPFR)
        run.operator()<MultiPrecision>();
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
