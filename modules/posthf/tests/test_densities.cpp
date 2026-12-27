// The amplitudes, D(0) and Theta of the second-order energy on hand-made references:
// MPG-EQ-004, MPG-EQ-005, MPG-EQ-007 to MPG-EQ-009 against the numbers of
// tools/reference/mp2-gradient-oracle.py. Budgets, cases and limits:
// docs/verification/mp2-gradients.md, "Budgets of part A" and "Tests of part A".
#include "builder_check.hpp"
#include "densities.hpp"
#include "density_budget.hpp"
#include "transform.hpp"

#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/stored_bytes.hpp"
#include "mahoqc/io/json.hpp"
#include "mahoqc/posthf/open_shell.hpp"

#include <limits>
#include <map>
#include <memory>
#include <set>

namespace {
using namespace mahoqc;
using namespace mahoqc::posthf;
using mahoqc::io::JsonValue;
using posthf::detail::densities;
using enum ErrorKind;
using enum KeptAmplitudes;
// By name: the integral transformation of the program has a product, too.
using linalg::Matrix;
using linalg::Vector;
using test::check, test::columns, test::compare, test::identities, test::magnitudes,
    test::over_functions, test::OverFunctions, test::same, test::Scales, test::scales, test::Shares,
    test::sum, test::transposed, test::whole;

template <class F>
void reject(F&& f, std::string_view text, ErrorKind kind, std::string_view location = "") {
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

// ---- fixture ----------------------------------------------------------------------------
// A decimal, an integer or a fraction of long integers. Numerator and denominator are read as
// numbers below one, so that none of them leaves the range of a small type.
template <RealScalar R> R number(const std::string& text) {
    const std::size_t bar = text.find('/');
    if (bar == std::string::npos)
        return parse_decimal<R>(text);
    const std::size_t from = text.starts_with('-') ? 1 : 0;
    const std::string p = text.substr(from, bar - from), q = text.substr(bar + 1);
    const R ratio = parse_decimal<R>("0." + p) / parse_decimal<R>("0." + q);
    const R value = ratio * parse_decimal<R>("1e" + std::to_string(std::ssize(p) - std::ssize(q)));
    return from ? R(-value) : value;
}
const JsonValue& at(const JsonValue& object, std::string_view key) {
    const JsonValue* const value = object.find(key);
    check(value != nullptr, "fixture: no member " + std::string(key));
    return *value;
}
Index integer(const JsonValue& value) { return std::stoll(value.number_text()); }
std::vector<Index> integers(const JsonValue& value) {
    std::vector<Index> out;
    for (const auto& x : value.elements())
        out.push_back(integer(x));
    return out;
}
// A list of columns with `rows` elements each.
template <RealScalar R> Matrix<R> matrix(const JsonValue& value, Index rows) {
    Matrix<R> out(rows, std::ssize(value.elements()));
    for (Index q = 0; q < out.columns(); ++q) {
        const auto& column = value.elements()[static_cast<std::size_t>(q)].elements();
        check(std::ssize(column) == rows, "fixture: length of a column");
        for (Index p = 0; p < rows; ++p)
            out(p, q) = number<R>(column[static_cast<std::size_t>(p)].string_value());
    }
    return out;
}
template <RealScalar R> Vector<R> vector(const JsonValue& value) {
    Vector<R> out(std::ssize(value.elements()));
    for (Index p = 0; p < out.size(); ++p)
        out(p) = number<R>(value.elements()[static_cast<std::size_t>(p)].string_value());
    return out;
}

// One model of the fixture with a reference made by hand from its own orbitals.
template <RealScalar R> struct Model {
    std::string name;
    Index k, n, n_alpha, n_beta;
    bool stationary;
    scf::Method method;
    Matrix<R> s, h, zero;
    std::vector<R> eri;
    R condition;
    SpinReference<R> ref;
    std::vector<Matrix<R>> d, theta; // the numbers of the fixture
    R singles, doubles;
    const JsonValue& json;
    scf::ScfProblem<R> problem;

    explicit Model(const JsonValue& m)
        : name(at(m, "name").string_value()), k(integer(at(m, "functions"))),
          n(integer(at(m, "orbital_count"))),
          n_alpha(integer(at(at(m, "spins").elements().front(), "occupied"))),
          n_beta(integer(at(at(m, "spins").elements().back(), "occupied"))),
          stationary(at(m, "stationary").boolean_value()),
          method(at(m, "reference").string_value() == "rhf"   ? scf::Method::rhf
                 : at(m, "reference").string_value() == "uhf" ? scf::Method::uhf
                                                              : scf::Method::rohf),
          s(k, k), h(k, k), zero(k, k), eri(static_cast<std::size_t>(k * k * k * k)),
          singles(number<R>(at(at(m, "energies"), "singles").string_value())),
          doubles(number<R>(at(at(m, "energies"), "doubles").string_value())), json(m),
          problem{s, h, zero, eri, {k, k, k, k}, n_alpha, n_beta, 0} {
        const auto symmetric = [&](const char* key, Matrix<R>& to) {
            for (const auto& x : at(m, key).elements()) {
                const Index p = integer(x.elements().at(0)), q = integer(x.elements().at(1));
                to(p, q) = to(q, p) = number<R>(x.elements().at(2).string_value());
            }
        };
        symmetric("overlap", s);
        symmetric("one_electron", h);
        for (const auto& x : at(m, "repulsion").elements()) {
            std::array<Index, 4> i{};
            for (std::size_t slot = 0; slot < 4; ++slot)
                i[slot] = integer(x.elements().at(slot));
            const R value = number<R>(x.elements().at(4).string_value());
            for (int turn = 0; turn < 8; ++turn) {
                const std::size_t first = turn & 1 ? 1 : 0, second = turn & 2 ? 3 : 2;
                std::array<Index, 4> j{i[first], i[1 - first], i[second], i[5 - second]};
                if (turn & 4)
                    j = {j[2], j[3], j[0], j[1]};
                eri[static_cast<std::size_t>(j[0] + k * (j[1] + k * (j[2] + k * j[3])))] = value;
            }
        }
        const Vector<R> kept = vector<R>(at(at(at(m, "overlap_modes"), "kept"), "values"));
        R low = kept(0), high = kept(0);
        for (Index i = 1; i < kept.size(); ++i)
            low = math::min(low, kept(i)), high = math::max(high, kept(i));
        condition = high / low;

        ref.method = method;
        ref.spin_summed = method == scf::Method::rhf;
        for (const auto& spin : at(m, "spins").elements()) {
            SpinOrbitals<R> set;
            set.coefficients = matrix<R>(at(spin, "orbitals"), k);
            set.energies = vector<R>(at(spin, "levels"));
            set.occupied = integer(at(spin, "occupied"));
            set.frozen = integers(at(spin, "frozen"));
            for (Index i = 0; i < set.occupied; ++i)
                if (!std::ranges::binary_search(set.frozen, i))
                    set.active.push_back(i);
            check(set.coefficients.columns() == n && set.energies.size() == n, "fixture: orbitals");
            const Matrix<R> filled = columns(set.coefficients, 0, set.occupied);
            set.density = test::product(filled, transposed(filled));
            d.push_back(matrix<R>(at(spin, "correction"), n));
            theta.push_back(matrix<R>(at(spin, "theta"), k));
            ref.spins.push_back(std::move(set));
        }
        focks();
    }
    Model(const Model&) = delete;
    Model& operator=(const Model&) = delete;

    // f of the determinant over the present orbitals.
    void focks() {
        const Matrix<R>&a = ref.spins.front().density, &b = ref.spins.back().density;
        auto f = scf::spin_fock<R>(problem, method, a, b, true);
        for (std::size_t i = 0; i < ref.spins.size(); ++i) {
            SpinOrbitals<R>& set = ref.spins[i];
            set.fock_ao = std::move(i ? f.beta : f.alpha);
            set.fock = over_orbitals<R>(set.fock_ao, set.coefficients);
        }
    }
    Mp2Densities<R> run(KeptAmplitudes kept = none) const {
        const auto plan = plan_mp2_densities(ref, kept);
        return densities<R>(ref, problem, kept, plan.peak_bytes);
    }
    OverFunctions<R> wanted(std::size_t set) const {
        const auto& s_ = ref.spins[set];
        return over_functions(d[set], theta[set], s_.coefficients, s_.occupied);
    }
};

template <RealScalar R>
OverFunctions<R> of(const SpinReference<R>& ref, const Mp2Densities<R>& x, std::size_t set) {
    const auto& s = ref.spins[set];
    return over_functions(x.correction[set], x.theta[set], s.coefficients, s.occupied);
}
template <RealScalar R>
OverFunctions<R> of(const SpinReference<R>& ref, const Scales<R>& x, std::size_t set) {
    const auto& s = ref.spins[set];
    return over_functions(x.d[set], x.theta[set], magnitudes(s.coefficients), s.occupied);
}
template <RealScalar R>
OverFunctions<R> both(const OverFunctions<R>& a, const OverFunctions<R>& b) {
    return {sum(a.d, b.d), sum(a.theta_occupied, b.theta_occupied),
            sum(a.theta_virtual, b.theta_virtual)};
}

// Every returned amplitude against the list of the fixture, both forms of the holes.
template <RealScalar R> void amplitudes(Shares<R>& shares, const Model<R>& m, const R& factor) {
    const JsonValue& list = at(m.json, "amplitudes");
    const bool closed = m.ref.spin_summed;
    const R big = scales<R>(m.ref, m.eri, m.condition).largest;
    for (const KeptAmplitudes kept : {active, occupied}) {
        const auto x = m.run(kept);
        check(x.kept == kept && x.amplitudes.size() == (closed ? 1U : 3U), m.name + ": blocks");
        const auto place = [&](std::size_t spin, Index column) -> Index {
            if (kept == occupied)
                return column;
            const auto& holes = m.ref.spins[spin].active;
            return std::ranges::find(holes, column) - holes.begin();
        };
        struct Block {
            const char* key;
            std::size_t first, second;
        };
        for (std::size_t at_block = 0; at_block < x.amplitudes.size(); ++at_block) {
            const Block block = closed ? Block{"alpha_beta", 0, 0}
                                       : std::array<Block, 3>{{{"alpha_alpha", 0, 0},
                                                               {"beta_beta", 1, 1},
                                                               {"alpha_beta", 0, 1}}}[at_block];
            const auto &s = m.ref.spins[block.first], &t = m.ref.spins[block.second];
            const AmplitudeBlock<R>& found = x.amplitudes[at_block];
            const auto holes = [&](const SpinOrbitals<R>& set) {
                return kept == occupied ? set.occupied : std::ssize(set.active);
            };
            const std::array<Index, 4> extents{holes(s), m.n - s.occupied, holes(t),
                                               m.n - t.occupied};
            check(found.extents == extents &&
                      found.values.size() == extents[0] * extents[1] * extents[2] * extents[3],
                  m.name + ": extents of " + block.key);
            std::map<std::array<Index, 4>, R> wanted; // i, a, j, b in columns of the spin
            for (const auto& entry : at(list, block.key).elements()) {
                const auto& e = entry.elements();
                const Index i = integer(e.at(0)), j = integer(e.at(1)), a = integer(e.at(2)),
                            b = integer(e.at(3));
                const R value = number<R>(e.at(4).string_value());
                wanted[{i, a, j, b}] = value;
                if (!closed && block.first == block.second) {
                    wanted[{j, a, i, b}] = wanted[{i, b, j, a}] = -value;
                    wanted[{j, b, i, a}] = value;
                }
            }
            std::set<std::array<Index, 4>> seen;
            for (const auto& [key, value] : wanted) {
                const auto [i, a, j, b] = key;
                const std::array<Index, 4> p{place(block.first, i), a - s.occupied,
                                             place(block.second, j), b - t.occupied};
                for (std::size_t axis = 0; axis < 4; ++axis)
                    check(p[axis] >= 0 && p[axis] < extents[axis], m.name + ": place");
                const R delta =
                    math::abs(R(s.energies(i) + t.energies(j) - s.energies(a) - t.energies(b)));
                shares.at_most("amplitudes", R(found(p[0], p[1], p[2], p[3]) - value),
                               R(factor * big / delta), m.name + " " + block.key);
                seen.insert(p);
            }
            for (Index b = 0; b < extents[3]; ++b)
                for (Index j = 0; j < extents[2]; ++j)
                    for (Index a = 0; a < extents[1]; ++a)
                        for (Index i = 0; i < extents[0]; ++i)
                            check(seen.contains({i, a, j, b}) || found(i, a, j, b) == R(0),
                                  m.name + ": an amplitude that must be zero");
        }
        if (m.method != scf::Method::rohf) {
            check(x.singles.empty(), m.name + ": singles");
            continue;
        }
        for (std::size_t spin = 0; spin < 2; ++spin) {
            const auto& s = m.ref.spins[spin];
            check(x.singles[spin].rows() == s.occupied &&
                      x.singles[spin].columns() == m.n - s.occupied,
                  m.name + ": extents of the singles");
            Matrix<R> wanted(s.occupied, m.n - s.occupied), limit = wanted.clone();
            for (const auto& entry : at(list, spin ? "beta" : "alpha").elements()) {
                const Index i = integer(entry.elements().at(0)),
                            a = integer(entry.elements().at(1));
                wanted(i, a - s.occupied) = number<R>(entry.elements().at(2).string_value());
                limit(i, a - s.occupied) = big / (s.energies(a) - s.energies(i));
            }
            shares.matrices("singles", x.singles[spin], wanted, limit, factor, m.name);
        }
    }
}

// The same determinant with other orbitals: all signs changed at places, columns of the same
// class in another order, and orbitals of one level turned. The matrices over functions stay.
template <RealScalar R> int turned(Shares<R>& shares, Model<R>& m, const Scales<R>& scale) {
    std::vector<OverFunctions<R>> wanted, limit;
    for (std::size_t set = 0; set < m.ref.spins.size(); ++set) {
        wanted.push_back(m.wanted(set));
        limit.push_back(of(m.ref, scale, set));
    }
    int turns = 0;
    for (std::size_t set = 0; set < m.ref.spins.size(); ++set) {
        SpinOrbitals<R>& s = m.ref.spins[set];
        const auto swap = [&](Index p, Index q) {
            for (Index mu = 0; mu < m.k; ++mu)
                std::swap(s.coefficients(mu, p), s.coefficients(mu, q));
            std::swap(s.energies(p), s.energies(q));
        };
        std::vector<Index> particles;
        for (Index a = s.occupied; a < m.n; ++a)
            particles.push_back(a);
        for (const auto& space : {s.active, particles})
            for (std::size_t x = 0; x + 1 < space.size(); ++x) {
                const Index p = space[x], q = space[x + 1];
                const R near = R(1024) * scalar_traits<R>::epsilon() * math::abs(s.energies(p));
                if (math::abs(R(s.energies(p) - s.energies(q))) <= near) {
                    ++turns;
                    for (Index mu = 0; mu < m.k; ++mu) {
                        const R a = s.coefficients(mu, p), b = s.coefficients(mu, q);
                        s.coefficients(mu, p) = (R(3) * a + R(4) * b) / R(5);
                        s.coefficients(mu, q) = (R(3) * b - R(4) * a) / R(5);
                    }
                }
                swap(p, q);
                for (Index mu = 0; mu < m.k; ++mu)
                    s.coefficients(mu, p) = -s.coefficients(mu, p);
            }
        // A frozen column changes places with the first active one.
        if (!s.frozen.empty() && !s.active.empty()) {
            swap(s.frozen.front(), s.active.front());
            std::swap(s.frozen.front(), s.active.front());
            std::ranges::sort(s.frozen);
            std::ranges::sort(s.active);
        }
    }
    m.focks();
    const auto x = m.run();
    for (std::size_t set = 0; set < m.ref.spins.size(); ++set)
        compare(shares, of(m.ref, x, set), wanted[set], limit[set], scale.factor,
                m.name + ", turned");
    return turns;
}

// A closed shell against its spin blocks, and the path of ROHF with singles that are zero.
template <RealScalar R> SpinReference<R> as(scf::Method method, const SpinReference<R>& from) {
    SpinReference<R> to;
    to.method = method;
    for (std::size_t spin = 0; spin < 2; ++spin) {
        const SpinOrbitals<R>& s = from.spins[from.spins.size() == 1 ? 0 : spin];
        SpinOrbitals<R> set;
        set.coefficients = s.coefficients.clone();
        set.energies = s.energies.clone();
        set.fock = s.fock.clone();
        set.occupied = s.occupied;
        set.frozen = s.frozen;
        set.active = s.active;
        to.spins.push_back(std::move(set));
    }
    return to;
}

// Whether the occupied orbitals of beta lie in the space of those of alpha: the determinant is
// then one of ROHF as well. Other values are far from zero in these models.
template <RealScalar R> bool nested(const Model<R>& m) {
    const auto &alpha = m.ref.spins.front(), &beta = m.ref.spins.back();
    const Matrix<R> a = columns(alpha.coefficients, 0, alpha.occupied),
                    b = columns(beta.coefficients, 0, beta.occupied),
                    inside = test::product(a, test::product(transposed(a), test::product(m.s, b)));
    R most(0);
    for (Index i = 0; i < m.n; ++i)
        for (Index mu = 0; mu < m.k; ++mu)
            most = math::max(most, R(math::abs(R(b(mu, i) - inside(mu, i)))));
    return most <= math::sqrt(scalar_traits<R>::epsilon());
}

// Through the checks of the reference: a finished SCF record with the determinant of the model.
// For ROHF the orbitals of each class are turned, and the core is found again. The record is
// gone before the densities are computed.
template <RealScalar R> bool built(Shares<R>& shares, const Model<R>& m, const Scales<R>& scale) {
    const auto &alpha = m.ref.spins.front(), &beta = m.ref.spins.back();
    if (!m.stationary || alpha.frozen.size() != beta.frozen.size())
        return false;
    auto options = std::make_unique<scf::ScfOptions<R>>(scf::default_options<R>());
    auto state = std::make_unique<scf::ScfResult<R>>();
    options->method = m.method;
    options->overlap_eigenvalue =
        number<R>(at(at(m.json, "overlap_modes"), "cutoff").string_value());
    state->cutoff = options->overlap_eigenvalue;
    state->n_alpha = m.n_alpha;
    state->n_beta = m.n_beta;
    state->history = {{1, R(-7), std::nullopt, R(1)}, {2, R(-8), R(0), R(0)}};
    state->total = R(-8);
    std::vector<R> spectrum;
    for (const char* group : {"dropped", "kept"}) {
        const Vector<R> values = vector<R>(at(at(at(m.json, "overlap_modes"), group), "values"));
        for (Index i = 0; i < values.size(); ++i)
            spectrum.push_back(values(i));
    }
    std::ranges::sort(spectrum);
    state->overlap_eigenvalues = Vector<R>(m.k);
    for (Index i = 0; i < m.k; ++i)
        state->overlap_eigenvalues(i) = spectrum[static_cast<std::size_t>(i)];
    state->density = sum(alpha.density, beta.density);
    state->orbital_energies = alpha.energies.clone();
    state->coefficients = alpha.coefficients.clone();
    if (m.method == scf::Method::uhf)
        state->unrestricted.emplace(alpha.density.clone(), beta.density.clone(),
                                    beta.coefficients.clone(), beta.energies.clone(), R(0));
    if (m.method == scf::Method::rohf) {
        state->restricted_open.emplace(alpha.density.clone(), beta.density.clone(), R(0));
        state->coefficients = matrix<R>(at(m.json, "common_orbitals"), m.k);
        for (const auto& [from, to] : {std::pair{Index{0}, m.n_beta},
                                       std::pair{m.n_beta, m.n_alpha}, std::pair{m.n_alpha, m.n}})
            for (Index p = from; p + 1 < to; ++p)
                for (Index mu = 0; mu < m.k; ++mu) {
                    const R a = state->coefficients(mu, p), b = state->coefficients(mu, p + 1);
                    state->coefficients(mu, p) = (R(3) * a + R(4) * b) / R(5);
                    state->coefficients(mu, p + 1) = (R(3) * b - R(4) * a) / R(5);
                }
    }
    const Index core = std::ssize(alpha.frozen);
    auto problem = std::make_unique<scf::ScfProblem<R>>(m.problem);
    const Mp2Result<R> energy = test::with_builder<R>({*problem, *state, *options}, {core});
    const SpinReference<R> ref = make_spin_reference<R>({*problem, *state, *options}, core);
    state.reset();
    options.reset();
    problem.reset();
    const auto x = mp2_densities<R>(ref, m.problem);
    for (std::size_t set = 0; set < ref.spins.size(); ++set)
        compare(shares, of(ref, x, set), m.wanted(set), of(m.ref, scale, set), scale.factor,
                m.name + ", built");
    const Scales<R> own = scales<R>(ref, m.eri, m.condition);
    identities<R>(shares, ref, x, own, energy.open_shell ? energy.open_shell->singles : R(0),
                  R(energy.same_spin + energy.opposite_spin), 0, m.name + ", built");
    return true;
}

template <RealScalar R> void fixture(const JsonValue& file) {
    Shares<R> direct, other, through;
    int turns = 0, references = 0, lists = 0, equal = 0, one = 0, outside = 0, models = 0,
        traces = 0;
    std::set<scf::Method> methods;
    for (const auto& json : at(file, "models").elements()) {
        Model<R> m(json);
        ++models;
        const Scales<R> scale = scales<R>(m.ref, m.eri, m.condition);
        const auto x = m.run();
        for (std::size_t set = 0; set < m.ref.spins.size(); ++set) {
            traces += !(x.measured.trace[set] == R(0));
            compare(direct, of(m.ref, x, set), m.wanted(set), of(m.ref, scale, set), scale.factor,
                    m.name);
            // Theta outside the orbital space: S C (C^T Theta) differs from Theta.
            const auto& c = m.ref.spins[set].coefficients;
            const auto inside =
                test::product(test::product(m.s, c), test::product(transposed(c), x.theta[set]));
            R most(0);
            for (Index p = 0; p < m.n; ++p)
                for (Index mu = 0; mu < m.k; ++mu)
                    most = math::max(most, R(math::abs(R(inside(mu, p) - x.theta[set](mu, p)))));
            outside += most > R(1) / R(1000);
        }
        identities<R>(direct, m.ref, x, scale, m.singles, m.doubles, 0, m.name);
        if (!at(json, "amplitudes").is_null()) {
            amplitudes(direct, m, scale.factor);
            ++lists;
        }
        // The limit: the planned bytes are enough, one less is not; no number depends on it or on
        // what is kept.
        for (const KeptAmplitudes kept : {none, active, occupied}) {
            const Mp2DensityPlan plan = plan_mp2_densities(m.ref, kept);
            const auto at_limit = densities<R>(m.ref, m.problem, kept, plan.peak_bytes),
                       wide = mp2_densities<R>(m.ref, m.problem, {kept, 64});
            same(at_limit, x, m.name + ", planned limit");
            same(wide, at_limit, m.name + ", wide limit");
            if (plan.peak_bytes > 0)
                reject([&] { densities<R>(m.ref, m.problem, kept, plan.peak_bytes - 1); },
                       "MP2 densities phase needs at least " + std::to_string(plan.peak_bytes) +
                           " bytes",
                       invalid_input, "mp2.memory_mib");
        }
        if (m.ref.spin_summed || (m.method == scf::Method::uhf && m.stationary)) {
            const auto to = m.ref.spin_summed ? scf::Method::uhf : scf::Method::rohf;
            const SpinReference<R> second = as<R>(to, m.ref);
            const Scales<R> own = scales<R>(second, m.eri, m.condition);
            const auto y =
                densities<R>(second, m.problem, none, plan_mp2_densities(second, none).peak_bytes);
            const auto a = of(second, y, 0), b = of(second, y, 1);
            const auto p = of(second, own, 0), q = of(second, own, 1);
            if (m.ref.spin_summed) {
                compare(other, both(a, b), of(m.ref, x, 0), both(p, q), own.factor,
                        m.name + ", spin blocks");
            } else {
                const bool shared = nested(m);
                const std::string what = m.name + (shared ? ", one determinant" : ", zero singles");
                compare(other, a, of(m.ref, x, 0), p, own.factor, what);
                compare(other, b, of(m.ref, x, 1), q, own.factor, what);
                one += shared && m.n_beta > 0 && math::abs(m.doubles) > R(1) / R(1000);
            }
            identities<R>(other, second, y, own, R(0), m.doubles, 0, m.name + ", other form");
            ++equal;
        }
        methods.insert(m.method);
        references += built(through, m, scale);
        turns += turned(other, m, scale);
    }
    // No number of models is required, but one of each kind that the tests are for.
    check(methods.size() == 3 && lists > 0 && references > 0 && turns > 0 && equal > 0 && one > 0 &&
              outside > 0,
          "the fixture lacks a kind of model");
    check(traces > 0, "no reported trace of D(0) shows a last digit");
    std::cout << models << " models, " << lists << " with amplitudes, " << references
              << " through the checks, " << turns << " turned levels, " << outside
              << " sets with a part outside, " << one << " determinants of UHF and ROHF\n";
    direct.print("fixture");
    other.print("other orbitals and forms");
    through.print("through the checks of the reference");
}

// ---- limits -----------------------------------------------------------------------------
// All models with what the tests need, wherever they are in the file: exact numbers, a
// stationary determinant, active levels that differ, two virtual orbitals of each spin, and
// either no core and two active holes of each spin or, with `core`, a core of each spin and two
// active holes of alpha.
std::vector<const JsonValue*> suitable(const JsonValue& file, std::string_view method, bool core) {
    std::vector<const JsonValue*> found;
    for (const auto& m : at(file, "models").elements()) {
        bool fits = at(m, "reference").string_value() == method && at(m, "exact").boolean_value() &&
                    at(m, "stationary").boolean_value() && !at(m, "amplitudes").is_null();
        const auto& spins = at(m, "spins").elements();
        for (const auto& spin : spins) {
            const Index occupied = integer(at(spin, "occupied")),
                        frozen = std::ssize(at(spin, "frozen").elements());
            fits = fits && (frozen > 0) == core &&
                   (occupied - frozen >= 2 || (core && &spin != &spins.front())) &&
                   integer(at(m, "orbital_count")) >= occupied + 2;
        }
        if (fits)
            found.push_back(&m);
    }
    check(!found.empty(), "the fixture has no model for a test of " + std::string(method));
    return found;
}

// The largest power of two that is not above the bound.
template <RealScalar R> R power_below(const R& bound) {
    std::vector<R> squares{R(2)};
    while (squares.back() < math::sqrt(bound))
        squares.push_back(squares.back() * squares.back());
    R power(1);
    for (auto it = squares.rbegin(); it != squares.rend(); ++it)
        if (power <= bound / *it)
            power *= *it;
    return power;
}

// Levels, f and integrals times a power of two: the amplitudes and D(0) stay, Theta follows.
// Near the upper end every bit is the same. Near the lower end small terms are lost and must
// not be refused.
template <RealScalar R> void scaled(const JsonValue& json) {
    const Model<R> m(json);
    const auto x = m.run(active);
    const R up = power_below<R>(scalar_traits<R>::largest() / R(1 << 24)),
            down = R(1) / power_below<R>(R(1) / (scalar_traits<R>::smallest_normal() * R(1 << 24)));
    for (const R& factor : {up, down}) {
        std::vector<R> eri = m.eri;
        for (R& value : eri)
            value *= factor;
        auto problem = m.problem;
        problem.eri = eri;
        SpinReference<R> ref = as<R>(m.method, m.ref);
        if (m.ref.spin_summed)
            ref.spin_summed = true, ref.spins.pop_back();
        for (auto& s : ref.spins)
            for (Index q = 0; q < m.n; ++q) {
                s.energies(q) *= factor;
                for (Index p = 0; p < m.n; ++p)
                    s.fock(p, q) *= factor;
            }
        const auto y = mp2_densities<R>(ref, problem, {active, 64});
        const bool bits = factor > R(1);
        // Of the numbers of the model, all of order one, at most this share is lost below.
        const R loss = bits ? R(0) : R(R(4096) * whole<R>(m.k) * scalar_traits<R>::epsilon());
        const auto near = [&](const R& a, const R& b) {
            check(math::abs(R(a - b)) <= loss, m.name + ": scaled by " + format_decimal(factor) +
                                                   ": " + format_decimal(a) + " and " +
                                                   format_decimal(b));
        };
        for (std::size_t set = 0; set < ref.spins.size(); ++set)
            for (Index q = 0; q < m.n; ++q) {
                for (Index p = 0; p < m.n; ++p)
                    near(y.correction[set](p, q), x.correction[set](p, q));
                for (Index mu = 0; mu < m.k; ++mu)
                    near(R(y.theta[set](mu, q) / factor), x.theta[set](mu, q));
            }
        for (std::size_t block = 0; block < x.amplitudes.size(); ++block)
            for (Index i = 0; i < x.amplitudes[block].values.size(); ++i)
                near(y.amplitudes[block].values(i), x.amplitudes[block].values(i));
    }
}

template <RealScalar R> void range(const JsonValue& json) {
    const Model<R> m(json);
    const std::string spin = m.ref.spin_summed ? "closed-shell" : "",
                      first = "MP2 densities: nonfinite " + (spin.empty() ? "alpha" : spin);
    const auto with = [&](auto&& change, std::string_view text) {
        std::vector<R> eri = m.eri;
        SpinReference<R> ref = as<R>(m.method, m.ref);
        if (m.ref.spin_summed)
            ref.spin_summed = true, ref.spins.pop_back();
        change(eri, ref);
        auto problem = m.problem;
        problem.eri = eri;
        const auto run = [&] { return mp2_densities<R>(ref, problem); };
        if (text.empty())
            run();
        else
            reject(run, text, numerical_failure);
    };
    const R top = scalar_traits<R>::largest(), infinity = top * R(2), nan = infinity - infinity;
    // Every orbital of these models that is not a single function contains the element used.
    for (const R& x : {nan, infinity})
        with([&](auto& eri, auto&) { std::ranges::fill(eri, x); },
             "MP2 densities: nonfinite " + spin);
    // One integral among finite ones, at a place that the first amplitude needs.
    with(
        [&](auto& eri, auto& ref) {
            const auto& c = ref.spins.front().coefficients;
            Index mu = 0, nu = 0;
            const Index i = ref.spins.front().active.front(), a = ref.spins.front().occupied;
            for (Index x = 0; x < m.k; ++x) {
                if (math::abs(c(x, i)) > math::abs(c(mu, i)))
                    mu = x;
                if (math::abs(c(x, a)) > math::abs(c(nu, a)))
                    nu = x;
            }
            for (const auto& [p, q] : {std::pair{mu, nu}, {nu, mu}})
                for (const auto& [r, s] : {std::pair{mu, nu}, {nu, mu}})
                    eri[static_cast<std::size_t>(p + m.k * (q + m.k * (r + m.k * s)))] = nan;
        },
        " amplitude (i,a,j,b)=");
    // Finite amplitudes whose squares overflow, then only their products with integrals.
    with(
        [&](auto& eri, auto&) {
            const R big = math::sqrt(top) * R(64);
            for (R& x : eri)
                x *= big;
        },
        first + " D(0)");
    with(
        [&](auto& eri, auto& ref) {
            const R big = math::sqrt(top) * R(4096);
            for (R& x : eri)
                x *= big;
            for (auto& s : ref.spins)
                for (Index p = 0; p < m.n; ++p)
                    s.energies(p) *= R(1 << 20); // amplitudes stay below the root of the range
        },
        first + " Theta");
    // Products lost to underflow are no error.
    with(
        [&](auto& eri, auto&) {
            const R tiny = math::sqrt(scalar_traits<R>::smallest_normal()) / R(1024);
            for (R& x : eri)
                x *= tiny;
        },
        "");
    if (m.method != scf::Method::rohf)
        return;
    with([&](auto&, auto& ref) { ref.spins[1].fock(ref.spins[1].active.front(), m.n - 1) = nan; },
         "MP2 densities: nonfinite beta single amplitude (i,a)=");
    with(
        [&](auto&, auto& ref) {
            const Index i = ref.spins[0].active.front();
            ref.spins[0].energies(i) = -top;
            ref.spins[0].energies(m.n - 1) = top; // the difference leaves the range
        },
        "MP2 densities: nonfinite alpha single amplitude");
    with(
        [&](auto&, auto& ref) {
            auto& s = ref.spins[0];
            for (Index a = s.occupied; a < m.n; ++a)
                for (const Index i : s.active)
                    s.fock(i, a) = math::sqrt(top) * R(1024);
        },
        "MP2 densities: nonfinite alpha D(0)");
}

// Ten functions that are the orbitals of both spins: hole 0 of one spin, holes 0 to 8 of the
// other, whose only particle is 9. Every denominator is -1, so that t_0j^a9 = -(0a|j9).
template <RealScalar R> struct Ten {
    Matrix<R> none_needed;
    std::vector<R> eri = std::vector<R>(10000);
    SpinReference<R> ref;
    std::size_t single; // the spin with one hole

    explicit Ten(std::size_t spin) : single(spin) {
        ref.method = scf::Method::uhf;
        for (std::size_t at_spin = 0; at_spin < 2; ++at_spin) {
            SpinOrbitals<R> set;
            set.occupied = at_spin == single ? 1 : 9;
            set.coefficients = Matrix<R>(10, 10);
            set.fock = Matrix<R>(10, 10);
            set.energies = Vector<R>(10);
            for (Index p = 0; p < 10; ++p) {
                set.coefficients(p, p) = 1;
                set.energies(p) = set.fock(p, p) = p < set.occupied ? R(0) : R(R(1) / R(2));
                if (p < set.occupied)
                    set.active.push_back(p);
            }
            ref.spins.push_back(std::move(set));
        }
    }
    void amplitude(Index j, Index a, const R& x) {
        const auto put = [&](Index p, Index q, Index r, Index s) {
            eri[static_cast<std::size_t>(p + 10 * (q + 10 * (r + 10 * s)))] = x;
        };
        for (const auto& [p, q, r, s] :
             {std::array<Index, 4>{0, a, j, 9}, std::array<Index, 4>{j, 9, 0, a}}) {
            put(p, q, r, s);
            put(q, p, r, s);
            put(p, q, s, r);
            put(q, p, s, r);
        }
    }
    Mp2Densities<R> run() const {
        const scf::ScfProblem<R> problem{none_needed,      none_needed, none_needed, eri,
                                         {10, 10, 10, 10}, 0,           0,           R(0)};
        return mp2_densities<R>(ref, problem);
    }
};

// A sum over the second holes of 1 and eight terms of a quarter or half of the last digit, and
// sums that leave the range in one block of D(0) alone.
template <RealScalar R> void ten() {
    const long p = scalar_traits<R>::precision();
    const R tiny = math::integer_power(R(R(1) / R(2)), Index((p + 1) / 2));
    for (const std::size_t single : {0U, 1U}) {
        Ten<R> m(single);
        for (Index j = 0; j < 9; ++j)
            m.amplitude(j, 9, j == 0 ? R(1) : tiny);
        const auto x = m.run();
        const R sum = R(1) + R(8) * tiny * tiny;
        check(sum > R(1), "the small terms are no part of the sum");
        check(x.correction[single](0, 0) == -sum && x.correction[single](9, 9) == sum,
              "compensated sums of D(0)");
        check(x.theta[single](0, 0) == -R(2) * sum && x.theta[single](9, 9) == -R(2) * sum,
              "compensated sums of Theta");
    }
    const R large = math::sqrt(R(scalar_traits<R>::largest() / R(8) * R(5)));
    Ten<R> holes(0); // alpha: sum over two particles for D_ij, one in each D_ab
    holes.amplitude(0, 9, large);
    holes.amplitude(0, 1, large);
    reject([&] { holes.run(); }, "MP2 densities: nonfinite alpha D(0)", numerical_failure);
    Ten<R> particles(1); // alpha: sum over two holes for D_ab
    particles.amplitude(0, 9, large);
    particles.amplitude(1, 9, large);
    reject([&] { particles.run(); }, "MP2 densities: nonfinite alpha D(0)", numerical_failure);
    // A denominator beyond the range would make an amplitude zero.
    Ten<R> far(0);
    far.amplitude(0, 9, R(1));
    for (auto& s : far.ref.spins)
        for (Index a = s.occupied; a < 10; ++a)
            s.energies(a) = scalar_traits<R>::largest() / R(4) * R(3);
    reject([&] { far.run(); }, "MP2 densities: nonfinite alpha-alpha amplitude", numerical_failure);
    // Two amplitudes that overflow: the one with the smaller second hole is named.
    Ten<R> two(1);
    for (const Index j : {5, 3})
        two.amplitude(j, 9, scalar_traits<R>::largest() / R(4) * R(3));
    for (auto& s : two.ref.spins)
        for (Index a = s.occupied; a < 10; ++a)
            s.energies(a) = R(1) / R(8);
    reject([&] { two.run(); }, "nonfinite beta-alpha amplitude (i,a,j,b)=0,9,3,9",
           numerical_failure);
}

// The reported values where a fault of the measurement shows. `signals` counts, for each set and
// for the holes and the particles, the planted couplings that break MPG-EQ-005 visibly.
using Signals = std::map<std::pair<std::size_t, bool>, int>;
template <RealScalar R> void measured_values(const JsonValue& json, Signals& signals) {
    Shares<R> shares;
    Model<R> m(json);
    for (auto& s : m.ref.spins)
        for (Index p = 0; p < m.n; ++p)
            s.labels.push_back({static_cast<std::size_t>(p % 2), p / 2, 0});
    // With (pq|rs) other than (qp|rs) the traces of Theta over the occupied and over the virtual
    // orbitals differ, which are equal for each spin otherwise.
    std::vector<R> eri = m.eri;
    for (Index i = 0; i < std::ssize(eri); ++i)
        if (i % m.k > i / m.k % m.k)
            eri[static_cast<std::size_t>(i)] *= R(2);
    auto problem = m.problem;
    problem.eri = eri;
    const auto x = mp2_densities<R>(m.ref, problem);
    test::reported(shares, m.ref, x, m.name + ", asymmetric integrals");
    const auto apart = [](const R& a, const R& b) -> bool {
        return math::abs(R(a - b)) > math::abs(a) / R(1024);
    };
    const auto &o = x.measured.theta_occupied, &v = x.measured.theta_virtual;
    check(*x.measured.species_correction > R(0) && *x.measured.species_theta > R(0) &&
              apart(o[0], v[0]) &&
              (m.ref.spin_summed || (apart(o[1], v[1]) && apart(o[0], o[1]) && apart(v[0], v[1]))),
          m.name + ": the reported values are not told apart");
    // f with a coupling of two virtual or of two occupied orbitals that the levels do not know.
    for (std::size_t set = 0; set < m.ref.spins.size(); ++set)
        for (const bool particles : {true, false}) {
            Model<R> bad(json);
            SpinOrbitals<R>& spin = bad.ref.spins[set];
            const Index p = particles ? spin.occupied : spin.active.at(0),
                        q = particles ? spin.occupied + 1 : spin.active.at(1);
            spin.fock(p, q) += R(1);
            spin.fock(q, p) += R(1);
            const auto y = bad.run();
            test::reported(shares, bad.ref, y, m.name + ", planted coupling");
            signals[{set, particles}] += y.measured.rotation_defect > R(1) / R(1024);
        }
}

// Reported values that leave the range although every element of D(0) and Theta is finite. Two
// holes 0, 1 and two particles 2, 3 of a closed shell with t = -x for (02|02) and (13|13) alone:
// D(0) is -2, -2, 2, 2 and Theta -4 `gap`, both times x^2. (20|..) and (31|..) are `other` times
// (02|..) and (13|..), and with them Theta of the particles.
template <RealScalar R> void reported_range() {
    const R top = scalar_traits<R>::largest();
    const auto refused = [&](const R& x, const R& gap, const R& other, auto&& change,
                             std::string_view text) {
        SpinReference<R> ref;
        ref.spin_summed = true;
        SpinOrbitals<R> s;
        s.occupied = 2;
        s.active = {0, 1};
        s.coefficients = Matrix<R>(4, 4);
        s.fock = Matrix<R>(4, 4);
        s.energies = Vector<R>(4);
        std::vector<R> eri(256);
        for (Index p = 0; p < 4; ++p) {
            s.coefficients(p, p) = 1;
            s.energies(p) = p < 2 ? R(0) : R(gap / R(2));
        }
        for (const Index i : {0, 1})
            for (const Index p : {i, i + 2})
                for (const Index q : {i, i + 2})
                    eri[static_cast<std::size_t>(p + 4 * (2 * i + 2 - p) +
                                                 16 * (q + 4 * (2 * i + 2 - q)))] =
                        p == i ? R(x * gap) : R(other * x * gap);
        change(s.fock);
        ref.spins.push_back(std::move(s));
        const Matrix<R> none_needed;
        const scf::ScfProblem<R> problem{none_needed,  none_needed, none_needed, eri,
                                         {4, 4, 4, 4}, 2,           2,           R(0)};
        reject([&] { mp2_densities<R>(ref, problem); }, text, numerical_failure);
    };
    const auto nothing = [](Matrix<R>&) {};
    const R root = math::sqrt(top);
    refused(root * R(3) / R(8) * math::sqrt(R(2)), R(1) / R(16), R(1), nothing,
            "MP2 densities: nonfinite closed-shell trace of D(0)");
    refused(root * R(3) / R(8), R(1), R(1) / R(2), nothing,
            "MP2 densities: nonfinite closed-shell trace of Theta");
    refused(root * R(3) / R(16), R(1), R(4), nothing,
            "MP2 densities: nonfinite closed-shell trace of Theta");
    refused(
        R(1), R(1), R(1), [&](Matrix<R>& f) { f(2, 2) = top; },
        "MP2 densities: nonfinite sum of D(0) f");
    refused(
        R(1), R(1), R(1), [&](Matrix<R>& f) { f(0, 1) = f(1, 0) = top; },
        "MP2 densities: nonfinite defect of MPG-EQ-005");
    // Theta over functions 0 and 8 is finite, their sum for hole 0 and particle 9 of alpha is not.
    // Function 8 is no active orbital of a spin, so that its large integral makes no amplitude.
    Ten<R> m(1);
    m.amplitude(0, 9, R(1));
    m.amplitude(0, 8, top / R(32) * R(3));
    m.ref.spins[0].active.pop_back();
    m.ref.spins[0].frozen = {8};
    m.ref.spins[0].coefficients(8, 0) = 4;
    m.ref.spins[1].coefficients(8, 8) = 0;
    for (auto& s : m.ref.spins)
        for (Index p = 0; p < 10; ++p)
            s.labels.push_back({static_cast<std::size_t>(p % 2), p / 2, 0});
    reject([&] { m.run(); }, "MP2 densities: nonfinite element of Theta between species",
           numerical_failure);
}

// The planner: numbers of the design by hand, sizes beyond the range, the order of the errors.
void plans() {
    using posthf::detail::plan_densities, posthf::detail::SpinCounts;
    const auto plan = [](Index k, std::vector<SpinCounts> spins, KeptAmplitudes kept) {
        const auto p = plan_densities(k, spins, kept, 1);
        return std::array<Index, 2>{p.amplitude_bytes, p.peak_bytes};
    };
    using Pair = std::array<Index, 2>;
    const auto expect = [](const Pair& found, Index kept, Index arrays) {
        check(found == Pair{kept, kept + arrays},
              "plan: " + std::to_string(found[0]) + " " + std::to_string(found[1]) +
                  " in place of " + std::to_string(kept) + " " + std::to_string(kept + arrays));
    };
    // K = 4, O = 2, V = 2: V K^2 + max(K^3, V (V K + O K + O V)) = 32 + max(64, 40).
    expect(plan(4, {{2, 2, 2}}, none), 0, 96);
    expect(plan(4, {{2, 2, 2}}, active), 16, 96);
    expect(plan(4, {{2, 1, 2}}, active), 4, 96);
    expect(plan(4, {{2, 1, 2}}, occupied), 16, 96);
    // Step 3 is the larger one only for two spins, K = 16: 15 * 256 + 15 (16 * 16 + 64).
    expect(plan(16, {{8, 8, 8}, {1, 1, 15}}, none), 0, 3840 + 4800);
    expect(plan(10, {{4, 4, 6}}, none), 0, 600 + 1000);
    expect(plan(4, {{0, 0, 4}}, active), 0, 0);
    expect(plan(4, {{4, 4, 0}}, active), 0, 0);
    // Two spins: x_a = 3 * 2, x_b = 1 * 4, K = 5. tau = beta: 100 + max(125, 4 * max(31, 29)).
    expect(plan(5, {{3, 3, 2}, {1, 1, 4}}, active), 36 + 16 + 24, 225);
    // One spin frozen: no array for it, a block of zeros in the padded form.
    expect(plan(5, {{3, 3, 2}, {1, 0, 4}}, active), 36, 50 + 125);
    expect(plan(5, {{3, 3, 2}, {1, 0, 4}}, occupied), 36 + 16 + 24, 50 + 125);
    expect(plan(6, {{3, 3, 3}, {2, 2, 4}}, none), 0, 144 + 216);
    const Index huge = std::numeric_limits<Index>::max() / 2;
    const std::vector<SpinCounts> wide{{huge, huge, huge}}, normal{{2, 2, 2}};
    reject([&] { plan_densities(4, wide, active, 1); }, "out of range", unsupported);
    reject([&] { plan_densities(huge, normal, none, 1); }, "out of range", unsupported);
    reject([&] { plan_densities(4, normal, active, huge); }, "out of range", unsupported);
}

template <RealScalar R> void contract(const JsonValue& json) {
    const Model<R> m(json);
    const auto run = [&](const SpinReference<R>& ref, const scf::ScfProblem<R>& problem) {
        reject([&] { mp2_densities<R>(ref, problem); }, "Inconsistent reference", internal_error);
    };
    for (const Index mib : {Index{0}, Index{-1}, std::numeric_limits<Index>::max()})
        reject([&] { mp2_densities<R>(m.ref, m.problem, {none, mib}); },
               "MP2 memory limit out of range", invalid_input, "mp2.memory_mib");
    auto problem = m.problem;
    problem.eri = problem.eri.first(problem.eri.size() - 1);
    run(m.ref, problem);
    problem = m.problem;
    problem.eri_shape[2] += 1;
    run(m.ref, problem);
    const auto wrong = [&](auto&& change) {
        SpinReference<R> ref = as<R>(m.method, m.ref);
        change(ref);
        run(ref, m.problem);
        reject([&] { plan_mp2_densities<R>(ref, none); }, "Inconsistent reference", internal_error);
    };
    wrong([](auto& r) { r.spins.pop_back(); });
    wrong([](auto& r) { r.spin_summed = true; });
    wrong([](auto& r) { r.method = scf::Method::rhf; });
    wrong([](auto& r) { r.spins[1].energies = Vector<R>(1); });
    wrong([](auto& r) { r.spins[1].fock = Matrix<R>(1, 1); });
    wrong([&](auto& r) { r.spins[1].coefficients = Matrix<R>(m.k, m.n - 1); });
    wrong([](auto& r) { r.spins[0].active.pop_back(); });
    wrong([](auto& r) { r.spins[0].active.back() = r.spins[0].occupied; });
    wrong([](auto& r) { r.spins[0].active.back() = r.spins[0].active.front(); });
    wrong([](auto& r) { std::ranges::reverse(r.spins[0].active); });
    wrong([](auto& r) { r.spins[0].labels.resize(1); });
    wrong([&](auto& r) { r.spins[0].occupied = m.n + 1; });
}

template <RealScalar R> void limits(const JsonValue& file) {
    for (const std::string_view method : {"rhf", "uhf", "rohf"}) {
        Signals signals;
        for (const JsonValue* m : suitable(file, method, false)) {
            scaled<R>(*m);
            range<R>(*m);
            measured_values<R>(*m, signals);
        }
        for (const auto& [place, count] : signals)
            check(count > 0, "no planted coupling shows for " + std::string(method));
    }
    ten<R>();
    reported_range<R>();
    for (const JsonValue* m : suitable(file, "uhf", false))
        contract<R>(*m);
    for (const JsonValue* m : suitable(file, "rohf", true))
        contract<R>(*m);
}
} // namespace

// Usage: test_mp2_densities FIXTURE binary|256|512 fixture|limits
int main(int argc, char** argv) {
    try {
        check(argc == 4, "wrong arguments");
        const std::string_view type = argv[2];
        const bool numbers = std::string_view(argv[3]) == "fixture";
        establish_numerical_context({.mpfr_precision_bits = type == "512" ? 512 : 256});
        const JsonValue file = io::read_json_file(argv[1]);
        check(at(file, "format").string_value() == "mahoqc-mp2-densities-reference",
              "not the fixture of this test");
        const auto run = [&]<RealScalar R>() {
            if (numbers)
                fixture<R>(file);
            else
                limits<R>(file);
        };
        if (type == "binary") {
            plans();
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
