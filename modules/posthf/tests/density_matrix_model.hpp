#ifndef MAHOQC_POSTHF_TESTS_DENSITY_MATRIX_MODEL_HPP
#define MAHOQC_POSTHF_TESTS_DENSITY_MATRIX_MODEL_HPP

// The models of data/mp2-density-matrices.json, whose format is documented in
// tools/reference/mp2_gradient_matrices.py, joined with their records in the files of
// response_gradient and scf_gradient, and the scales for given matrices, which the file does not
// have: docs/verification/mp2-gradients.md, "Reading of the first two rows" and "Given matrices".

#include "contraction_model.hpp"
#include "density_matrices.hpp"
#include "rohf_comparison.hpp"
#include "views.hpp"

#include <array>
#include <optional>

#if defined(MAHOQC_ENABLE_MPFR)
#include <gmp.h>
#endif

namespace mahoqc::posthf::test {
using io::JsonValue;
using linalg::Vector;
using response_gradient::test::convert;
using response_gradient::test::integer;
using response_gradient::test::member;
using response_gradient::test::number;
using response_gradient::test::Real64;
using response_gradient::test::Table;
using response_gradient::test::table;
namespace rt = mahoqc::response_gradient::test;

inline std::size_t place(Index i) { return static_cast<std::size_t>(i); }
// Of the element p >= q of a TRIANGLE, which is that of (q, p) in a packed block of order one.
inline Index lower_place(Index p, Index q) { return p * (p + 1) / 2 + q; }

// ---- the numbers of the file ------------------------------------------------------------------

// A LIST: signed places in the list `values` of `record`.
template <RealScalar R> std::vector<R> listed(const JsonValue& list, const std::vector<R>& values) {
    std::vector<R> out;
    for (const JsonValue& x : list.elements()) {
        const Index j = integer(x);
        out.push_back(j == 0  ? R(0)
                      : j > 0 ? values.at(place(j - 1))
                              : R(-values.at(place(-j - 1))));
    }
    return out;
}

// Both orders of one pair or of its scales: order one by spin, order two by k_alpha, each in the
// order of the packed layout. For RHF beta is that of alpha.
template <RealScalar R> struct FileMatrices {
    std::array<std::vector<R>, 2> one, functions; // the latter only for equal levels
    std::array<std::vector<R>, 3> two;

    // With `scales` the members of an entry of the scales, otherwise those of a pair.
    FileMatrices(const JsonValue& x, const std::vector<R>& values, bool scales) {
        const auto read = [&](const JsonValue& from, const char* key) -> std::vector<R> {
            const JsonValue* const list = from.find(key);
            return list == nullptr ? std::vector<R>{} : listed(*list, values);
        };
        const JsonValue& first = scales ? x : member(x, "order_one");
        const JsonValue& second = scales ? x : member(x, "order_two");
        one = {read(first, "alpha"), read(first, "beta")};
        two = {read(second, "beta_beta"), read(second, "alpha_beta"), read(second, "alpha_alpha")};
        if (scales)
            functions = {read(x, "alpha_functions"), read(x, "beta_functions")};
        else if (const JsonValue* const over = x.find("order_one_functions"))
            functions = {read(*over, "alpha"), read(*over, "beta")};
        if (first.find("beta") == nullptr) {
            one[1] = one[0];
            functions[1] = functions[0];
            two[0] = two[2];
        }
    }
};

// ---- exact products for D of ROHF -------------------------------------------------------------

// A sum of products of numbers of the files, exact with GMP and rounded once by the reader. Without
// it pairs of binary64, which suffice for binary32 alone.
class ExactSum {
  public:
#if defined(MAHOQC_ENABLE_MPFR)
    ExactSum() { mpq_init(sum_); }
    ~ExactSum() { mpq_clear(sum_); }
    ExactSum(const ExactSum&) = delete;
    ExactSum& operator=(const ExactSum&) = delete;
    void add(std::initializer_list<const std::string*> factors) {
        mpq_t term, next;
        mpq_inits(term, next, nullptr);
        mpq_set_si(term, 1, 1);
        for (const std::string* f : factors) {
            check(mpq_set_str(next, fraction(*f).c_str(), 10) == 0, "fixture: not a number");
            mpq_canonicalize(next);
            mpq_mul(term, term, next);
        }
        mpq_add(sum_, sum_, term);
        mpq_clears(term, next, nullptr);
    }
    template <RealScalar R> std::optional<R> rounded() const {
        std::vector<char> text(mpz_sizeinbase(mpq_numref(sum_), 10) +
                               mpz_sizeinbase(mpq_denref(sum_), 10) + 3);
        const std::string all = mpq_get_str(text.data(), 10, sum_);
        return number<R>(all.find('/') == std::string::npos ? all + "/1" : all);
    }

  private:
    static std::string fraction(const std::string& text) { // of a decimal without an exponent
        const std::size_t exponent = text.find('e');
        std::string digits = text.substr(0, exponent);
        long shift = exponent == std::string::npos ? 0 : -std::stol(text.substr(exponent + 1));
        if (const std::size_t point = digits.find('.'); point != std::string::npos) {
            shift += static_cast<long>(digits.size() - point - 1);
            digits.erase(point, 1);
        }
        if (shift < 0)
            digits += std::string(static_cast<std::size_t>(-shift), '0');
        return shift > 0 ? digits + "/1" + std::string(static_cast<std::size_t>(shift), '0')
                         : digits;
    }
    mpq_t sum_;
#else
    void add(std::initializer_list<const std::string*> factors) {
        Pair term(1);
        for (const std::string* f : factors)
            term = term * read(*f);
        sum_ += term;
    }
    template <RealScalar R> std::optional<R> rounded() const {
        if constexpr (std::same_as<R, Binary32>)
            return math::convert<Binary32>(sum_.rounded());
        else
            return std::nullopt;
    }

  private:
    using Pair = rt::Twofold<Binary64>;
    static Pair read(const std::string& text) {
        const std::size_t bar = text.find('/');
        if (bar == std::string::npos)
            return whole(text);
        return whole(text.substr(0, bar)) / whole(text.substr(bar + 1));
    }
    // Digits in groups that are exact.
    static Pair whole(const std::string& text) {
        const std::size_t exponent = text.find('e');
        const std::string digits = text.substr(0, exponent);
        long shift = exponent == std::string::npos ? 0 : std::stol(text.substr(exponent + 1));
        Pair x(0);
        bool fraction = false;
        for (const char c : digits) {
            if (c == '.')
                fraction = true;
            if (c < '0' || c > '9')
                continue;
            x = x * Pair(10) + Pair(c - '0');
            shift -= fraction ? 1 : 0;
        }
        for (; shift > 0; --shift)
            x = x * Pair(10);
        for (; shift < 0; ++shift)
            x = x / Pair(10);
        return digits.starts_with('-') ? -x : x;
    }
    Pair sum_;
#endif
};

// ---- a model ----------------------------------------------------------------------------------

struct Files {
    const JsonValue &matrices, &gradient, &closed, &open;
    const JsonValue& source(const JsonValue& m) const {
        return rt::named(member(m, "source").string_value() == "response.json" ? closed : open,
                         member(m, "name").string_value());
    }
    const JsonValue& amplitudes(const JsonValue& m) const {
        return member(m, "amplitudes").is_null()
                   ? rt::named(gradient, member(m, "name").string_value())
                   : m;
    }
};

// X = u / sqrt(s) for the modes that a model keeps.
template <RealScalar R> void add_frame(scf::Orthogonalization<R>& reduction) {
    const Index k = reduction.spectrum.size(), n = reduction.retained.columns();
    reduction.x = Matrix<R>(k, n);
    for (Index i = 0; i < n; ++i)
        for (Index m = 0; m < k; ++m)
            reduction.x(m, i) =
                reduction.retained(m, i) / math::sqrt(reduction.spectrum(k - n + i));
}

template <RealScalar R> struct MatrixCase {
    const JsonValue& json;
    rt::Model<R> model;
    SpinReference<R> reference;
    Mp2CheckEnergies<R> energies; // of the file; the correction too
    std::array<std::vector<R>, 2> values;
    scf::ScfProblem<R> problem;

    MatrixCase(const JsonValue& m, const JsonValue& source)
        : json(m), model(source), reference(scf_gradient::test::reference_of<R>(model)),
          problem(model.problem()) {
        add_frame(model.reduction);
        const JsonValue& e = member(source, "energies");
        const auto energy = [&](const char* key) -> R {
            const JsonValue* const x = e.find(key);
            return x == nullptr ? R(0) : number<R>(x->string_value());
        };
        energies.singles = energy("singles");
        energies.doubles = energy("doubles");
        energies.correction = energy("residual_correction");
        energies.total = number<R>(member(member(m, "unrelaxed"), "energy").string_value());
        file_values = rt::numbers<R>(member(m, "values"));
    }
    MatrixCase(const MatrixCase&) = delete;
    MatrixCase& operator=(const MatrixCase&) = delete;

    std::vector<R> file_values;
    const std::string& name() const { return model.name; }
    bool closed() const { return model.spin_summed; }
    bool common() const { return model.method == scf::Method::rohf; }
    const JsonValue& pair(Mp2Matrices kind) const {
        return member(json, kind == Mp2Matrices::relaxed ? "relaxed" : "unrelaxed");
    }
    FileMatrices<R> wanted(Mp2Matrices kind) const { return {pair(kind), file_values, false}; }
    Mp2DensityMatrices<R> matrices() const { return {reference, problem, model.reduction}; }

    // D(0) and D over C^sigma from the numbers of the file, each rounded once; for RHF the sums
    // over the spins. Empty if a product of ROHF cannot be formed in this build.
    std::vector<Matrix<R>> correction() const {
        std::vector<Matrix<R>> out;
        for (const auto& s : model.spins)
            out.push_back(s.correction.clone());
        return out;
    }
    std::optional<std::vector<Matrix<R>>> relaxed() const {
        std::vector<Matrix<R>> out = correction();
        const auto& spins = member(model.json, "spins").elements();
        const auto& z = member(member(model.json, "response"), "solution").elements();
        const Index n = model.n;
        for (std::size_t s = 0; s < out.size(); ++s)
            for (const JsonValue& x : member(spins[s], "core_multipliers").elements()) {
                const Index m = integer(x.elements().at(0)), i = integer(x.elements().at(1));
                out[s](m, i) = out[s](i, m) = number<R>(x.elements().at(2).string_value());
            }
        if (!common()) {
            std::size_t next = 0;
            for (std::size_t s = 0; s < out.size(); ++s)
                for (Index i = 0; i < model.spins[s].occupied; ++i)
                    for (Index a = model.spins[s].occupied; a < n; ++a)
                        out[s](a, i) = out[s](i, a) = number<R>(z.at(next++).string_value());
            check(next == z.size(), name() + ": number of multipliers");
            return out;
        }
        // The pairs in the order vc, vo, oc, the lower class outside: [r, p, alpha, beta].
        const Index c = model.common.closed, o = c + model.common.open;
        std::vector<std::array<Index, 4>> pairs;
        const auto kind = [&](Index p0, Index p1, Index r0, Index r1, Index alpha, Index beta) {
            for (Index p = p0; p < p1; ++p)
                for (Index r = r0; r < r1; ++r)
                    pairs.push_back({r, p, alpha, beta});
        };
        kind(0, c, o, n, 1, 1);
        kind(c, o, o, n, 1, 0);
        kind(0, c, c, o, 0, 1);
        check(pairs.size() == z.size(), name() + ": number of multipliers");
        for (std::size_t s = 0; s < 2; ++s) {
            const auto& u = member(spins[s], "rotation").elements(); // columns
            const auto turn = [&](Index p, Index q) -> const std::string& {
                return u.at(place(q)).elements().at(place(p)).string_value();
            };
            const auto& d0 = member(spins[s], "correction").elements();
            for (Index i = 0; i < model.spins[s].occupied; ++i)
                for (Index a = model.spins[s].occupied; a < n; ++a) {
                    ExactSum sum;
                    sum.add({&d0.at(place(lower_place(a, i))).string_value()});
                    for (std::size_t x = 0; x < pairs.size(); ++x)
                        if (pairs[x][2 + s] != 0)
                            sum.add({&turn(pairs[x][0], a), &z[x].string_value(),
                                     &turn(pairs[x][1], i)});
                    const std::optional<R> value = sum.rounded<R>();
                    if (!value)
                        return std::nullopt;
                    out[s](a, i) = out[s](i, a) = *value;
                }
        }
        return out;
    }
};

// Visits every stored element of a matrix of order two: k_alpha, place, p, q, r, s.
template <class Visit> void every_element(Index n, Visit&& visit) {
    for (const Index k_alpha : {0, 1, 2}) {
        Index next = 0;
        std::vector<std::array<Index, 2>> pairs;
        for (Index q = 0; q < n; ++q)
            for (Index p = 0; p < (k_alpha == 1 ? n : q); ++p)
                pairs.push_back({p, q});
        for (std::size_t j = 0; j < pairs.size(); ++j)
            for (std::size_t i = 0; i <= j; ++i)
                visit(k_alpha, next++, pairs[i][0], pairs[i][1], pairs[j][0], pairs[j][1]);
    }
}
inline constexpr std::array<std::array<std::size_t, 2>, 3> spins_of{{{1, 1}, {0, 1}, {0, 0}}};

// ---- scales for given matrices ----------------------------------------------------------------

// Magnitudes and errors in units of e, points 3 to 5 of the reading: every input has the error
// e |x|. Nothing of the module is used.
class GivenScales {
  public:
    struct Block {
        std::array<Index, 4> extents{};
        std::vector<Binary64> value, error;
        std::size_t at(Index i, Index a, Index j, Index b) const {
            return place(i + extents[0] * (a + extents[1] * (j + extents[2] * b)));
        }
    };

    // `d` for each set as the parts before return it, `t` over all or over the active holes.
    template <RealScalar R>
    GivenScales(const SpinReference<R>& ref, std::span<const Matrix<R>> d,
                const std::vector<AmplitudeBlock<R>>& t, KeptAmplitudes kept)
        : closed_(ref.spin_summed), n_(ref.spins.front().coefficients.columns()),
          round_(64 * static_cast<Binary64>(ref.spins.front().coefficients.rows())) {
        const bool common = ref.method == scf::Method::rohf;
        for (std::size_t s = 0; s < 2; ++s) {
            const auto& set = ref.spins[closed_ ? 0 : s];
            occupied_[s] = set.occupied;
            Table x = table<R>(d[closed_ ? 0 : s]);
            for (Real64& v : x.values)
                v /= closed_ ? 2 : 1;
            Table own = absolute(x);
            if (common) {
                const Table u = table<R>(set.rotation);
                multiply(u, absolute(u), x, own);
                multiply_transposed(x, own, u, absolute(u));
                for (Index q = 0; q < n_; ++q)
                    for (Index p = 0; p < q; ++p) {
                        x(p, q) = x(q, p);
                        own(p, q) = own(q, p);
                    }
            }
            d_[s] = std::move(x);
            d_error_[s] = std::move(own);
            c_[s] = table<R>(common ? ref.common.coefficients : set.coefficients);
        }
        for (std::size_t b = 0; b < t.size(); ++b) {
            const std::array<std::size_t, 2> spins{b == 1 ? 1U : 0U, b == 0 ? 0U : 1U};
            blocks_.push_back(padded(ref, t[b], kept, spins));
            if (common)
                for (const std::size_t axis : {0U, 2U, 1U, 3U}) {
                    const SpinOrbitals<R>& set = ref.spins[spins[axis / 2]];
                    const Index first = axis % 2 == 0 ? 0 : set.occupied,
                                size = axis % 2 == 0 ? set.occupied : n_ - set.occupied;
                    turn(blocks_.back(), axis,
                         table<R>(set.rotation.block(first, first, size, size)));
                }
        }
    }

    // gamma^sigma over the orbitals of the output and, triangle mu >= nu, over functions.
    Real64 one(std::size_t s, Index p, Index q) const {
        return d_error_[s](p, q) + (p == q && p < occupied_[s] ? 1 : 0) + math::abs(d_[s](p, q));
    }
    Table functions(std::size_t s) const {
        Table x(n_, n_), own(n_, n_);
        for (Index q = 0; q < n_; ++q)
            for (Index p = 0; p < n_; ++p) {
                x(p, q) = d_[s](p, q) + (p == q && p < occupied_[s] ? 1 : 0);
                own(p, q) = one(s, p, q);
            }
        multiply(c_[s], absolute(c_[s]), x, own);
        multiply_transposed(x, own, c_[s], absolute(c_[s]));
        return own;
    }
    // Error and sum of the magnitudes of the terms of MPG-EQ-016, of any element. With `other`
    // the terms of MPG-EQ-018 for |D| + |D(0)| in the place of D alone, as magnitudes.
    struct Element {
        Real64 error = 0, size = 0;
        Real64 scale() const { return error + 8 * size; }
    };
    Element two(std::size_t s, std::size_t t, Index p, Index q, Index r, Index u) const {
        Element x = correction_terms(s, t, p, q, r, u);
        const auto filled = [&](std::size_t spin, Index i) { return i < occupied_[spin]; };
        if (filled(s, p) && filled(t, q)) {
            x.size += p == r && q == u ? 1 : 0;
            x.size += s == t && p == u && q == r ? 1 : 0;
        }
        amplitude(x, s, t, p, q, r, u);
        amplitude(x, s, t, r, u, p, q);
        return x;
    }
    Element correction_terms(std::size_t s, std::size_t t, Index p, Index q, Index r,
                             Index u) const {
        Element x;
        const auto add = [&](std::size_t spin, Index i, Index j) {
            x.error += d_error_[spin](i, j);
            x.size += math::abs(d_[spin](i, j));
        };
        if (q == u && q < occupied_[t])
            add(s, p, r);
        if (p == r && p < occupied_[s])
            add(t, q, u);
        if (s == t && q == r && q < occupied_[s])
            add(s, p, u);
        if (s == t && p == u && p < occupied_[s])
            add(s, q, r);
        return x;
    }

  private:
    static Table absolute(Table t) {
        for (Real64& x : t.values)
            x = math::abs(x);
        return t;
    }
    // x, dx := a x with the rule of a product.
    void multiply(const Table& a, const Table& da, Table& x, Table& dx) const {
        Table y(a.rows, x.columns), dy(a.rows, x.columns);
        for (Index q = 0; q < y.columns; ++q)
            for (Index r = 0; r < a.columns; ++r)
                for (Index p = 0; p < y.rows; ++p) {
                    const Real64 left = math::abs(a(p, r)), right = math::abs(x(r, q));
                    y(p, q) += a(p, r) * x(r, q);
                    dy(p, q) += left * dx(r, q) + da(p, r) * right + round_ * left * right;
                }
        x = std::move(y);
        dx = std::move(dy);
    }
    // x, dx := x b^T
    void multiply_transposed(Table& x, Table& dx, const Table& b, const Table& db) const {
        Table y = x.transposed(), dy = dx.transposed();
        multiply(b, db, y, dy);
        x = y.transposed();
        dx = dy.transposed();
    }
    template <RealScalar R>
    static Block padded(const SpinReference<R>& ref, const AmplitudeBlock<R>& t,
                        KeptAmplitudes kept, const std::array<std::size_t, 2>& spins) {
        const SpinOrbitals<R>& s = ref.spins[std::min(spins[0], ref.spins.size() - 1)];
        const SpinOrbitals<R>& u = ref.spins[std::min(spins[1], ref.spins.size() - 1)];
        const auto [holes, a, holes2, b] = t.extents;
        Block out;
        out.extents = {s.occupied, a, u.occupied, b};
        out.value.resize(place(s.occupied * a * u.occupied * b));
        const bool all = kept == KeptAmplitudes::occupied;
        for (Index y = 0; y < b; ++y)
            for (Index j = 0; j < holes2; ++j)
                for (Index x = 0; x < a; ++x)
                    for (Index i = 0; i < holes; ++i)
                        out.value[out.at(all ? i : s.active[place(i)], x,
                                         all ? j : u.active[place(j)], y)] =
                            math::convert<Binary64>(t(i, x, j, y));
        for (const Real64 x : out.value)
            out.error.push_back(math::abs(x));
        return out;
    }
    void turn(Block& t, std::size_t axis, const Table& u) const {
        Index stride = 1;
        for (std::size_t x = 0; x < axis; ++x)
            stride *= t.extents[x];
        const Index size = t.extents[axis];
        for (Index at = 0; at < std::ssize(t.value); ++at) {
            if (at / stride % size != 0)
                continue;
            Table x(size, 1), dx(size, 1);
            for (Index i = 0; i < size; ++i) {
                x(i, 0) = t.value[place(at + i * stride)];
                dx(i, 0) = t.error[place(at + i * stride)];
            }
            multiply(u, absolute(u), x, dx);
            for (Index i = 0; i < size; ++i) {
                t.value[place(at + i * stride)] = x(i, 0);
                t.error[place(at + i * stride)] = dx(i, 0);
            }
        }
    }
    void amplitude(Element& x, std::size_t s, std::size_t t, Index p, Index q, Index r,
                   Index u) const {
        if (p >= occupied_[s] || q >= occupied_[t] || r < occupied_[s] || u < occupied_[t])
            return;
        const auto add = [&](const Block& b, Index i, Index a, Index j, Index c) {
            x.error += b.error[b.at(i, a, j, c)];
            x.size += math::abs(b.value[b.at(i, a, j, c)]);
        };
        const Index a = r - occupied_[s], b = u - occupied_[t];
        if (closed_) { // two amplitudes for equal spins
            add(blocks_[0], p, a, q, b);
            if (s == t)
                add(blocks_[0], p, b, q, a);
        } else if (s == t) {
            add(blocks_[s], p, a, q, b);
        } else if (s == 0) {
            add(blocks_[2], p, a, q, b);
        } else {
            add(blocks_[2], q, b, p, a);
        }
    }

    bool closed_;
    Index n_;
    Real64 round_;
    std::array<Index, 2> occupied_{};
    std::array<Table, 2> d_, d_error_, c_;
    std::vector<Block> blocks_;
};

// The relaxed matrix by the update of `before` against the direct filling with the same D and t:
// 16 e times the magnitudes of all terms of both ways. `from` and `to` are the scales with D(0)
// and with D.
template <RealScalar R>
void compare_update(Shares<R>& shares, const rdm::DensityMatrix<R>& before,
                    const rdm::DensityMatrix<R>& updated, const rdm::DensityMatrix<R>& direct,
                    const GivenScales& from, const GivenScales& to, const std::string& what) {
    every_element(before.orbitals(), [&](Index k, Index i, Index p, Index q, Index r, Index s) {
        const auto [a, b] = spins_of[place(k)];
        const R size = convert<R>(to.two(a, b, p, q, r, s).size +
                                  from.correction_terms(a, b, p, q, r, s).size +
                                  to.correction_terms(a, b, p, q, r, s).size) +
                       math::abs(before.block(k)(i));
        shares.at_most("update", R(updated.block(k)(i) - direct.block(k)(i)),
                       R(R(16) * scalar_traits<R>::epsilon() * size), what);
    });
}
template <RealScalar R> rdm::DensityMatrix<R> copy(const rdm::DensityMatrix<R>& from) {
    rdm::DensityMatrix<R> to(from.order(), from.orbitals(), from.electrons());
    for (Index i = 0; i < from.values().size(); ++i)
        to.values()(i) = from.values()(i);
    return to;
}

} // namespace mahoqc::posthf::test

#endif
