#ifndef MAHOQC_RESPONSE_GRADIENT_TESTS_FIXTURE_SCALES_HPP
#define MAHOQC_RESPONSE_GRADIENT_TESTS_FIXTURE_SCALES_HPP

// The scales of the budgets in response.json and rohf-response.json, and their comparison with
// those that response_budget.hpp forms.

#include "model.hpp"
#include "response_budget.hpp"

namespace mahoqc::response_gradient::test {

inline Table lower(const JsonValue& list, Index n, bool diagonal) {
    const std::vector<Binary64> values = numbers<Binary64>(list);
    Table t(n, n);
    std::size_t next = 0;
    for (Index p = 0; p < n; ++p)
        for (Index q = 0; q < (diagonal ? p + 1 : p); ++q)
            t(p, q) = t(q, p) = values.at(next++);
    check(next == values.size(), "fixture: length of a scale");
    return t;
}
inline Table full(const JsonValue& list, Index rows) {
    const Matrix<Binary64> m = columns<Binary64>(list, rows);
    return table<Binary64>(m);
}

inline ScaleSet read_scales(const JsonValue& x, Index k, Index n, bool data) {
    ScaleSet s;
    if (data) {
        s.core_multipliers = numbers<Binary64>(member(x, "core_multipliers"));
        s.right_hand_side = numbers<Binary64>(member(x, "right_hand_side"));
        s.matrix_norm = number<Binary64>(member(x, "matrix_norm").string_value());
    }
    for (const auto& one : member(x, "relaxed").elements())
        s.relaxed.push_back(lower(one, k, true));
    const auto triangles = [&](const char* key, std::vector<Table>& to, bool diagonal) {
        for (const auto& one : member(x, key).elements())
            to.push_back(lower(one, n, diagonal));
    };
    if (x.find("projected") != nullptr) { // the data of ROHF, one asymmetry for both spins
        s.conditions = numbers<Binary64>(member(x, "conditions"));
        triangles("projected", s.projected, true);
        triangles("spaces", s.spaces, false);
        s.asymmetry.push_back(lower(member(x, "asymmetry"), n, false));
    } else if (x.find("asymmetry") != nullptr) {
        triangles("asymmetry", s.asymmetry, false);
    }
    s.energy_weighted = lower(member(x, "energy_weighted"), k, true);
    s.energy_weighted_correlation = lower(member(x, "energy_weighted_correlation"), k, true);
    s.truncation = full(member(x, "truncation"), k);
    s.truncation_correlation = full(member(x, "truncation_correlation"), k);
    s.correction = number<Binary64>(member(x, "residual_correction").string_value());
    return s;
}

// One set of numbers is six digits long; both programs round in binary64.
class SixDigits {
  public:
    explicit SixDigits(std::string where) : where_(std::move(where)) {}
    void number(Real64 own, Real64 file, Real64 largest) {
        ++count_;
        check(math::abs(own - file) <= relative_ * math::abs(file) + share_ * largest + tiny_,
              where_ + ": a scale " + format_decimal(own) + " in place of " + format_decimal(file));
    }
    void list(const std::vector<Binary64>& own, const std::vector<Binary64>& file) {
        check(own.size() == file.size(), where_ + ": length of a scale");
        Real64 largest = 0;
        for (const Real64 x : file)
            largest = std::max(largest, x);
        for (std::size_t i = 0; i < own.size(); ++i)
            number(own[i], file[i], largest);
    }
    void lower(const Table& own, const Table& file, bool diagonal) {
        std::vector<Binary64> a, b;
        for (Index p = 0; p < own.rows; ++p)
            for (Index q = 0; q < (diagonal ? p + 1 : p); ++q) {
                a.push_back(own(p, q));
                b.push_back(file(p, q));
            }
        list(a, b);
    }
    // `cancelled` is the size of the terms of which the correction of ROHF is made: g is an exact
    // zero in the file at a stationary determinant, and a sum of terms that cancel here.
    void sets(const ScaleSet& own, const ScaleSet& file, bool data, Real64 cancelled = 0) {
        const std::string where = where_;
        const auto name = [&](const char* list) { where_ = where + ", " + list; };
        if (data) {
            name("core_multipliers");
            list(own.core_multipliers, file.core_multipliers);
            name("right_hand_side");
            list(own.right_hand_side, file.right_hand_side);
            name("matrix_norm");
            number(own.matrix_norm, file.matrix_norm, 0);
            name("conditions");
            list(own.conditions, file.conditions);
        }
        const auto tables = [&](const char* key, const std::vector<Table>& a,
                                const std::vector<Table>& b, bool diagonal) {
            name(key);
            check(a.size() == b.size(), where_ + ": sets of a scale");
            for (std::size_t s = 0; s < a.size(); ++s)
                lower(a[s], b[s], diagonal);
        };
        tables("relaxed", own.relaxed, file.relaxed, true);
        tables("asymmetry", own.asymmetry, file.asymmetry, false);
        tables("projected", own.projected, file.projected, true);
        tables("spaces", own.spaces, file.spaces, false);
        name("energy_weighted");
        lower(own.energy_weighted, file.energy_weighted, true);
        lower(own.energy_weighted_correlation, file.energy_weighted_correlation, true);
        name("truncation");
        list(own.truncation.values, file.truncation.values);
        list(own.truncation_correlation.values, file.truncation_correlation.values);
        name("residual_correction");
        number(own.correction, file.correction, cancelled);
        where_ = where;
    }
    int count() const { return count_; }

  private:
    std::string where_;
    int count_ = 0;
    Real64 relative_ = parse_decimal<Binary64>("6e-6"), share_ = parse_decimal<Binary64>("1e-9"),
           tiny_ = parse_decimal<Binary64>("1e-30");
};

} // namespace mahoqc::response_gradient::test

#endif
