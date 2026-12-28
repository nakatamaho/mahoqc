#ifndef MAHOQC_RESPONSE_GRADIENT_TESTS_MODEL_HPP
#define MAHOQC_RESPONSE_GRADIENT_TESTS_MODEL_HPP

// The models of tests/data/response.json and rohf-response.json, whose formats are documented in
// tools/reference/mp2_gradient_response.py and mp2_gradient_rohf.py, as owners of the views of the
// module.

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/io/json.hpp"
#include "mahoqc/response_gradient/response_gradient.hpp"
#include "rational.hpp"

#include <algorithm>
#include <array>
#include <stdexcept>
#include <string>

namespace mahoqc::response_gradient::test {
using io::JsonValue;
using linalg::Matrix;
using linalg::Vector;

inline void check(bool ok, const std::string& what) {
    if (!ok)
        throw std::runtime_error(what);
}
inline std::size_t at(Index i) { return static_cast<std::size_t>(i); }

// A decimal or a fraction of long integers, rounded once.
template <RealScalar R> R number(const std::string& text) {
    return parse_decimal<R>(text.find('/') != std::string::npos ? decimal_of_fraction(text) : text);
}
inline const JsonValue& member(const JsonValue& object, std::string_view key) {
    const JsonValue* const value = object.find(key);
    check(value != nullptr, "fixture: no member " + std::string(key));
    return *value;
}
inline const JsonValue& named(const JsonValue& file, std::string_view name) {
    for (const auto& m : member(file, "models").elements())
        if (member(m, "name").string_value() == name)
            return m;
    throw std::runtime_error("no model " + std::string(name));
}
inline Index integer(const JsonValue& value) { return std::stoll(value.number_text()); }
inline std::vector<Index> integers(const JsonValue& value) {
    std::vector<Index> out;
    for (const auto& x : value.elements())
        out.push_back(integer(x));
    return out;
}
template <RealScalar R> std::vector<R> numbers(const JsonValue& value) {
    std::vector<R> out;
    for (const auto& x : value.elements())
        out.push_back(number<R>(x.string_value()));
    return out;
}
template <RealScalar R> Vector<R> vector(const std::vector<R>& from) {
    Vector<R> out(std::ssize(from));
    for (Index i = 0; i < out.size(); ++i)
        out(i) = from[at(i)];
    return out;
}
// A list of columns.
template <RealScalar R> Matrix<R> columns(const JsonValue& value, Index rows) {
    Matrix<R> out(rows, std::ssize(value.elements()));
    for (Index q = 0; q < out.columns(); ++q) {
        const std::vector<R> column = numbers<R>(value.elements()[at(q)]);
        check(std::ssize(column) == rows, "fixture: length of a column");
        for (Index p = 0; p < rows; ++p)
            out(p, q) = column[at(p)];
    }
    return out;
}
// a_00, a_10, a_11, ... of a symmetric matrix; without the diagonal of an antisymmetric one.
template <RealScalar R> Matrix<R> triangle(const JsonValue& value, Index n, int sign = 1) {
    const std::vector<R> list = numbers<R>(value);
    check(std::ssize(list) == (sign > 0 ? n * (n + 1) : n * (n - 1)) / 2,
          "fixture: length of a triangle");
    Matrix<R> out(n, n);
    std::size_t next = 0;
    for (Index p = 0; p < n; ++p)
        for (Index q = 0; q < (sign > 0 ? p + 1 : p); ++q) {
            out(p, q) = list[next++];
            if (p != q)
                out(q, p) = sign > 0 ? out(p, q) : R(-out(p, q));
        }
    return out;
}

// Owned matrices of one spin and the densities that belong to it.
template <RealScalar R> struct SpinData {
    Matrix<R> c, fock, density, fock_ao, correction, theta;
    Matrix<R> rotation; // ROHF only
    Vector<R> levels;
    Index occupied = 0;
    std::vector<Index> frozen, active;
    std::vector<scf::OrbitalLabel> labels;

    ResponseSpin<R> view() const {
        ResponseSpin<R> v;
        v.coefficients = c;
        v.energies = levels;
        v.fock = fock;
        v.density = density;
        v.fock_ao = fock_ao;
        v.occupied = occupied;
        v.frozen = frozen;
        v.active = active;
        v.labels = labels;
        v.rotation = rotation;
        return v;
    }
};

// The common orbitals of ROHF, empty for the others.
template <RealScalar R> struct CommonData {
    Matrix<R> c;
    std::vector<scf::OrbitalLabel> labels;
    Index closed = 0, open = 0, virtuals = 0;
};

// Everything that a call of the module needs. Change what a test wants to be different.
template <RealScalar R> struct Input {
    scf::Method method = scf::Method::rhf;
    Index k = 0, n = 0, n_alpha = 0, n_beta = 0;
    Matrix<R> overlap, one_electron, zero;
    std::vector<R> eri;
    scf::Orthogonalization<R> reduction;
    std::vector<SpinData<R>> spins;
    CommonData<R> common;
    bool spin_summed = true;
    // The gates of the reference of MP2: 8 e^(1/2) L, and the default of the SCF.
    R gap = R(8) * math::sqrt(scalar_traits<R>::epsilon());
    R orbital_gradient = scf::default_options<R>().orbital_gradient;
    ResponseOptions<R> options = default_response_options<R>();

    scf::ScfProblem<R> problem() const {
        return {overlap, one_electron, zero, eri, {k, k, k, k}, n_alpha, n_beta, R(0)};
    }
    ResponseOrbitals<R> orbitals() const {
        ResponseOrbitals<R> out;
        out.method = method;
        for (const auto& s : spins)
            out.spins.push_back(s.view());
        out.common = {common.c, common.labels, common.closed, common.open, common.virtuals};
        out.gap = gap;
        out.orbital_gradient = orbital_gradient;
        return out;
    }
    CorrelationDensities<R> densities() const {
        CorrelationDensities<R> out;
        out.spin_summed = spin_summed;
        for (const auto& s : spins)
            out.sets.push_back({s.correction, s.theta});
        return out;
    }
    RelaxedDensities<R> run() const {
        return relaxed_densities<R>(orbitals(), densities(), problem(), reduction, nullptr,
                                    options);
    }
};

template <RealScalar R> struct Model : Input<R> {
    std::string name;
    bool stationary, exact;
    R condition;
    const JsonValue& json;

    explicit Model(const JsonValue& m)
        : name(member(m, "name").string_value()),
          stationary(member(m, "stationary").boolean_value()),
          exact(member(m, "exact").boolean_value()), json(m) {
        const std::string method = member(m, "reference").string_value();
        const bool closed = method == "rhf", common = method == "rohf";
        this->method = closed ? scf::Method::rhf : common ? scf::Method::rohf : scf::Method::uhf;
        this->spin_summed = closed;
        const Index k = this->k = integer(member(m, "functions"));
        const Index n = this->n = integer(member(m, "orbital_count"));
        const auto symmetric = [&](const char* key) {
            Matrix<R> to(k, k);
            for (const auto& x : member(m, key).elements()) {
                const Index p = integer(x.elements().at(0)), q = integer(x.elements().at(1));
                to(p, q) = to(q, p) = number<R>(x.elements().at(2).string_value());
            }
            return to;
        };
        this->overlap = symmetric("overlap");
        this->one_electron = symmetric("one_electron");
        this->zero = Matrix<R>(k, k);
        this->eri.resize(at(k * k * k * k));
        for (const auto& x : member(m, "repulsion").elements()) {
            std::array<Index, 4> i{};
            for (std::size_t slot = 0; slot < 4; ++slot)
                i[slot] = integer(x.elements().at(slot));
            const R value = number<R>(x.elements().at(4).string_value());
            for (int turn = 0; turn < 8; ++turn) {
                const std::size_t first = turn & 1 ? 1 : 0, second = turn & 2 ? 3 : 2;
                std::array<Index, 4> j{i[first], i[1 - first], i[second], i[5 - second]};
                if (turn & 4)
                    j = {j[2], j[3], j[0], j[1]};
                this->eri[at(j[0] + k * (j[1] + k * (j[2] + k * j[3])))] = value;
            }
        }
        // The spectrum in ascending order: the dropped modes, then the kept ones, each with its
        // vector. The file has the modes of a group in any order.
        this->reduction.spectrum = Vector<R>(k);
        Index next = 0;
        for (const char* group : {"dropped", "kept"}) {
            const JsonValue& modes = member(member(m, "overlap_modes"), group);
            const std::vector<R> values = numbers<R>(member(modes, "values"));
            const Matrix<R> vectors = columns<R>(member(modes, "vectors"), k);
            std::vector<Index> order;
            for (Index i = 0; i < std::ssize(values); ++i)
                order.push_back(i);
            std::ranges::stable_sort(order, {}, [&](Index i) { return values[at(i)]; });
            Matrix<R> sorted(k, vectors.columns());
            for (Index i = 0; i < sorted.columns(); ++i) {
                this->reduction.spectrum(next++) = values[at(order[at(i)])];
                for (Index p = 0; p < k; ++p)
                    sorted(p, i) = vectors(p, order[at(i)]);
            }
            (std::string_view(group) == "dropped" ? this->reduction.dropped
                                                  : this->reduction.retained) = std::move(sorted);
        }
        condition = this->reduction.spectrum(k - 1) / this->reduction.spectrum(k - n);
        R level(1);
        for (const auto& spin : member(m, "spins").elements()) {
            SpinData<R> s;
            s.c = columns<R>(member(spin, "orbitals"), k);
            s.levels = vector(numbers<R>(member(spin, "levels")));
            s.occupied = integer(member(spin, "occupied"));
            s.frozen = integers(member(spin, "frozen"));
            for (Index i = 0; i < s.occupied; ++i)
                if (!std::ranges::binary_search(s.frozen, i))
                    s.active.push_back(i);
            s.fock = Matrix<R>(n, n);
            for (Index p = 0; p < n; ++p) {
                s.fock(p, p) = s.levels(p);
                level = math::max(level, R(math::abs(s.levels(p))));
            }
            const auto& coupling = member(spin, "coupling").elements();
            for (Index i = 0; i < s.occupied; ++i) {
                const std::vector<R> row = numbers<R>(coupling[at(i)]);
                for (Index a = s.occupied; a < n; ++a)
                    s.fock(i, a) = s.fock(a, i) = row[at(a - s.occupied)];
            }
            s.density = triangle<R>(member(spin, "density"), k);
            s.fock_ao = triangle<R>(member(spin, "fock"), k);
            s.correction = triangle<R>(member(spin, "correction"), n);
            s.theta = columns<R>(member(spin, "theta"), k);
            if (common)
                s.rotation = columns<R>(member(spin, "rotation"), n);
            this->spins.push_back(std::move(s));
        }
        this->gap *= level;
        this->n_alpha = this->spins.front().occupied;
        this->n_beta = this->spins.back().occupied;
        if (common) {
            const std::vector<Index> classes = integers(member(m, "classes"));
            this->common = {columns<R>(member(m, "common_orbitals"), k),
                            {},
                            classes.at(0),
                            classes.at(1),
                            classes.at(2)};
        }
    }
};

} // namespace mahoqc::response_gradient::test

#endif
