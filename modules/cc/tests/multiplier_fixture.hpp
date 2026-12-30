#ifndef MAHOQC_CC_TESTS_MULTIPLIER_FIXTURE_HPP
#define MAHOQC_CC_TESTS_MULTIPLIER_FIXTURE_HPP

// The cases of tests/data/cc-gradient-fixture.txt that belong to the multipliers and the
// CCSD densities. The format is described in tools/reference/cc-gradient-oracle.py.

#include "closed_model.hpp"

#include "mahoqc/core/decimal.hpp"

#include <fstream>
#include <map>
#include <set>
#include <sstream>

namespace mahoqc::cc::test {

struct GradientCase {
    std::string name;
    bool closed_shell = false;
    Index functions = 0;
    std::array<Case::Space, 2> spaces;
    // "KIND LABELS", as `lambda2 ccsd alpha beta`, to elements by their indices.
    using Elements = std::map<std::vector<Index>, std::string>;
    std::map<std::string, Elements> records;

    const Elements& elements(const std::string& key) const {
        static const Elements none;
        const auto found = records.find(key);
        return found == records.end() ? none : found->second;
    }
};

inline std::vector<GradientCase> read_gradient_fixture(const std::string& path) {
    static const std::set<std::string> known{
        "seed",    "note",      "h",         "eri",        "orbital",        "fock",
        "energy",  "t1",        "t2",        "source1",    "source2",        "lambda1",
        "lambda2", "theta",     "matrix1",   "matrix2",    "closed-source1", "closed-source2",
        "space",   "functions", "reference", "correction", "connected"};
    std::ifstream file(path);
    check(file.good(), "gradient fixture: cannot read " + path);
    std::vector<GradientCase> cases;
    std::string line;
    Index count = 0;
    while (std::getline(file, line)) {
        std::istringstream words(line);
        std::vector<std::string> w;
        for (std::string word; words >> word;) {
            w.push_back(word);
        }
        if (w.empty() || w[0].starts_with('#')) {
            continue;
        }
        if (w[0] == "case") {
            check(count == 0 && w.size() == 3, "gradient fixture: case");
            cases.push_back({w[1], w[2] == "rhf", 0, {}, {}});
            count = 1;
            continue;
        }
        check(count > 0, "gradient fixture: a record outside a case");
        GradientCase& c = cases.back();
        if (w[0] == "end") {
            check(w.size() == 3 && w[1] == c.name && w[2] == std::to_string(count),
                  "gradient fixture: end of " + c.name);
            count = 0;
            continue;
        }
        ++count;
        check(known.contains(w[0]), "gradient fixture: unknown record " + w[0]);
        if (w[0] == "seed" || w[0] == "note") {
            continue;
        }
        if (w[0] == "functions") {
            c.functions = std::stoll(w.at(1));
        } else if (w[0] == "space") {
            c.spaces[w.at(1) == "beta"] = {std::stoll(w.at(2)), std::stoll(w.at(3)),
                                           std::stoll(w.at(4))};
        } else {
            std::string key = w[0];
            std::vector<Index> indices;
            for (std::size_t i = 1; i + 1 < w.size(); ++i) {
                if (w[i].find_first_not_of("0123456789") == std::string::npos) {
                    indices.push_back(std::stoll(w[i]));
                } else {
                    key += ' ' + w[i];
                }
            }
            check(c.records[key].emplace(indices, w.back()).second, "gradient fixture: twice");
        }
    }
    check(count == 0 && cases.size() == 4, "gradient fixture: cases");
    return cases;
}

inline std::string name_of(std::size_t spin) { return spin == 0 ? "alpha" : "beta"; }

// The records KIND1 and KIND2 as amplitudes in spin blocks; in an rhf case beta is alpha.
template <RealScalar R>
Amplitudes<R> amplitudes_of(const GradientCase& c, const std::string& singles,
                            const std::string& doubles) {
    Amplitudes<R> t(c.spaces[0].active(), c.spaces[1].active());
    for (std::size_t s = 0; s < 2; ++s) {
        const Index core = c.spaces[s].frozen, o = c.spaces[s].occupied;
        const std::string from = name_of(c.closed_shell ? 0 : s);
        for (const auto& [k, x] : c.elements(singles + ' ' + from)) {
            t.singles(spin_of(Index(s)))(k[1] - o, k[0] - core) = parse_decimal<R>(x);
        }
        auto& d = t.doubles(spin_of(Index(s)), spin_of(Index(s)));
        for (const auto& [k, text] : c.elements(doubles + ' ' + from + ' ' + from)) {
            const Index i = k[0] - core, j = k[1] - core, a = k[2] - o, b = k[3] - o;
            const R x = parse_decimal<R>(text);
            d(a, b, i, j) = d(b, a, j, i) = x;
            d(b, a, i, j) = d(a, b, j, i) = -x;
        }
    }
    const auto &a = c.spaces[0], &b = c.spaces[1];
    for (const auto& [k, x] : c.elements(doubles + " alpha beta")) {
        t.doubles(alpha, beta)(k[2] - a.occupied, k[3] - b.occupied, k[0] - a.frozen,
                               k[1] - b.frozen) = parse_decimal<R>(x);
    }
    return t;
}

template <RealScalar R> Problem<R> problem_of(const GradientCase& c) {
    const Index n = c.functions;
    Problem<R> p{linalg::Matrix<R>(n, n),
                 linalg::Tensor4<R>(n, n, n, n),
                 {{linalg::Matrix<R>(n, c.spaces[0].n), linalg::Matrix<R>(n, c.spaces[1].n)},
                  {c.spaces[0].occupied, c.spaces[1].occupied},
                  {c.spaces[0].frozen, c.spaces[1].frozen}},
                 amplitudes_of<R>(c, "t1", "t2"),
                 R(0)};
    for (const auto& [k, x] : c.elements("h")) {
        p.h(k[0], k[1]) = p.h(k[1], k[0]) = parse_decimal<R>(x);
    }
    for (const auto& [k, text] : c.elements("eri")) {
        const R x = parse_decimal<R>(text);
        for (const auto& [a, b, d, e] :
             {std::array{k[0], k[1], k[2], k[3]}, std::array{k[2], k[3], k[0], k[1]}}) {
            p.w(a, b, d, e) = p.w(b, a, d, e) = p.w(a, b, e, d) = p.w(b, a, e, d) = x;
        }
    }
    for (std::size_t s = 0; s < 2; ++s) {
        for (const auto& [k, x] : c.elements("orbital " + name_of(c.closed_shell ? 0 : s))) {
            p.orbitals.c[s](k[0], k[1]) = parse_decimal<R>(x);
        }
    }
    return p;
}

} // namespace mahoqc::cc::test

#endif
