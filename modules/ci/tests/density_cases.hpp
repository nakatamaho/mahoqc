#ifndef MAHOQC_CI_TESTS_DENSITY_CASES_HPP
#define MAHOQC_CI_TESTS_DENSITY_CASES_HPP

// The spaces and the integer states of the exact tests of ci/density.hpp.

#include "cases.hpp"

#include "mahoqc/core/math.hpp"
#include "mahoqc/linalg/vector.hpp"

#include <cstdint>
#include <random>
#include <string>
#include <vector>

namespace mahoqc::ci::testing {

// The cases of M7 with every projection |M_S| <= S, and what the M7 list lacks:
// one spin exhausted with a full other one, a filled space, fewer spin orbitals
// than operators, a complete CISD space and one with a single missing level.
inline std::vector<Case> density_cases() {
    std::vector<Case> result;
    auto base = cases();
    const auto a = OrbitalClass::active;
    base.push_back(
        {"fci-one-spin", orbitals_of({a, a, a}, {0, 1, 2}, {0, 1, 2, 3}), 3, 0, Model::fci, 3, 3});
    base.push_back({"fci-filled", orbitals_of({a, a}, {0, 1}, {0, 1}), 2, 2, Model::fci, 0, 0});
    base.push_back({"casci-pair", orbitals_of({a, a}, {0, 1}, {0, 1}), 1, 1, Model::casci, 2, 1});
    base.push_back({"fci-one-orbital", orbitals_of({a}, {0}, {0}), 1, 1, Model::fci, 0, 0});
    const auto c = OrbitalClass::closed, v = OrbitalClass::virtual_orbital;
    base.push_back(
        {"cisd-two-electrons", orbitals_of({c, v, v}, {0, 1, 0}, {0, 1}), 1, 1, Model::cisd, 0, 0});
    base.push_back({"cisd-four-electrons", orbitals_of({c, c, v, v}, {0, 0, 0, 0}, {0}), 2, 2,
                    Model::cisd, 0, 0});
    for (const Case& item : base) {
        const Index n = std::ssize(item.orbitals.classes);
        const Index electrons = item.alpha_electrons + item.beta_electrons;
        for (Index m = item.twice_spin; m >= -item.twice_spin; m -= 2) {
            Case next = item;
            next.alpha_electrons = (electrons + m) / 2;
            next.beta_electrons = (electrons - m) / 2;
            if (next.alpha_electrons > n || next.beta_electrons > n || next.beta_electrons < 0 ||
                next.alpha_electrons < 0) {
                continue;
            }
            next.name += ":" + std::to_string(m);
            result.push_back(next);
        }
    }
    return result;
}

struct Space {
    StringSpace alpha, beta;
    CiSpace value;
    explicit Space(const Case& item)
        : alpha(item.orbitals, item.alpha_electrons), beta(item.orbitals, item.beta_electrons),
          value(alpha, beta, item.model, item.twice_spin, item.target) {}
    Space(const Space&) = delete;
    Space& operator=(const Space&) = delete;
};

// Coefficients from -2, -1, 1 and 2 for both parts.
inline std::vector<Index> integers(Index count, std::uint64_t seed) {
    std::mt19937_64 engine(seed);
    std::vector<Index> result;
    for (Index i = 0; i < count; ++i) {
        const auto bits = engine() >> 20;
        result.push_back(((bits & 1) != 0 ? 1 : 2) * ((bits & 2) != 0 ? 1 : -1));
    }
    return result;
}

template <typename Scalar> linalg::Vector<Scalar> convert(const std::vector<Index>& values) {
    linalg::Vector<Scalar> result(std::ssize(values));
    for (Index i = 0; i < result.size(); ++i) {
        result(i) = math::from_integer<Scalar>(values[static_cast<std::size_t>(i)]);
    }
    return result;
}

} // namespace mahoqc::ci::testing

#endif
