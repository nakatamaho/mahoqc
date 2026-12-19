#ifndef MAHOQC_CI_TESTS_CASES_HPP
#define MAHOQC_CI_TESTS_CASES_HPP

// The small determinant spaces shared by the typed checks of test_spaces.cpp
// and by the dump that tools/reference/ci-oracle.py checks independently
// (docs/verification/ci.md, "Independent determinant verifier").

#include "mahoqc/ci/space.hpp"

#include <string>
#include <vector>

namespace mahoqc::ci::testing {

struct Case {
    std::string name;
    ActiveOrbitals orbitals;
    Index alpha_electrons;
    Index beta_electrons;
    Model model;
    Index twice_spin;
    LabelCode target;
};

inline ActiveOrbitals orbitals_of(std::vector<OrbitalClass> classes, std::vector<LabelCode> labels,
                                  std::vector<LabelCode> order) {
    return ActiveOrbitals{std::move(classes), std::move(labels), std::move(order)};
}

// Every model, RHF and ROHF classes with one to three open orbitals, spins
// below, at and above the reference spin, positive, zero and negative
// projections, a nontrivial label catalogue order and symmetry off.
inline std::vector<Case> cases() {
    using enum OrbitalClass;
    const auto c = closed;
    const auto o = open;
    const auto v = virtual_orbital;
    const auto a = active;
    // A C2v-like catalogue of four codes in the order A, B, A', B'.
    const std::vector<LabelCode> c2v{0, 2, 1, 3};
    // A D2h-like catalogue of eight codes in a nonmonotonic order.
    const std::vector<LabelCode> d2h{0, 3, 5, 6, 1, 2, 4, 7};
    const std::vector<LabelCode> off{0};
    std::vector<Case> list;
    // Full CI and CASCI.
    list.push_back({"fci-doublet-c2v", orbitals_of({a, a, a, a, a}, {0, 1, 2, 0, 3}, c2v), 3, 2, Model::fci, 1, 1});
    list.push_back(
        {"fci-doublet-negative-c2v", orbitals_of({a, a, a, a, a}, {0, 1, 2, 0, 3}, c2v), 2, 3, Model::fci, 1, 2});
    list.push_back(
        {"fci-quartet-negative-c2v", orbitals_of({a, a, a, a, a}, {0, 1, 2, 0, 3}, c2v), 2, 3, Model::fci, 3, 0});
    list.push_back({"fci-singlet-off", orbitals_of({a, a, a, a}, {0, 0, 0, 0}, off), 2, 2, Model::fci, 0, 0});
    list.push_back({"fci-quintet-off", orbitals_of({a, a, a, a}, {0, 0, 0, 0}, off), 2, 2, Model::fci, 4, 0});
    list.push_back({"casci-doublet-d2h", orbitals_of({a, a, a, a}, {0, 5, 3, 6}, d2h), 2, 1, Model::casci, 1, 6});
    list.push_back({"fci-one-electron", orbitals_of({a, a, a}, {0, 1, 1}, c2v), 1, 0, Model::fci, 1, 1});
    list.push_back({"fci-empty", orbitals_of({a, a}, {0, 1}, c2v), 0, 0, Model::fci, 0, 0});
    list.push_back({"fci-singlet-six-c2v", orbitals_of({a, a, a, a, a, a}, {0, 1, 2, 3, 0, 1}, c2v), 3, 3,
                    Model::fci, 0, 0});
    // RHF CIS and CISD.
    const auto rhf = orbitals_of({c, c, v, v, v}, {0, 5, 0, 3, 6}, d2h);
    list.push_back({"rhf-cis-singlet", rhf, 2, 2, Model::cis, 0, 5});
    list.push_back({"rhf-cis-triplet-zero", rhf, 2, 2, Model::cis, 2, 3});
    list.push_back({"rhf-cis-triplet-one", rhf, 3, 1, Model::cis, 2, 3});
    list.push_back({"rhf-cisd-singlet", rhf, 2, 2, Model::cisd, 0, 0});
    list.push_back({"rhf-cisd-triplet-one", rhf, 3, 1, Model::cisd, 2, 6});
    // ROHF with one open orbital.
    const auto rohf1 = orbitals_of({c, c, o, v, v}, {0, 1, 2, 3, 1}, c2v);
    list.push_back({"rohf1-cis-doublet", rohf1, 3, 2, Model::cis, 1, 2});
    list.push_back({"rohf1-cis-doublet-negative", rohf1, 2, 3, Model::cis, 1, 2});
    list.push_back({"rohf1-cis-quartet", rohf1, 3, 2, Model::cis, 3, 1});
    list.push_back({"rohf1-cisd-doublet", rohf1, 3, 2, Model::cisd, 1, 0});
    // ROHF with two open orbitals (triplet reference).
    const auto rohf2 = orbitals_of({c, o, o, v, v}, {0, 0, 0, 0, 0}, off);
    list.push_back({"rohf2-cis-triplet", rohf2, 3, 1, Model::cis, 2, 0});
    list.push_back({"rohf2-cis-singlet", rohf2, 2, 2, Model::cis, 0, 0});
    list.push_back({"rohf2-cis-triplet-zero", rohf2, 2, 2, Model::cis, 2, 0});
    list.push_back({"rohf2-cisd-triplet", orbitals_of({c, o, o, v, v}, {1, 0, 2, 3, 1}, c2v), 3, 1, Model::cisd, 2,
                    0});
    list.push_back({"rohf2-cisd-singlet", orbitals_of({c, o, o, v, v, v}, {0, 1, 2, 3, 1, 0}, c2v), 2, 2,
                    Model::cisd, 0, 0});
    // ROHF with three open orbitals (quartet reference).
    const auto rohf3 = orbitals_of({c, o, o, o, v, v}, {0, 0, 0, 0, 0, 0}, off);
    list.push_back({"rohf3-cis-quartet", rohf3, 4, 1, Model::cis, 3, 0});
    list.push_back({"rohf3-cis-doublet", orbitals_of({c, o, o, o, v, v}, {0, 1, 2, 3, 1, 0}, c2v), 3, 2, Model::cis,
                    1, 3});
    return list;
}

} // namespace mahoqc::ci::testing

#endif
