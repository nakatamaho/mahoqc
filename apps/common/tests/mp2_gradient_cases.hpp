#ifndef MAHOQC_APPS_COMMON_TESTS_MP2_GRADIENT_CASES_HPP
#define MAHOQC_APPS_COMMON_TESTS_MP2_GRADIENT_CASES_HPP

// The molecules of the table of docs/verification/mp2-gradients.md, "Energy differences", for the
// test of the slopes and for the calibration.

#include "gradient_molecule.hpp"

#include <stdexcept>

namespace mahoqc::app::test {
using scf_gradient::test::Recipe;

struct TableCase {
    Recipe recipe;
    std::vector<Index> cores;
    std::vector<std::pair<std::size_t, std::size_t>> components{}; // empty: all of them
};

// `data`: the directory of the basis sets.
inline std::vector<TableCase> table_cases(const std::string& data) {
    using enum scf::Method;
    using Atoms = std::vector<std::string>;
    using Places = std::vector<std::array<std::string, 3>>;
    const auto library = [&](const char* name, const char* basis, const Atoms& elements,
                             const Places& places, scf::Method method, Index open,
                             basis::FunctionKind kind = basis::FunctionKind::spherical) {
        Recipe r{name, elements, places, {}, method, 0, open, kind};
        r.basis = basis;
        r.data = data;
        return r;
    };
    const auto truncated = [](const char* name, scf::Method method) {
        Recipe r = scf_gradient::test::hydrogens(method);
        r.name = name;
        return r;
    };
    // Those of the black-box comparison.
    const Atoms nh2{"N", "H", "H"}, ch2{"C", "H", "H"}, o2{"O", "O"};
    const Places at_nh2{{"0.02", "0.05", "0"}, {"1.55", "0", "1.20"}, {"-1.45", "0", "1.15"}},
        at_ch2{{"0", "0.03", "0"}, {"1.90", "0", "0.62"}, {"-1.80", "0", "0.70"}},
        at_o2{{"0", "0", "0"}, {"0.10", "0.20", "2.25"}};
    // Without any symmetry and in no plane of the axes.
    const Recipe water = scf_gradient::test::water();
    const Places oh = scf_gradient::test::hydroxyl(uhf).positions;
    const std::vector<std::pair<std::size_t, std::size_t>> two{{0, 2}, {1, 1}};
    // The state of an open shell, in numbers of odd orbitals.
    const auto state = [](Recipe r, Index alpha, Index beta) {
        r.odd = {alpha, beta};
        return r;
    };
    // 2B1, the state of the table: one orbital odd under the reflection in the plane, singly
    // occupied. The default start ends 0.07 hartree higher in 2A1, where this orbital is doubly
    // occupied and one in the plane singly. That state is kept as an additional row.
    const auto ground = [&](const char* name, scf::Method method) {
        Recipe r = state(library(name, "6-31g", nh2, at_nh2, method, 1), 1, 0);
        r.exchange = true;
        return r;
    };
    // With 512 bits UHF needs 241 steps for the lower and 237 for the higher state, more than the
    // 200 of the default limit. The thresholds are those of all others.
    const auto slow = [](Recipe r) {
        r.scf_steps = 400;
        return r;
    };
    using enum basis::FunctionKind;
    return {
        {library("water", "6-31g", water.elements, water.positions, rhf, 0), {0, 1}},
        {library("ammonia", "sto-3g", {"N", "H", "H", "H"},
                 {{"0", "0", "0"},
                  {"1.77", "0", "0.72"},
                  {"-0.85", "1.60", "0.65"},
                  {"-0.95", "-1.45", "0.80"}},
                 rhf, 0),
         {1}},
        {truncated("h4", rhf), {0}},
        {truncated("h4-cation-uhf", uhf), {0}},
        {truncated("h4-cation-rohf", rohf), {0, 1}},
        {state(library("oh-uhf", "6-31g", {"O", "H"}, oh, uhf, 1), 2, 1), {0, 1}},
        {slow(ground("nh2-uhf", uhf)), {0, 1}},
        {ground("nh2-rohf", rohf), {0, 1}},
        {slow(state(library("nh2-uhf-2a1", "6-31g", nh2, at_nh2, uhf, 1), 1, 1)), {0, 1}},
        {state(library("nh2-rohf-2a1", "6-31g", nh2, at_nh2, rohf, 1), 1, 1), {0, 1}},
        {state(library("ch2-rohf", "6-31g", ch2, at_ch2, rohf, 2), 1, 0), {0, 1}},
        {state(library("o2-rohf", "6-31g", o2, at_o2, rohf, 2), 4, 2), {0, 2}},
        {library("water-cartesian", "6-31g*", water.elements, water.positions, rhf, 0, cartesian),
         {1},
         two},
        {library("water-spherical", "6-31g*", water.elements, water.positions, rhf, 0), {1}, two},
        {library("he", "6-31g", {"He"}, {{"0.25", "-0.5", "0.125"}}, rhf, 0), {0}},
        {state(library("li-uhf", "6-31g", {"Li"}, {{"0.25", "-0.5", "0.125"}}, uhf, 1), 0, 0), {0}},
        {state(library("li-rohf", "6-31g", {"Li"}, {{"0.25", "-0.5", "0.125"}}, rohf, 1), 0, 0),
         {0}}};
}
// The components of a row.
inline std::vector<std::pair<std::size_t, std::size_t>> components_of(const TableCase& c) {
    auto out = c.components;
    if (out.empty())
        for (std::size_t atom = 0; atom < c.recipe.elements.size(); ++atom)
            for (std::size_t d = 0; d < 3; ++d)
                out.emplace_back(atom, d);
    return out;
}
inline TableCase table_case(const std::string& name, const std::string& data) {
    for (const TableCase& c : table_cases(data))
        if (c.recipe.name == name)
            return c;
    throw std::runtime_error("no molecule " + name);
}

} // namespace mahoqc::app::test

#endif
