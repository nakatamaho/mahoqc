// Exercise the driver's preallocation decision without constructing a table or solving.
#include "mahoqc/ci/solver.hpp"
#include "mahoqc/io/values.hpp"

#include <algorithm>
#include <iostream>
#include <stdexcept>

namespace {
namespace ci = mahoqc::ci;
using mahoqc::Error;
using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::io::throw_invalid_input;
using R = std::type_identity_t<mahoqc::Binary64>;
#include "../plan.hpp"

void boundary(const ci::CiSpace& space, Index roots, Index bytes,
              const std::optional<ci::AngularRoute<R>>& route = {}) {
    const ci::SolverOptions<R> options{ci::Solver::dense, roots};
    const Index states = ci::count_states(space, space.twice_spin()).spin_states;
    precharge(space, options, states, route, Budget{bytes});
    try {
        precharge(space, options, states, route, Budget{bytes - 1});
    } catch (const Error& error) {
        if (error.kind() == ErrorKind::invalid_input && error.location() == "ci.memory_mib")
            return;
        throw;
    }
    throw std::runtime_error("accepted one byte below the block peak");
}

void unequal() {
    // Three strings per spin, one group each. Each two-electron string has
    // two singles and three replacement pairs; each one-electron string two singles.
    const ci::ActiveOrbitals orbitals{std::vector(3, ci::OrbitalClass::active), {0, 0, 0}, {0}};
    const ci::StringSpace a(orbitals, 2), b(orbitals, 1);
    const ci::CiSpace space(a, b, ci::Model::fci, 1, 0);
    constexpr Index tables = 2 + 16 * sizeof(Index) + 12 * sizeof(ci::SingleReplacement) +
                             9 * sizeof(ci::PairReplacement);
    // Nine determinants, two roots: matrix, columns, three vectors, two root arrays.
    boundary(space, 2, tables + (81 + 18 + 27 + 4) * sizeof(R) + 9 * sizeof(Index));
}

void angular() {
    // One electron: target 0 has one determinant, target XOR 1 has nine.
    // Together they cover all ten strings (nine singles each) and the beta vacuum.
    const ci::ActiveOrbitals orbitals{std::vector(10, ci::OrbitalClass::active),
                                      {0, 1, 1, 1, 1, 1, 1, 1, 1, 1}, {0, 1}};
    const ci::StringSpace a(orbitals, 1), b(orbitals, 0);
    const ci::CiSpace space(a, b, ci::Model::fci, 1, 0);
    std::optional<ci::AngularRoute<R>> route(std::in_place);
    route->generators.push_back({2, 1, {}});
    constexpr Index tables = 3 + 26 * sizeof(Index) + 90 * sizeof(ci::SingleReplacement);
    // Angular scratch (9 + 2) exceeds dense scratch; both retain three result slots.
    boundary(space, 1, tables + (3 + 9 + 2) * sizeof(R), route);
}
} // namespace

int main() {
    try {
        unequal();
        angular();
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
