// Exercise the driver's preallocation decision without constructing a table or solving.
// Also the memory plan of a run with densities, docs/design/rdm.md, "Memory".
#include "mahoqc/ci/density.hpp"
#include "mahoqc/ci/solver.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/io/sidecar.hpp"
#include "mahoqc/io/values.hpp"
#include "mahoqc/rdm/memory.hpp"

#include <algorithm>
#include <functional>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
namespace ci = mahoqc::ci;
namespace io = mahoqc::io;
using mahoqc::Error;
using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::io::throw_invalid_input;
// clang-format off: each file uses the ones before it.
#include "../plan.hpp"
#include "../density_request.hpp"
#include "../density_plan.hpp"
// clang-format on

void require(bool condition, const std::string& what) {
    if (!condition)
        throw std::runtime_error(what);
}
void refused(ErrorKind kind, const std::string& location, const std::function<void()>& action) {
    try {
        action();
    } catch (const Error& error) {
        if (error.kind() == kind && error.location() == location)
            return;
        throw;
    }
    throw std::runtime_error("not refused: " + location);
}

template <mahoqc::RealScalar R>
void boundary(const ci::CiSpace& space, Index roots, Index bytes,
              const std::optional<ci::AngularRoute<R>>& route = {}) {
    const ci::SolverOptions<R> options{ci::Solver::dense, roots};
    const Index states = ci::count_states(space, space.twice_spin()).spin_states;
    precharge(space, options, states, route, Budget{bytes});
    refused(ErrorKind::invalid_input, "ci.memory_mib",
            [&] { precharge(space, options, states, route, Budget{bytes - 1}); });
}

// `scalar` is the expected size of one number.
template <mahoqc::RealScalar R> void unequal(Index scalar) {
    // Three strings per spin, one group each. Each two-electron string has
    // two singles and three replacement pairs; each one-electron string two singles.
    const ci::ActiveOrbitals orbitals{std::vector(3, ci::OrbitalClass::active), {0, 0, 0}, {0}};
    const ci::StringSpace a(orbitals, 2), b(orbitals, 1);
    const ci::CiSpace space(a, b, ci::Model::fci, 1, 0);
    constexpr Index tables = 2 + 16 * sizeof(Index) + 12 * sizeof(ci::SingleReplacement) +
                             9 * sizeof(ci::PairReplacement);
    // Nine determinants, two roots: matrix, columns, three vectors, two root arrays.
    boundary<R>(space, 2, tables + (81 + 18 + 27 + 4) * scalar + 9 * Index{sizeof(Index)});
}

template <mahoqc::RealScalar R> void angular(Index scalar) {
    // One electron: target 0 has one determinant, target XOR 1 has nine.
    // Together they cover all ten strings (nine singles each) and the beta vacuum.
    const ci::ActiveOrbitals orbitals{
        std::vector(10, ci::OrbitalClass::active), {0, 1, 1, 1, 1, 1, 1, 1, 1, 1}, {0, 1}};
    const ci::StringSpace a(orbitals, 1), b(orbitals, 0);
    const ci::CiSpace space(a, b, ci::Model::fci, 1, 0);
    std::optional<ci::AngularRoute<R>> route(std::in_place);
    route->generators.push_back({2, 1, {}});
    constexpr Index tables = 3 + 26 * sizeof(Index) + 90 * sizeof(ci::SingleReplacement);
    // Angular scratch (9 + 2) exceeds dense scratch; both retain three result slots.
    boundary<R>(space, 1, tables + (3 + 9 + 2) * scalar, route);
}

// Two labels of a (2,1) electron space over three orbitals.
template <mahoqc::RealScalar R> void densities() {
    const ci::ActiveOrbitals orbitals{std::vector(3, ci::OrbitalClass::active), {0, 1, 0}, {0, 1}};
    const ci::StringSpace a(orbitals, 2), b(orbitals, 1);
    const ci::CiSpace even(a, b, ci::Model::fci, 1, 0), odd(a, b, ci::Model::fci, 1, 1);
    require(even.dimension() == 4 && odd.dimension() == 5, "the determinants of the labels");
    const mahoqc::rdm::Electrons electrons{2, 1};
    const Index slot = mahoqc::rdm::scalar_bytes<R>(), live = 12345;
    const Index even_states = ci::count_states(even, 1).spin_states;
    const Index odd_states = ci::count_states(odd, 1).spin_states;
    const std::vector<PlannedLabel> labels{{&even, 2, even_states}, {&odd, 1, odd_states}};
    ci::SolverOptions<R> options{ci::Solver::dense, 2};
    constexpr Index none = std::numeric_limits<Index>::max();
    const auto plan_of = [&](const DensityRequest& request, Index limit) {
        return plan_densities<R>(request, orbitals, electrons, labels, options, std::nullopt, live,
                                 limit);
    };
    // The map of the groups and twice the list of the blocks of each space.
    Index maps = 0;
    for (const auto* space : {&even, &odd})
        maps += std::ssize(a.groups()) * std::ssize(b.groups()) * Index{sizeof(Index)} +
                std::ssize(space->blocks()) * Index{2 * sizeof(ci::Block)};
    const Index base = live + maps;
    // The solver phase as the boundary test measures it: the least accepted budget.
    const auto solver_bytes = [&](const ci::CiSpace& space, Index roots, Index states) {
        auto own = options;
        own.roots = roots;
        Index low = 0, high = Index{1} << 40;
        while (low < high) {
            const Index middle = low + (high - low) / 2;
            try {
                precharge(space, own, states, std::optional<ci::AngularRoute<R>>{}, Budget{middle});
                high = middle;
            } catch (const Error&) {
                low = middle + 1;
            }
        }
        return low;
    };
    const Index even_solve = solver_bytes(even, 2, even_states);
    const Index odd_solve = solver_bytes(odd, 1, odd_states);
    for (const Index order : {1, 2, 4})
        for (const bool transitions : {false, true})
            for (const bool files : {false, true}) {
                DensityRequest request{order, {}, order >= 2, transitions};
                if (files)
                    request.write = {order};
                const auto plan = plan_of(request, none);
                const auto charge = ci::state_charge<R>(orbitals, electrons, order, order >= 2);
                const Index held = charge.density.matrices + charge.density.spin_sums +
                                   charge.eigenvalues.natural_orbitals;
                // Packed lengths of three orbitals at the orders 1, 2 and 4: 12, 57, 57;
                // the spin sums have 9 and 81 elements.
                const Index longest = order == 2 ? 81 : order == 1 ? 12 : 57;
                const Index buffer = files ? io::side_car_buffer_bytes<R>(longest) : 0;
                // At most nine tuples in one spin block.
                const Index tuples = (order == 1 ? 3 : 9) * Index{sizeof(ci::LabelCode)};
                const Index state = std::max(charge.peak, held + std::max(buffer, tuples));
                require(plan.state == state, "the state peak");
                const Index first = transitions ? 4 * 2 * slot : 0;
                const Index all = transitions ? first + 5 * slot : 0;
                require(plan.retained == std::vector<Index>{0, first, all}, "the columns");
                require(plan.solve ==
                            std::vector<Index>{base + even_solve, base + first + odd_solve},
                        "the solver phases");
                require(plan.densities == std::vector<Index>{base + (4 + 3) * 2 * slot + state,
                                                             base + first + (5 + 3) * slot + state},
                        "the density phases");
                const auto pair = ci::transition_charge<R>(3, electrons, 2);
                const Index pair_state =
                    std::max(pair.peak, pair.matrices + io::side_car_buffer_bytes<R>(18));
                require(plan.pairs == (transitions ? base + all + pair_state : 0), "the pairs");
                const Index peak = std::max({plan.solve[0], plan.solve[1], plan.densities[0],
                                             plan.densities[1], plan.pairs});
                plan_of(request, peak);
                refused(ErrorKind::invalid_input, "ci.memory_mib",
                        [&] { plan_of(request, peak - 1); });
            }
    // The bound before the reference: equality, one byte less, the range of Index first.
    const DensityRequest request{2, {}, false, true};
    const Index integrals = (81 + 9) * slot;
    const Index one = ci::density_charge<R>(3, electrons, 1, 2).peak;
    const Index two = std::max(one, pair_peak<R>(3, electrons, 1));
    for (const auto& [pairs, bytes] : {std::pair{false, one}, std::pair{true, two}}) {
        require_density_bound<R>(request, 3, electrons, pairs, integrals + bytes);
        refused(ErrorKind::invalid_input, "ci.memory_mib", [&] {
            require_density_bound<R>(request, 3, electrons, pairs, integrals + bytes - 1);
        });
    }
    refused(ErrorKind::unsupported, "",
            [&] { require_density_bound<R>(request, Index{1} << 40, electrons, false, 1); });
    refused(ErrorKind::unsupported, "", [&] {
        plan_densities<R>(request, orbitals, electrons, labels, options, std::nullopt, none, 1);
    });
}

// Shapes in which the members of a maximum that the space above hides are the largest.
template <mahoqc::RealScalar R> void hidden() {
    const auto cyclic = [](Index n, Index labels) {
        ci::ActiveOrbitals result{
            std::vector(static_cast<std::size_t>(n), ci::OrbitalClass::active), {}, {}};
        for (Index p = 0; p < n; ++p)
            result.labels.push_back(static_cast<ci::LabelCode>(p % labels));
        for (Index l = 0; l < labels; ++l)
            result.label_order.push_back(static_cast<ci::LabelCode>(l));
        return result;
    };
    // The elements of the file of order 4. The buffer has a bound, so that the number of
    // orbitals for which it is the largest step depends on the type.
    bool largest = false;
    for (const auto& [n, elements] : {std::pair<Index, Index>{4, 940}, {6, 40185}, {8, 513842}}) {
        const auto orbitals = cyclic(n, 2);
        const auto charge = ci::state_charge<R>(orbitals, {1, 1}, 4, false);
        const Index expected = charge.density.matrices + charge.density.spin_sums +
                               charge.eigenvalues.natural_orbitals +
                               io::side_car_buffer_bytes<R>(elements);
        largest = largest || expected > charge.peak;
        require(state_peak<R>({4, {4}, false, false}, orbitals, {1, 1}) ==
                    std::max(expected, charge.peak),
                "the writer of a state");
    }
    require(largest, "the writer is not the largest step of a state");
    {
        const auto charge = ci::transition_charge<R>(40, {1, 0}, 1);
        const Index expected = charge.matrices + io::side_car_buffer_bytes<R>(2 * 40 * 40);
        require(expected > charge.peak, "the writer is not the largest step of a pair");
        require(pair_peak<R>(40, {1, 0}, 1) == expected, "the writer of a pair");
    }
    require(tuple_label_bytes(8, 4) == 28 * 28 * Index{sizeof(ci::LabelCode)}, "the tuple labels");
    {
        // Before the SCF, a pair needs more than one state of order 1.
        const Index n = 40, integrals = (n * n * n * n + n * n) * slot_bytes<R>();
        const Index one = ci::density_charge<R>(n, {1, 0}, 1, 1).peak;
        const Index two = pair_peak<R>(n, {1, 0}, 1);
        require(two > one, "a pair is not the larger one");
        const DensityRequest request{1, {}, false, true};
        require_density_bound<R>(request, n, {1, 0}, false, integrals + one);
        require_density_bound<R>(request, n, {1, 0}, true, integrals + two);
        refused(ErrorKind::invalid_input, "ci.memory_mib",
                [&] { require_density_bound<R>(request, n, {1, 0}, true, integrals + two - 1); });
    }
    // The largest phase alone decides, and the message names it.
    const auto decides = [](const ci::ActiveOrbitals& orbitals, mahoqc::rdm::Electrons electrons,
                            const char* phase) {
        const ci::StringSpace a(orbitals, electrons.alpha), b(orbitals, electrons.beta);
        const Index spin = electrons.alpha - electrons.beta;
        std::vector<ci::CiSpace> spaces;
        for (const auto code : orbitals.label_order)
            spaces.emplace_back(a, b, ci::Model::fci, spin, code);
        std::vector<PlannedLabel> labels;
        for (const auto& space : spaces) {
            const Index states = ci::count_states(space, spin).spin_states;
            labels.push_back({&space, std::min<Index>(2, states), states});
        }
        const auto plan_of = [&](Index limit) {
            return plan_densities<R>({1, {}, false, true}, orbitals, electrons, labels,
                                     {ci::Solver::dense, 2}, std::nullopt, 0, limit);
        };
        const auto plan = plan_of(std::numeric_limits<Index>::max());
        const Index peak =
            std::max({*std::max_element(plan.solve.begin(), plan.solve.end()),
                      *std::max_element(plan.densities.begin(), plan.densities.end()), plan.pairs});
        plan_of(peak);
        try {
            plan_of(peak - 1);
        } catch (const Error& error) {
            require(error.location() == "ci.memory_mib" &&
                        std::string(error.what()).find(phase) != std::string::npos,
                    std::string(phase) + " do not decide: " + error.what());
            return;
        }
        throw std::runtime_error(std::string("not refused: ") + phase);
    };
    decides(cyclic(4, 1), {2, 2}, "the solution of label 0");
    // In binary32 the density phase is larger here.
    if (slot_bytes<R>() >= 8)
        decides(cyclic(40, 4), {1, 0}, "the transition matrices");
}

template <mahoqc::RealScalar R> void all(Index scalar) {
    require(slot_bytes<R>() == scalar, "the bytes of a scalar");
    unequal<R>(scalar);
    angular<R>(scalar);
    densities<R>();
    hidden<R>();
}
} // namespace

int main(int argc, char** argv) {
    try {
        if (argc == 1) {
            all<mahoqc::Binary32>(4);
            all<mahoqc::Binary64>(8);
#if defined(MAHOQC_ENABLE_BINARY128)
            all<mahoqc::Binary128>(16);
#endif
        }
#if defined(MAHOQC_ENABLE_MPFR)
        // One precision for each process. The limbs of 64 bits and one word more.
        const long bits = argc > 1 ? std::stol(argv[1]) : 256;
        mahoqc::NumericalContext context;
        context.mpfr_precision_bits = bits;
        mahoqc::establish_numerical_context(context);
        const Index limbs = bits == 256 ? 4 : bits == 300 ? 5 : 0;
        require(limbs > 0, "an unknown precision");
        all<mahoqc::MultiPrecision>(sizeof(mpfr_t) + 8 * (limbs + 1));
#else
        static_cast<void>(argv);
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
