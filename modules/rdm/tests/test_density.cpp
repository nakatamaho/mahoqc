// The rdm module against the exact data of tools/reference/rdm-oracle.py, whose
// header describes the fixture. Equality is exact except where eigenvalues or
// eigenvectors are compared. Usage: test_rdm_density FIXTURE [mpfr]

#include "instantiation.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/numerical_context.hpp"

#include <algorithm>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

// The library contains the real types only (docs/design/rdm.md, "Complex
// scalars"); the whole module is instantiated here for a complex one.
namespace mahoqc::rdm {
MAHOQC_RDM_INSTANTIATE(std::type_identity_t<ComplexBinary64>);
}

namespace {

using namespace mahoqc;
using namespace mahoqc::rdm;

using Orbitals = std::vector<Index>;

void require(bool ok, const std::string& message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

template <typename Action> void refuses(const std::string& message, Action action) {
    try {
        action();
    } catch (const Error& error) {
        require(error.kind() == ErrorKind::internal_error, "wrong error kind: " + message);
        return;
    }
    throw std::runtime_error("missing refusal: " + message);
}

struct Element {
    Orbitals upper;
    Orbitals lower;
    Index re = 0;
    Index im = 0;
};

struct ConditionData {
    std::string name;
    ConditionBlock block;
    std::vector<Element> elements;
    std::string lowest;
};

struct State {
    std::string name;
    bool is_real = false;
    Index n = 0;
    Electrons electrons;
    std::vector<LabelCode> labels;
    Index norm = 0;
    Index spin4 = 0;
    std::map<Index, std::vector<Element>> densities;
    std::map<Index, std::vector<Element>> samples;
    std::vector<Element> one;
    std::vector<Element> two;
    bool has_energy = false;
    Index core = 0;
    std::vector<Element> fock;
    std::vector<Element> integrals;
    Index energy2 = 0;
    std::vector<ConditionData> conditions;
    bool has_transition = false;
    Element overlap;
    std::vector<Element> transition;
};

Element read_element(std::istream& line, Index size) {
    Element element;
    element.upper.resize(static_cast<std::size_t>(size));
    element.lower.resize(static_cast<std::size_t>(size));
    for (Orbitals* tuple : {&element.upper, &element.lower}) {
        for (Index& orbital : *tuple) {
            line >> orbital;
        }
    }
    line >> element.re >> element.im;
    return element;
}

Condition condition_of(const std::string& name) {
    const std::map<std::string, Condition> names = {
        {"p", Condition::p},   {"q", Condition::q},   {"g", Condition::g},
        {"t1", Condition::t1}, {"t2", Condition::t2}, {"t2_prime", Condition::t2_prime}};
    return names.at(name);
}

std::vector<State> read_fixture(const std::string& path) {
    std::ifstream file(path);
    require(file.good(), "cannot open " + path);
    std::vector<State> states;
    std::string text;
    while (std::getline(file, text)) {
        std::istringstream line(text);
        std::string kind;
        line >> kind;
        if (kind == "#") {
            continue;
        }
        if (kind == "state") {
            State state;
            std::string field;
            line >> state.name >> field >> state.n >> state.electrons.alpha >> state.electrons.beta;
            state.is_real = field == "real";
            state.labels.resize(static_cast<std::size_t>(state.n));
            for (LabelCode& label : state.labels) {
                line >> label;
            }
            states.push_back(state);
            require(!line.fail(), "malformed line: " + text);
            continue;
        }
        State& state = states.at(states.size() - 1);
        Index order = 0;
        if (kind == "norm") {
            line >> state.norm;
        } else if (kind == "spin4") {
            line >> state.spin4;
        } else if (kind == "density") {
            line >> order;
            state.densities[order].push_back(read_element(line, order));
        } else if (kind == "sample") {
            line >> order;
            state.samples[order].push_back(read_element(line, order));
        } else if (kind == "bar1") {
            state.one.push_back(read_element(line, 1));
        } else if (kind == "bar2") {
            state.two.push_back(read_element(line, 2));
        } else if (kind == "core") {
            line >> state.core;
        } else if (kind == "fock") {
            state.fock.push_back(read_element(line, 1));
        } else if (kind == "integral") {
            state.integrals.push_back(read_element(line, 2));
        } else if (kind == "energy2") {
            line >> state.energy2;
            state.has_energy = true;
        } else if (kind == "condition") {
            ConditionData data;
            line >> data.name >> data.block.removed_alpha >> data.block.removed_beta >>
                data.block.label >> data.block.dimension >> data.block.border;
            data.block.condition = condition_of(data.name);
            state.conditions.push_back(data);
        } else if (kind == "element") {
            state.conditions.back().elements.push_back(read_element(line, 1));
        } else if (kind == "lowest") {
            line >> state.conditions.back().lowest;
        } else if (kind == "overlap") {
            line >> state.overlap.re >> state.overlap.im;
            state.has_transition = true;
        } else if (kind == "transition") {
            state.transition.push_back(read_element(line, 1));
        } else {
            require(kind == "coefficient" || kind == "ket", "unknown record: " + text);
            continue;
        }
        require(!line.fail(), "malformed line: " + text);
    }
    require(states.size() == 16, "the fixture does not have its 16 states");
    return states;
}

template <typename Scalar> Scalar number(const Element& element) {
    using Real = RealOf<Scalar>;
    if constexpr (scalar_traits<Scalar>::is_complex) {
        return Scalar(math::from_integer<Real>(element.re), math::from_integer<Real>(element.im));
    } else {
        require(element.im == 0, "a complex value in a real state");
        return math::from_integer<Real>(element.re);
    }
}

// Position of an increasing tuple in its block, by comparing it with every
// tuple of the block; the library uses binomial coefficients instead.
Index position_by_counting(Index n, const Orbitals& tuple) {
    const Index alpha_count =
        std::count_if(tuple.begin(), tuple.end(), [=](Index p) { return p < n; });
    const auto pattern_of = [](auto first, auto last, Index shift) -> Index {
        Index pattern = 0;
        for (; first != last; ++first) {
            pattern |= Index{1} << (*first - shift);
        }
        return pattern;
    };
    // Tuples compared by their largest member first are ordered as the numbers
    // whose binary digits they are.
    const auto rank = [](Index pattern) -> Index {
        Index before = 0;
        for (Index other = 0; other < pattern; ++other) {
            if (std::popcount(static_cast<std::uint64_t>(other)) ==
                std::popcount(static_cast<std::uint64_t>(pattern))) {
                ++before;
            }
        }
        return before;
    };
    const Orbitals::const_iterator middle = tuple.begin() + alpha_count;
    Index alpha_tuples = 0;
    for (Index other = 0; other < (Index{1} << n); ++other) {
        if (std::popcount(static_cast<std::uint64_t>(other)) == alpha_count) {
            ++alpha_tuples;
        }
    }
    return rank(pattern_of(tuple.begin(), middle, 0)) +
           alpha_tuples * rank(pattern_of(middle, tuple.end(), n));
}

template <typename Scalar> DensityMatrix<Scalar> build(const State& state, Index order) {
    DensityMatrix<Scalar> density(order, state.n, state.electrons, state.labels);
    const auto found = state.densities.find(order);
    if (found == state.densities.end()) {
        return density;
    }
    for (const Element& element : found->second) {
        const Index k_alpha = std::count_if(element.upper.begin(), element.upper.end(),
                                            [&](Index p) { return p < state.n; });
        Index row = position_by_counting(state.n, element.upper);
        Index column = position_by_counting(state.n, element.lower);
        Scalar value = number<Scalar>(element);
        if (row > column) {
            std::swap(row, column);
            value = rdm::detail::conjugate(value);
        }
        density.block(k_alpha)(row + column * (column + 1) / 2) = value;
    }
    return density;
}

template <typename Scalar> void check_elements(const State& state, Index order) {
    const DensityMatrix<Scalar> density = build<Scalar>(state, order);
    const DensityMatrix<Scalar>& constant = density;
    require(constant.order() == order && constant.orbitals() == state.n &&
                constant.electrons() == state.electrons &&
                std::ranges::equal(constant.labels(), state.labels),
            "description of a density matrix");
    for (const Element& element :
         state.densities.count(order) != 0 ? state.densities.at(order) : std::vector<Element>{}) {
        require(constant.element(element.upper, element.lower) == number<Scalar>(element),
                "stored element");
        require(constant.element(element.lower, element.upper) ==
                    rdm::detail::conjugate(number<Scalar>(element)),
                "conjugate element");
    }
    require(state.samples.at(order).size() == 24, "number of samples");
    for (const Element& element : state.samples.at(order)) {
        require(constant.element(element.upper, element.lower) == number<Scalar>(element),
                "sampled element of order " + std::to_string(order));
    }
    // RDM-EQ-006, with the norm of the state.
    for (Index k_alpha = 0; k_alpha <= order; ++k_alpha) {
        const Index exact = exact_block_trace(state.electrons, order, k_alpha) * state.norm;
        require(block_trace(density, k_alpha) == math::from_integer<RealOf<Scalar>>(exact),
                "block trace");
    }
}

// RDM-EQ-007, including zero factors and blocks beyond the electron count.
template <typename Scalar> void check_contractions(const State& state) {
    using Real = RealOf<Scalar>;
    for (Index order = 2; order <= maximum_order; ++order) {
        const DensityMatrix<Scalar> upper = build<Scalar>(state, order);
        DensityMatrix<Scalar> lower = build<Scalar>(state, order - 1);
        for (const RemovedSpin removed :
             {RemovedSpin::alpha, RemovedSpin::beta, RemovedSpin::summed}) {
            const PartialTrace<Scalar> partial = partial_trace(upper, removed);
            require(static_cast<Index>(partial.factors.size()) == order, "number of factors");
            for (Index k = 0; k < order; ++k) {
                const Index alpha = state.electrons.alpha - k;
                const Index beta = state.electrons.beta - (order - 1 - k);
                const Index expected = removed == RemovedSpin::alpha  ? alpha
                                       : removed == RemovedSpin::beta ? beta
                                                                      : alpha + beta;
                require(partial.factors[static_cast<std::size_t>(k)] == expected,
                        "partial-trace factor");
            }
            require(contraction_defect(partial, lower) == Real(0), "partial trace");
            // A change of one element is measured with the factor of its block.
            if (lower.block(0).size() != 0) {
                const Scalar saved = lower.block(0)(0);
                lower.block(0)(0) = Scalar(saved + Scalar(1));
                const Real factor = math::from_integer<Real>(partial.factors[0]);
                require(contraction_defect(partial, lower) == Real(math::abs(factor)),
                        "size of a defect");
                lower.block(0)(0) = saved;
            }
        }
        refuses("a partial trace compared with its own order", [&] {
            static_cast<void>(contraction_defect(partial_trace(upper, RemovedSpin::alpha), upper));
        });
    }
}

template <typename Scalar>
linalg::Matrix<Scalar> dense(const std::vector<Element>& elements, Index rows) {
    linalg::Matrix<Scalar> matrix(rows, rows);
    for (const Element& element : elements) {
        matrix(element.upper[0], element.lower[0]) = number<Scalar>(element);
    }
    return matrix;
}

template <typename Scalar>
linalg::Tensor4<Scalar> dense4(const std::vector<Element>& elements, Index n) {
    linalg::Tensor4<Scalar> tensor(n, n, n, n);
    for (const Element& e : elements) {
        tensor(e.upper[0], e.upper[1], e.lower[0], e.lower[1]) = number<Scalar>(e);
    }
    return tensor;
}

// RDM-EQ-008, RDM-EQ-010 and RDM-EQ-011.
template <typename Scalar> void check_expectations(const State& state) {
    using Real = RealOf<Scalar>;
    const Index n = state.n;
    const DensityMatrix<Scalar> two = build<Scalar>(state, 2);
    const linalg::Matrix<Scalar> one_summed = spin_sum_one(build<Scalar>(state, 1));
    const linalg::Tensor4<Scalar> two_summed = spin_sum_two(two);
    const linalg::Matrix<Scalar> one_expected = dense<Scalar>(state.one, n);
    const linalg::Tensor4<Scalar> two_expected = dense4<Scalar>(state.two, n);
    for (Index p = 0; p < n; ++p) {
        for (Index q = 0; q < n; ++q) {
            require(one_summed(p, q) == one_expected(p, q), "spin-summed order 1");
            for (Index r = 0; r < n; ++r) {
                for (Index s = 0; s < n; ++s) {
                    require(two_summed(p, q, r, s) == two_expected(p, q, r, s),
                            "spin-summed order 2");
                }
            }
        }
    }
    const Real norm = math::from_integer<Real>(state.norm);
    const Real spin4 = math::from_integer<Real>(state.spin4);
    require(Real(spin_squared(two, norm) * 4) == spin4, "total spin");
    require(Real(spin_squared_summed(state.electrons, two_summed, norm) * 4) == spin4,
            "total spin from the spin-summed matrix");
    if (state.has_energy) {
        const linalg::Tensor4<Scalar> integrals = dense4<Scalar>(state.integrals, n);
        const linalg::Matrix<Scalar> fock = dense<Scalar>(state.fock, n);
        const TwoElectronIntegral<Scalar> integral = [&](Index p, Index q, Index r, Index s) {
            return integrals(p, q, r, s);
        };
        const Real value = energy<Scalar>(math::from_integer<Real>(state.core), fock.view(),
                                          integral, one_summed.view(), two_summed, norm);
        require(Real(value * 2) == math::from_integer<Real>(state.energy2), "energy");
    }
}

// Rounding allowance of an eigenvalue or eigenvector comparison: a multiple of
// epsilon times the dimension and a bound of the norm. The backward error of a
// symmetric eigensolver is of this form; 64 covers its constant.
template <typename Real> Real allowance(Index dimension, const Real& norm) {
    return Real(math::from_integer<Real>(64 * std::max(dimension, Index{1})) *
                scalar_traits<Real>::epsilon() * math::max(norm, Real(1)));
}

template <typename Scalar> RealOf<Scalar> frobenius(const linalg::Matrix<Scalar>& matrix) {
    using Real = RealOf<Scalar>;
    Real total = Real(0);
    for (Index j = 0; j < matrix.columns(); ++j) {
        for (Index i = 0; i < matrix.rows(); ++i) {
            const Real size = rdm::detail::magnitude(matrix(i, j));
            total += size * size;
        }
    }
    return math::sqrt(total);
}

// RDM-EQ-016: the conjugated coefficients are orthonormal eigenvectors.
template <typename Scalar> void check_natural_orbitals(const State& state) {
    using Real = RealOf<Scalar>;
    const linalg::Matrix<Scalar> summed = dense<Scalar>(state.one, state.n);
    const Real limit = allowance<Real>(state.n, frobenius(summed));
    Index covered = 0;
    LabelCode previous = 0;
    for (const NaturalOrbitals<Scalar>& entry :
         natural_orbitals<Scalar>(summed.view(), state.labels)) {
        require(covered == 0 || entry.label > previous, "order of the labels");
        previous = entry.label;
        const Index size = static_cast<Index>(entry.orbitals.size());
        covered += size;
        for (Index i = 0; i < size; ++i) {
            require(state.labels[static_cast<std::size_t>(
                        entry.orbitals[static_cast<std::size_t>(i)])] == entry.label,
                    "label of a natural orbital");
            require(i == 0 || entry.occupations(i) <= entry.occupations(i - 1),
                    "decreasing occupations");
            for (Index row = 0; row < size; ++row) {
                Scalar residual = Scalar(0);
                Scalar product = Scalar(0);
                for (Index q = 0; q < size; ++q) {
                    const Scalar vector = rdm::detail::conjugate(entry.coefficients(q, i));
                    residual += summed(entry.orbitals[static_cast<std::size_t>(row)],
                                       entry.orbitals[static_cast<std::size_t>(q)]) *
                                vector;
                    product += rdm::detail::conjugate(entry.coefficients(q, row)) *
                               entry.coefficients(q, i);
                }
                residual -=
                    entry.occupations(i) * rdm::detail::conjugate(entry.coefficients(row, i));
                require(rdm::detail::magnitude(residual) <= limit, "natural-orbital equation");
                const Scalar unit = row == i ? Scalar(1) : Scalar(0);
                require(rdm::detail::magnitude(Scalar(product - unit)) <=
                            allowance<Real>(state.n, Real(1)),
                        "orthonormal natural orbitals");
            }
        }
    }
    require(covered == state.n, "natural orbitals of every label");
}

// RDM-EQ-017 to RDM-EQ-021 for every block.
template <typename Scalar> void check_conditions(const State& state) {
    using Real = RealOf<Scalar>;
    if (state.conditions.empty()) {
        return;
    }
    const DensityMatrix<Scalar> one = build<Scalar>(state, 1);
    const DensityMatrix<Scalar> two = build<Scalar>(state, 2);
    const Real norm = math::from_integer<Real>(state.norm);
    std::size_t next = 0;
    for (const char* name : {"p", "q", "g", "t1", "t2", "t2_prime"}) {
        for (const ConditionBlock& block : condition_blocks(condition_of(name), state.labels)) {
            const ConditionData& data = state.conditions.at(next++);
            require(data.name == name && data.block.removed_alpha == block.removed_alpha &&
                        data.block.removed_beta == block.removed_beta &&
                        data.block.label == block.label &&
                        data.block.dimension == block.dimension &&
                        data.block.border == block.border,
                    std::string("condition block of ") + name);
            linalg::Matrix<Scalar> matrix = condition_matrix(block, one, two, norm);
            if (block.condition != Condition::t2) {
                const linalg::Matrix<Scalar> expected =
                    dense<Scalar>(data.elements, block.dimension);
                for (Index j = 0; j < block.dimension; ++j) {
                    for (Index i = 0; i <= j; ++i) {
                        require(matrix(i, j) == expected(i, j) &&
                                    matrix(j, i) == rdm::detail::conjugate(expected(i, j)),
                                std::string("condition matrix ") + name);
                    }
                }
            }
            if (block.condition == Condition::t2_prime && block.dimension > block.border) {
                ConditionBlock leading = block;
                leading.condition = Condition::t2;
                leading.dimension -= block.border;
                leading.border = 0;
                const linalg::Matrix<Scalar> part = condition_matrix(leading, one, two, norm);
                for (Index j = 0; j < leading.dimension; ++j) {
                    for (Index i = 0; i < leading.dimension; ++i) {
                        require(part(i, j) == matrix(i, j), "T2 as the leading part of T2'");
                    }
                }
            }
            const Real limit = allowance<Real>(block.dimension, frobenius(matrix));
            const Real expected = parse_decimal<Real>(data.lowest, DecimalSyntax::json);
            const std::optional<Real> lowest = lowest_eigenvalue<Scalar>(matrix.view());
            require(lowest.has_value() && Real(math::abs(Real(*lowest - expected))) <= limit,
                    std::string("lowest eigenvalue of ") + name);
        }
    }
    require(next == state.conditions.size(), "number of condition blocks");
}

template <typename Scalar> void check_transition(const State& state) {
    using Real = RealOf<Scalar>;
    if (!state.has_transition) {
        return;
    }
    const Index n = state.n;
    TransitionMatrix<Scalar> matrix(n, state.electrons);
    for (const Element& element : state.transition) {
        const Index p = element.upper[0];
        const Index q = element.lower[0];
        require((p < n) == (q < n), "a transition element between different spins");
        const Spin spin = p < n ? Spin::alpha : Spin::beta;
        matrix.block(spin)(p % n, q % n) = number<Scalar>(element);
    }
    const linalg::Matrix<Scalar> expected = dense<Scalar>(state.transition, 2 * n);
    for (Index p = 0; p < 2 * n; ++p) {
        for (Index q = 0; q < 2 * n; ++q) {
            require(matrix.element(p, q) == expected(p, q), "transition element");
        }
    }
    const Scalar overlap = number<Scalar>(state.overlap);
    require(matrix.trace(Spin::alpha) ==
                    Scalar(math::from_integer<Real>(state.electrons.alpha) * overlap) &&
                matrix.trace(Spin::beta) ==
                    Scalar(math::from_integer<Real>(state.electrons.beta) * overlap),
            "transition trace");
    refuses("a transition element out of range",
            [&] { static_cast<void>(matrix.element(2 * n, 0)); });
}

const State& find(const std::vector<State>& states, const char* name) {
    for (const State& state : states) {
        if (state.name == name) {
            return state;
        }
    }
    throw std::runtime_error(std::string("missing state ") + name);
}

// The analytic cases of docs/verification/rdm.md that need no comparison data.
template <typename Scalar> void check_analytic(const std::vector<State>& states) {
    using Real = RealOf<Scalar>;
    const auto occupations = [&](const char* name, std::vector<Index> expected) {
        const State& state = find(states, name);
        const linalg::Matrix<Scalar> summed = dense<Scalar>(state.one, state.n);
        const auto entries = natural_orbitals<Scalar>(summed.view(), state.labels);
        std::size_t next = 0;
        for (const NaturalOrbitals<Scalar>& entry : entries) {
            for (Index i = 0; i < entry.occupations.size(); ++i) {
                const Real value = math::from_integer<Real>(expected.at(next++));
                require(Real(math::abs(Real(entry.occupations(i) - value))) <=
                            allowance<Real>(state.n, Real(10)),
                        std::string("occupations of ") + name);
            }
        }
    };
    // Unnormalized: the open pair (1, 1) times the norm two.
    occupations("singlet-excitation", {2, 2});
    if constexpr (scalar_traits<Scalar>::is_complex) {
        // 2 |c1|^2 and 2 |c2|^2, one label each.
        occupations("pair", {4, 10});
        // c = (1, i): the occupied natural orbital is c itself. The projector
        // c c^+ / 2 is compared, which is free of the phase.
        const State& state = find(states, "one-electron");
        const linalg::Matrix<Scalar> summed = dense<Scalar>(state.one, 2);
        const auto entries = natural_orbitals<Scalar>(summed.view(), state.labels);
        const NaturalOrbitals<Scalar>& entry = entries.at(0);
        const Scalar projector =
            entry.coefficients(1, 0) * rdm::detail::conjugate(entry.coefficients(0, 0));
        const Scalar expected = Scalar(Real(0), Real(Real(1) / Real(2)));
        require(rdm::detail::magnitude(Scalar(projector - expected)) <= allowance<Real>(2, Real(1)),
                "natural orbital of a complex electron");
    }
    // The members of a triplet: equal spin sums (the middle one has norm two),
    // different spin blocks.
    const auto plus = spin_sum_two(build<Scalar>(find(states, "triplet-plus"), 2));
    const auto zero = spin_sum_two(build<Scalar>(find(states, "triplet-zero"), 2));
    const auto minus = spin_sum_two(build<Scalar>(find(states, "triplet-minus"), 2));
    require(plus(0, 1, 0, 1) == Scalar(1), "a triplet pair");
    for (Index p = 0; p < 2; ++p) {
        for (Index q = 0; q < 2; ++q) {
            for (Index r = 0; r < 2; ++r) {
                for (Index s = 0; s < 2; ++s) {
                    require(plus(p, q, r, s) == minus(p, q, r, s) &&
                                Scalar(plus(p, q, r, s) * Scalar(2)) == zero(p, q, r, s),
                            "spin sums of a triplet");
                }
            }
        }
    }
    // One determinant, every order: RDM-EQ-014 with a diagonal matrix gives the
    // determinant of a matrix of zeros and ones.
    for (const char* name : {"determinant", "closed-shell"}) {
        const State& state = find(states, name);
        const DensityMatrix<Scalar> one = build<Scalar>(state, 1);
        const DensityMatrix<Scalar> two = build<Scalar>(state, 2);
        const Index modes = 2 * state.n;
        for (Index p = 0; p < modes; ++p) {
            for (Index q = 0; q < modes; ++q) {
                for (Index r = 0; r < modes; ++r) {
                    for (Index s = 0; s < modes; ++s) {
                        const auto g = [&](Index a, Index b) {
                            return one.element(Orbitals{a}, Orbitals{b});
                        };
                        require(two.element(Orbitals{p, q}, Orbitals{r, s}) ==
                                    Scalar(g(p, r) * g(q, s) - g(p, s) * g(q, r)),
                                "one determinant");
                    }
                }
            }
        }
    }
}

// `labels()` of an object of this type and value category.
template <typename Matrix>
concept LabelsAvailable = requires(Matrix&& matrix) { std::forward<Matrix>(matrix).labels(); };

// No orbitals, electrons, labels or elements. The descriptions are compared
// first, so that a source that kept them is found before anything is read.
template <typename Scalar> void require_empty(const DensityMatrix<Scalar>& source, Index order) {
    require(source.order() == order && source.orbitals() == 0 && source.electrons() == Electrons{},
            "description of a moved-from density matrix");
    require(source.labels().empty() && source.values().size() == 0,
            "labels and values of a moved-from density matrix");
    for (Index k_alpha = 0; k_alpha <= order; ++k_alpha) {
        require(source.block(k_alpha).size() == 0 && block_trace(source, k_alpha) == 0,
                "blocks of a moved-from density matrix");
    }
    const Orbitals tuple(static_cast<std::size_t>(order), 0);
    refuses("an element of a moved-from density matrix",
            [&] { static_cast<void>(source.element(tuple, tuple)); });
}

template <typename Scalar> void require_empty(const TransitionMatrix<Scalar>& source) {
    require(source.orbitals() == 0 && source.electrons() == Electrons{},
            "description of a moved-from transition matrix");
    for (const Spin spin : {Spin::alpha, Spin::beta}) {
        require(source.block(spin).rows() == 0 && source.block(spin).columns() == 0 &&
                    source.trace(spin) == Scalar(0),
                "blocks of a moved-from transition matrix");
    }
    refuses("an element of a moved-from transition matrix",
            [&] { static_cast<void>(source.element(0, 0)); });
}

template <typename Scalar> void check_moves() {
    using Density = DensityMatrix<Scalar>;
    using Transition = TransitionMatrix<Scalar>;
    static_assert(std::is_nothrow_move_constructible_v<Density> &&
                  std::is_nothrow_move_assignable_v<Density> &&
                  !std::is_copy_constructible_v<Density> && !std::is_copy_assignable_v<Density>);
    static_assert(std::is_nothrow_move_constructible_v<Transition> &&
                  std::is_nothrow_move_assignable_v<Transition> &&
                  !std::is_copy_constructible_v<Transition> &&
                  !std::is_copy_assignable_v<Transition>);
    static_assert(LabelsAvailable<Density&> && LabelsAvailable<const Density&> &&
                  !LabelsAvailable<Density> && !LabelsAvailable<const Density>);

    const auto value = [](Index number) {
        return Scalar(math::from_integer<RealOf<Scalar>>(number));
    };
    const std::vector<LabelCode> labels = {1, 0, 3};
    const Electrons electrons{2, 1};
    // Order 2 over three orbitals: blocks of dimension 3, 9 and 3 with 6, 45
    // and 6 elements. Every element holds its address plus one.
    Density first(2, 3, electrons, labels);
    for (Index i = 0; i < first.values().size(); ++i) {
        first.values()(i) = value(i + 1);
    }
    const Scalar* storage = first.values().data();
    const auto require_content = [&](const Density& density) {
        require(density.order() == 2 && density.orbitals() == 3 &&
                    density.electrons() == electrons &&
                    std::ranges::equal(density.labels(), labels),
                "description of a moved density matrix");
        require(density.values().size() == 57 && density.values().data() == storage,
                "storage of a moved density matrix");
        for (Index i = 0; i < 57; ++i) {
            require(density.values()(i) == value(i + 1), "values of a moved density matrix");
        }
        // The tables: row (0, 0 beta) is 0 and column (2, 1 beta) is 5 of the
        // mixed block, at 6 + 0 + 15; the last element is (1, 2) in both.
        require(density.element(Orbitals{0, 3}, Orbitals{2, 4}) == value(22) &&
                    density.element(Orbitals{1, 2}, Orbitals{2, 1}) == value(-57),
                "elements of a moved density matrix");
    };
    require_content(first);
    Density second(std::move(first));
    require_content(second);
    require_empty(first, 2);
    // Over a matrix of another order and size, whose tables would not do.
    Density third(3, 2, Electrons{1, 1}, std::vector<LabelCode>{2, 2});
    third.values()(0) = value(5);
    third = std::move(second);
    require_content(third);
    require_empty(second, 2);
    Density& alias = third;
    third = std::move(alias);
    require_content(third);
    // A moved-from matrix can be filled again.
    first = std::move(third);
    require_content(first);
    require_empty(third, 2);

    Transition bra(3, electrons);
    for (Index q = 0; q < 3; ++q) {
        for (Index p = 0; p < 3; ++p) {
            bra.block(Spin::alpha)(p, q) = value(1 + p + 3 * q);
            bra.block(Spin::beta)(p, q) = value(10 + p + 3 * q);
        }
    }
    const Scalar* transition_storage = bra.block(Spin::beta).data();
    const auto require_transition = [&](const Transition& matrix) {
        require(matrix.orbitals() == 3 && matrix.electrons() == electrons &&
                    matrix.block(Spin::beta).data() == transition_storage,
                "description of a moved transition matrix");
        for (Index q = 0; q < 3; ++q) {
            for (Index p = 0; p < 3; ++p) {
                require(matrix.element(p, q) == value(1 + p + 3 * q) &&
                            matrix.element(3 + p, 3 + q) == value(10 + p + 3 * q),
                        "elements of a moved transition matrix");
            }
        }
        require(matrix.trace(Spin::alpha) == value(15) && matrix.trace(Spin::beta) == value(42),
                "traces of a moved transition matrix");
    };
    require_transition(bra);
    Transition moved(std::move(bra));
    require_transition(moved);
    require_empty(bra);
    Transition other(2, Electrons{1, 1});
    other.block(Spin::alpha)(0, 0) = value(5);
    other = std::move(moved);
    require_transition(other);
    require_empty(moved);
    Transition& other_alias = other;
    other = std::move(other_alias);
    require_transition(other);
}

template <typename Scalar> void check_edges() {
    using Real = RealOf<Scalar>;
    // No tuple at all: length zero, valid blocks, null spectrum.
    DensityMatrix<Scalar> none(3, 1, Electrons{1, 1});
    require(none.values().size() == 0 && none.block(0).size() == 0 && none.block(3).size() == 0 &&
                none.element(Orbitals{0, 1, 0}, Orbitals{0, 1, 0}) == Scalar(0),
            "a density matrix without tuples");
    require(contraction_defect(partial_trace(none, RemovedSpin::summed),
                               DensityMatrix<Scalar>(2, 1, Electrons{1, 1})) == Real(0),
            "the partial trace of an empty matrix");
    DensityMatrix<Scalar> no_orbitals(1, 0, Electrons{});
    require(no_orbitals.values().size() == 0 &&
                condition_blocks(Condition::t2_prime, no_orbitals.labels()).empty(),
            "no orbitals");
    linalg::Matrix<Scalar> empty(0, 0);
    require(!lowest_eigenvalue<Scalar>(empty.view()).has_value(), "an empty spectrum");
    // A value that is not finite is not hidden by the maximum. An infinity would
    // survive the maximum; a NaN, which compares false, would not.
    const PartialTrace<Scalar> zero =
        partial_trace(DensityMatrix<Scalar>(2, 2, Electrons{1, 1}), RemovedSpin::alpha);
    require(zero.factors.at(0) == 1, "the factor of a defect that is not finite");
    const Real infinity = Real(Real(1) / Real(0));
    const Real undefined = Real(infinity - infinity);
    require(!(undefined == undefined), "a NaN");
    std::vector<Scalar> not_finite = {Scalar(infinity), Scalar(undefined)};
    if constexpr (scalar_traits<Scalar>::is_complex) {
        not_finite.push_back(Scalar(Real(0), infinity));
        not_finite.push_back(Scalar(Real(0), undefined));
    }
    for (const Scalar& value : not_finite) {
        DensityMatrix<Scalar> lower(1, 2, Electrons{1, 1});
        lower.block(0)(0) = value;
        require(!math::is_finite(contraction_defect(zero, lower)), "a defect that is not finite");
    }
    // The spin-summed form checks its counts against the tensor.
    const linalg::Tensor4<Scalar> unit(1, 1, 1, 1);
    const Index largest = std::numeric_limits<Index>::max();
    for (const Electrons electrons :
         {Electrons{-1, 0}, Electrons{0, -1}, Electrons{2, 0}, Electrons{0, 2},
          Electrons{largest, 1}, Electrons{1, largest}}) {
        refuses("electron counts of a spin-summed matrix",
                [&] { static_cast<void>(spin_squared_summed(electrons, unit, Real(1))); });
    }
    require(spin_squared_summed(Electrons{}, unit, Real(1)) == Real(0) &&
                spin_squared_summed(Electrons{}, linalg::Tensor4<Scalar>(0, 0, 0, 0), Real(1)) ==
                    Real(0),
            "the spin of no electrons");
    const DensityMatrix<Scalar> one(1, 2, Electrons{1, 1});
    refuses("order 5", [] { DensityMatrix<Scalar>(5, 2, Electrons{1, 1}); });
    refuses("too many electrons", [] { DensityMatrix<Scalar>(1, 2, Electrons{3, 1}); });
    refuses("wrong number of labels",
            [] { DensityMatrix<Scalar>(1, 2, Electrons{1, 1}, std::vector<LabelCode>{0}); });
    refuses("a long tuple",
            [&] { static_cast<void>(one.element(Orbitals{0, 1}, Orbitals{0, 1})); });
    refuses("an orbital out of range",
            [&] { static_cast<void>(one.element(Orbitals{4}, Orbitals{0})); });
    refuses("a partial trace of order 1",
            [&] { static_cast<void>(partial_trace(one, RemovedSpin::alpha)); });
    refuses("a spin sum of the wrong order", [&] { static_cast<void>(spin_sum_two(one)); });
    refuses("conditions of different states", [&] {
        const DensityMatrix<Scalar> other(2, 2, Electrons{1, 0});
        static_cast<void>(condition_matrix(condition_blocks(Condition::g, one.labels()).at(0), one,
                                           other, Real(1)));
    });
}

template <typename Scalar> void run(const std::vector<State>& states, const char* type) {
    Index checked = 0;
    for (const State& state : states) {
        if (!state.is_real && !scalar_traits<Scalar>::is_complex) {
            continue;
        }
        try {
            for (Index order = 1; order <= maximum_order; ++order) {
                check_elements<Scalar>(state, order);
            }
            check_contractions<Scalar>(state);
            check_expectations<Scalar>(state);
            check_natural_orbitals<Scalar>(state);
            check_conditions<Scalar>(state);
            check_transition<Scalar>(state);
        } catch (const std::exception& error) {
            throw std::runtime_error(std::string(type) + ", " + state.name + ": " + error.what());
        }
        ++checked;
    }
    require(checked == (scalar_traits<Scalar>::is_complex ? 16 : 10), "number of states");
    check_analytic<Scalar>(states);
    check_moves<Scalar>();
    check_edges<Scalar>();
}

} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context();
        require(argc == 2 || (argc == 3 && std::string_view(argv[2]) == "mpfr"),
                "usage: test_rdm_density FIXTURE [mpfr]");
        const std::vector<State> states = read_fixture(argv[1]);
        if (argc == 3) {
#if defined(MAHOQC_ENABLE_MPFR)
            run<MultiPrecision>(states, "mpfr");
            return 0;
#else
            throw std::runtime_error("MPFR is not enabled in this build");
#endif
        }
        run<Binary32>(states, "binary32");
        run<Binary64>(states, "binary64");
        run<ComplexBinary64>(states, "complex binary64");
#if defined(MAHOQC_ENABLE_BINARY128)
        run<Binary128>(states, "binary128");
#endif
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
