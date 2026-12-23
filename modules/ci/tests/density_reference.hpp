#ifndef MAHOQC_CI_TESTS_DENSITY_REFERENCE_HPP
#define MAHOQC_CI_TESTS_DENSITY_REFERENCE_HPP

// Density matrices from a list of determinants, for the tests of
// ci/density.hpp. Annihilators act one at a time on bit patterns and vectors
// with the same remaining pattern are multiplied: no string ranks, chunks,
// tiles or matrix products. Planned faults can be switched on
// (docs/verification/rdm.md, "Calibration of orders 1 and 2" and "... 3 and 4").

#include "mahoqc/ci/density.hpp"
#include "mahoqc/ci/hamiltonian.hpp"
#include "mahoqc/core/math.hpp"

#include <algorithm>
#include <bit>
#include <cstdint>
#include <random>
#include <span>
#include <utility>
#include <vector>

namespace mahoqc::ci::testing {

// Orbital p with alpha spin is bit p, with beta spin bit n + p.
using Pattern = std::uint64_t;

inline Pattern pattern_of(const CiSpace& space, Index alpha, Index beta) {
    Pattern pattern = 0;
    for (const Index p : space.alpha().occupied(alpha)) {
        pattern |= Pattern{1} << p;
    }
    for (const Index p : space.beta().occupied(beta)) {
        pattern |= Pattern{1} << (space.alpha().orbital_count() + p);
    }
    return pattern;
}

// The determinants of a space in coefficient order.
inline std::vector<Pattern> determinants(const CiSpace& space) {
    std::vector<Pattern> result;
    result.reserve(static_cast<std::size_t>(space.dimension()));
    for (const Block& block : space.blocks()) {
        const auto& a = space.alpha().groups()[static_cast<std::size_t>(block.alpha_group)];
        const auto& b = space.beta().groups()[static_cast<std::size_t>(block.beta_group)];
        for (Index j = 0; j < block.columns; ++j) {
            for (Index i = 0; i < block.rows; ++i) {
                result.push_back(pattern_of(space, a.first + i, b.first + j));
            }
        }
    }
    return result;
}

struct Fault {
    bool alpha_parity = false;  // the electrons of K_alpha below A do not count
    bool beta_parity = false;   // the same for beta
    bool closed_holes = false;  // intermediate strings with more than two are dropped
    bool half_rows = false;     // the second half of the K_beta is dropped
    bool half_columns = false;  // the second half of the tuples is dropped as ket
    bool omitted_label = false; // the products of the last label are dropped
    bool disjoint = false;      // elements without a common index: no trace sees it
};

template <typename Number> struct Entry {
    Pattern remaining;
    Index position;
    Number value;
};

// The packed triangle of one spin block of <a_P Psi | a_Q Psi>.
template <typename Number>
std::vector<Number> reference_block(const std::vector<Pattern>& patterns,
                                    const std::vector<Number>& values,
                                    const ActiveOrbitals& orbitals, Index order, Index k_alpha,
                                    const Fault& fault = {}) {
    const Index n = static_cast<Index>(orbitals.classes.size());
    const Index dimension = rdm::block_dimension(n, order, k_alpha);
    std::vector<Number> block(static_cast<std::size_t>(rdm::triangle_length(dimension)));
    const Pattern alpha_mask = (Pattern{1} << n) - 1;
    Pattern closed = 0;
    for (Index p = 0; p < n; ++p) {
        if (orbitals.classes[static_cast<std::size_t>(p)] == OrbitalClass::closed) {
            closed |= (Pattern{1} << p) | (Pattern{1} << (n + p));
        }
    }
    std::vector<LabelCode> labels(static_cast<std::size_t>(dimension));
    std::vector<Pattern> members(static_cast<std::size_t>(dimension));
    // Large lists are treated in slices of the remaining pattern.
    const Pattern slices = patterns.size() > 200000 ? 16 : 1;
    std::vector<Entry<Number>> entries;
    for (Pattern slice = 0; slice < slices; ++slice) {
        entries.clear();
        for (std::size_t d = 0; d < patterns.size(); ++d) {
            if (values[d] == Number(0)) {
                continue;
            }
            const auto add = [&](std::span<const Index> tuple) {
                Pattern pattern = patterns[d];
                Index passed = 0;
                for (const Index orbital : tuple) {
                    if ((pattern >> orbital & 1) == 0) {
                        return;
                    }
                    passed += std::popcount(pattern & ((Pattern{1} << orbital) - 1));
                    pattern ^= Pattern{1} << orbital;
                }
                if ((pattern ^ (pattern >> 7)) % slices != slice ||
                    (fault.closed_holes && std::popcount(closed & ~pattern) > 2)) {
                    return;
                }
                LabelCode label = 0;
                std::vector<Index> a, b;
                for (const Index orbital : tuple) {
                    const Pattern spin = orbital < n ? alpha_mask : ~alpha_mask;
                    if (orbital < n ? fault.alpha_parity : fault.beta_parity) {
                        passed += std::popcount(pattern & spin & ((Pattern{1} << orbital) - 1));
                    }
                    (orbital < n ? a : b).push_back(orbital % n);
                    label ^= orbitals.labels[static_cast<std::size_t>(orbital % n)];
                }
                const Index position = rdm::canonical_position(n, a, b);
                labels[static_cast<std::size_t>(position)] = label;
                members[static_cast<std::size_t>(position)] = patterns[d] ^ pattern;
                entries.push_back({pattern, position, passed % 2 == 0 ? values[d] : -values[d]});
            };
            // Every increasing tuple of occupied spin orbitals with k_alpha alpha ones.
            std::vector<Index> tuple;
            const auto extend = [&](const auto& self, Index first) -> void {
                const Index size = std::ssize(tuple);
                if (size == order) {
                    add(tuple);
                    return;
                }
                const Index begin = size < k_alpha ? first : std::max(first, n);
                for (Index p = begin; p < (size < k_alpha ? n : 2 * n); ++p) {
                    if ((patterns[d] >> p & 1) != 0) {
                        tuple.push_back(p);
                        self(self, p + 1);
                        tuple.pop_back();
                    }
                }
            };
            extend(extend, 0);
        }
        std::sort(entries.begin(), entries.end(), [](const auto& x, const auto& y) {
            return x.remaining != y.remaining ? x.remaining < y.remaining : x.position < y.position;
        });
        for (std::size_t first = 0, last = 0; first < entries.size(); first = last) {
            const Pattern remaining = entries[first].remaining;
            while (last < entries.size() && entries[last].remaining == remaining) {
                ++last;
            }
            if (fault.half_rows) {
                std::vector<Index> occupied;
                for (Index p = 0; p < n; ++p) {
                    if ((remaining >> (n + p) & 1) != 0) {
                        occupied.push_back(p);
                    }
                }
                if (2 * colexicographic_rank(occupied) >= binomial(n, std::ssize(occupied))) {
                    continue;
                }
            }
            for (std::size_t j = first; j < last; ++j) {
                const Index column = entries[j].position;
                if ((fault.half_columns && 2 * column >= dimension) ||
                    (fault.omitted_label &&
                     labels[static_cast<std::size_t>(column)] == orbitals.label_order.back())) {
                    continue;
                }
                Number* const out = block.data() + rdm::triangle_length(column);
                const Pattern common = members[static_cast<std::size_t>(column)];
                for (std::size_t i = first; i <= j; ++i) {
                    if (fault.disjoint &&
                        (common & members[static_cast<std::size_t>(entries[i].position)]) == 0) {
                        continue;
                    }
                    out[entries[i].position] += entries[i].value * entries[j].value;
                }
            }
        }
    }
    return block;
}

// Reproducible dyadic numbers, exact in every type.
class Dyadic {
  public:
    // Uniform on the multiples of 2^-10 in [-1, 1].
    // The magnitude is drawn before the sign: the order of the calibration.
    Index numerator() {
        const Index magnitude = static_cast<Index>(engine_() >> 12) % 1025;
        const bool positive = (engine_() >> 40 & 1) != 0;
        return positive ? magnitude : -magnitude;
    }
    template <RealScalar R> R value() { return math::from_integer<R>(numerator()) / R(1024); }

  private:
    std::mt19937_64 engine_{20261223};
};

// A reproducible real Hamiltonian with the label symmetry of the orbitals. The
// core energy has the size of the other terms.
template <RealScalar R> struct TestHamiltonian {
    linalg::Vector<R> unique;
    DenseTwoElectron<R> source;
    ActiveHamiltonian<R> value;

    explicit TestHamiltonian(const ActiveOrbitals& orbitals)
        : unique(integrals(orbitals)), source(size(orbitals), std::as_const(unique).view()),
          value{math::from_integer<R>(-4 * size(orbitals)), one_body(orbitals), source} {}
    TestHamiltonian(const TestHamiltonian&) = delete;
    TestHamiltonian& operator=(const TestHamiltonian&) = delete;

  private:
    static Index size(const ActiveOrbitals& orbitals) {
        return static_cast<Index>(orbitals.classes.size());
    }
    static linalg::Matrix<R> one_body(const ActiveOrbitals& orbitals) {
        const Index n = size(orbitals);
        linalg::Matrix<R> matrix(n, n);
        Dyadic number;
        for (Index q = 0; q < n; ++q) {
            for (Index p = 0; p <= q; ++p) {
                R value = number.value<R>() / R(8);
                if (p == q) {
                    value += math::from_integer<R>(2 * p - n);
                }
                if (orbitals.labels[static_cast<std::size_t>(p)] ==
                    orbitals.labels[static_cast<std::size_t>(q)]) {
                    matrix(p, q) = matrix(q, p) = value;
                }
            }
        }
        return matrix;
    }
    // CI-EQ-108: pairs p >= q, then pairs of pairs, the larger one first.
    static linalg::Vector<R> integrals(const ActiveOrbitals& orbitals) {
        const Index n = size(orbitals);
        std::vector<LabelCode> labels;
        std::vector<bool> diagonal;
        for (Index p = 0; p < n; ++p) {
            for (Index q = 0; q <= p; ++q) {
                labels.push_back(orbitals.labels[static_cast<std::size_t>(p)] ^
                                 orbitals.labels[static_cast<std::size_t>(q)]);
                diagonal.push_back(p == q);
            }
        }
        const std::size_t pairs = labels.size();
        linalg::Vector<R> unique(rdm::triangle_length(static_cast<Index>(pairs)));
        Dyadic number;
        Index position = 0;
        for (std::size_t i = 0; i < pairs; ++i) {
            for (std::size_t j = 0; j <= i; ++j, ++position) {
                R value = number.value<R>() / R(8);
                if (diagonal[i] && diagonal[j]) {
                    value += R(1) / R(2);
                }
                if (labels[i] == labels[j]) {
                    unique(position) = value;
                }
            }
        }
        return unique;
    }
};

} // namespace mahoqc::ci::testing

#endif
