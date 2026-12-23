#ifndef MAHOQC_CI_TESTS_CALIBRATION_HPP
#define MAHOQC_CI_TESTS_CALIBRATION_HPP

// Cases, vectors and guarded observations shared by the calibrations of the
// rounding checks (docs/verification/rdm.md).

#include "density_reference.hpp"

#include "mahoqc/core/decimal.hpp"

#include <optional>
#include <stdexcept>
#include <string>

namespace mahoqc::ci::testing {

struct Item {
    std::string name;
    Index regime;
    ActiveOrbitals orbitals;
    Index alpha, beta;
    Model model;
};

inline ActiveOrbitals orbitals(Index closed, Index open, Index rest, bool labels) {
    ActiveOrbitals result;
    const Index n = closed + open + rest;
    for (Index p = 0; p < n; ++p) {
        result.classes.push_back(closed + open == 0  ? OrbitalClass::active
                                 : p < closed        ? OrbitalClass::closed
                                 : p < closed + open ? OrbitalClass::open
                                                     : OrbitalClass::virtual_orbital);
        result.labels.push_back(labels ? static_cast<LabelCode>(p % 4) : 0);
    }
    result.label_order = labels ? std::vector<LabelCode>{0, 1, 2, 3} : std::vector<LabelCode>{0};
    return result;
}

// An observation that is not finite stops the calibration: a later maximum
// could hide it, and a check without a limit would never report it.
template <RealScalar R> const R& finite(const R& value, const std::string& what) {
    if (!math::is_finite(value)) {
        throw std::runtime_error(what + " is not finite");
    }
    return value;
}

// max(1, |M|_F / sqrt(d)) from the sum of the squared elements.
template <RealScalar R> R condition_scale(const R& square, Index dimension) {
    if (!(finite<R>(square, "a squared norm") >= R(0))) {
        throw std::runtime_error("a squared norm is negative");
    }
    const R scale = math::sqrt(R(square / math::from_integer<R>(dimension)));
    return math::max(R(1), finite<R>(scale, "the scale of a condition matrix"));
}

// max(0, -lowest) / scale.
template <RealScalar R> R eigenvalue_defect(const std::optional<R>& lowest, const R& scale) {
    if (!lowest) {
        throw std::runtime_error("a condition matrix has no eigenvalue");
    }
    const R ratio = -finite<R>(*lowest, "a lowest eigenvalue") / scale;
    return math::max(R(0), finite<R>(ratio, "a lowest eigenvalue divided by its scale"));
}

// The planned vector, normalized in the type under test.
template <RealScalar R> linalg::Vector<R> planned_vector(const CiSpace& ci, bool decaying) {
    const Index alpha = ci.alpha().electrons(), beta = ci.beta().electrons();
    linalg::Vector<R> column(ci.dimension());
    const Index n = ci.alpha().orbital_count();
    Dyadic number;
    const auto patterns = determinants(ci);
    Index least = 2 * n, reference = 0;
    for (Index i = 0; i < column.size(); ++i) {
        column(i) = number.value<R>();
        const auto pattern = patterns[static_cast<std::size_t>(i)];
        const Pattern low = ((Pattern{1} << alpha) - 1) | (((Pattern{1} << beta) - 1) << n);
        const Index level = std::popcount(pattern & ~low);
        for (Index l = 0; decaying && l < level; ++l) {
            column(i) /= R(8);
        }
        if (level < least) {
            least = level;
            reference = i;
        }
    }
    if (decaying) {
        column(reference) = R(1);
    }
    // Summed from small to large blocks of terms would hide nothing: the
    // rounding of the norm belongs to a clean state.
    R square(0);
    for (Index i = 0; i < column.size(); ++i) {
        square += column(i) * column(i);
    }
    const R norm = math::sqrt(square);
    for (Index i = 0; i < column.size(); ++i) {
        column(i) /= norm;
    }
    return column;
}

template <RealScalar R> void shift(rdm::DensityMatrix<R>& density) {
    for (Index k = 0; k <= density.order(); ++k) {
        const auto block = density.block(k);
        for (Index i = 0; i + 1 < block.size(); ++i) {
            block(i) = block(i + 1);
        }
        if (block.size() > 0) {
            block(block.size() - 1) = R(0);
        }
    }
}

template <RealScalar R>
rdm::DensityMatrix<R> faulty(const CiSpace& space, const std::vector<Pattern>& patterns,
                             const std::vector<R>& values, Index order, const Fault& fault) {
    const auto& active = space.alpha().orbitals();
    rdm::DensityMatrix<R> density(order, space.alpha().orbital_count(),
                                  {space.alpha().electrons(), space.beta().electrons()},
                                  active.labels);
    for (Index k = 0; k <= order; ++k) {
        const auto block = reference_block<R>(patterns, values, active, order, k, fault);
        for (Index i = 0; i < density.block(k).size(); ++i) {
            density.block(k)(i) = block[static_cast<std::size_t>(i)];
        }
    }
    return density;
}

struct Strings {
    StringSpace alpha, beta;
    CiSpace space;
    explicit Strings(const Item& item)
        : alpha(item.orbitals, item.alpha), beta(item.orbitals, item.beta),
          space(alpha, beta, item.model, item.alpha - item.beta, 0) {}
    Strings(const Strings&) = delete;
    Strings& operator=(const Strings&) = delete;
};

template <RealScalar R> std::string short_text(const R& value) {
    std::string text = format_decimal(value);
    const auto exponent = text.find('e');
    return text.substr(0, std::min<std::size_t>(exponent, 6)) +
           (exponent == std::string::npos ? "" : text.substr(exponent));
}

} // namespace mahoqc::ci::testing

#endif
