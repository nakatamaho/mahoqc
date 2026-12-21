#ifndef MAHOQC_CI_GENERATORS_HPP
#define MAHOQC_CI_GENERATORS_HPP

#include "reference.hpp"

namespace mahoqc::ci::detail {

template <RealScalar R> R level_square(const OrbitalLevel<R>& level, bool atomic) {
    const auto* atom = std::get_if<symmetry::AtomicSpecies>(&level.descriptor);
    const auto* line = std::get_if<symmetry::AxialSpecies>(&level.descriptor);
    consistent(atomic ? atom != nullptr : line != nullptr);
    const R degree = math::from_integer<R>(atomic ? atom->degree : line->frequency);
    return degree * (degree + R(atomic ? 1 : 0));
}

// CI-EQ-009. Check the raw projection before imposing skew symmetry. In
// particular, a rotation between equivalent copies can preserve the square.
template <RealScalar R>
void check_generators(AngularRoute<R>& route, const std::vector<OrbitalLevel<R>>& levels) {
    const auto check = [&](const char* name, Index level, const R& sum) {
        const R norm = math::sqrt(sum);
        if (!(norm <= route.allowance))
            throw Error(ErrorKind::numerical_failure,
                        std::string("ci: generator ") + name + " level " + std::to_string(level) +
                            " defect=" + format_decimal(norm) +
                            " limit=" + format_decimal(route.allowance));
        route.defect = math::max(route.defect, norm);
    };
    for (auto& gen : route.generators) {
        auto& a = gen.matrix;
        for (const auto& level : levels) {
            if (!level.active_column)
                continue;
            const Index first = *level.active_column, end = first + level.rotation.columns();
            R symmetric(0), off(0);
            for (Index j = first; j < end; ++j)
                for (Index i = 0; i < a.rows(); ++i) {
                    const R part = (a(i, j) + a(j, i)) / 2;
                    symmetric += part * part;
                    if (i < first || i >= end)
                        off += a(i, j) * a(i, j);
                }
            check("symmetric part", level.original, symmetric);
            check("off-level", level.original, off);
        }
        for (Index j = 0; j < a.columns(); ++j) {
            a(j, j) = 0;
            for (Index i = j + 1; i < a.rows(); ++i) {
                a(i, j) = (a(i, j) - a(j, i)) / 2;
                a(j, i) = -a(i, j);
            }
        }
    }
    for (const auto& level : levels) {
        if (!level.active_column)
            continue;
        const Index first = *level.active_column, end = first + level.rotation.columns();
        const R target = level_square(level, route.atomic);
        R sum(0);
        for (Index j = first; j < end; ++j)
            for (Index i = first; i < end; ++i) {
                R error = i == j ? target : R(0);
                for (const auto& g : route.generators)
                    for (Index p = first; p < end; ++p)
                        error += g.matrix(i, p) * g.matrix(p, j);
                sum += error * error;
            }
        check(route.atomic ? "atomic square" : "axial square", level.original, sum);
    }
}

// CI-EQ-008, CI-EQ-116. The M4 masks encode sign flips in parent x,y,z
// order (high bit first). Catalogue codes instead number the generators.
template <RealScalar R>
AngularRoute<R> generators(const ReferenceSymmetry<R>& sym, const OrbitalPartition<R>& part) {
    using enum linalg::Transpose;
    AngularRoute<R> route;
    route.atomic = sym.group.name == "O(3)";
    route.inversion = sym.group.name != "Cinfv";
    consistent(sym.group.continuous && part.blocking.sign_masks &&
               (route.atomic || !route.inversion || sym.group.name == "Dinfh"));
    for (std::size_t b = 0; b < part.blocking.generators.size(); ++b) {
        const Index op = part.blocking.generators[b];
        const int mask = part.blocking.operations.at(static_cast<std::size_t>(op)).normal_sign;
        for (std::size_t i = 0; i < 3; ++i)
            if (mask & (4 >> i))
                route.coordinate_codes[i] |= LabelCode{1} << b;
    }
    for (const auto& level : part.levels)
        if (level.active_column)
            route.omega = math::max(route.omega, level_square(level, route.atomic));
    const R scale = math::max(R(1), route.omega);
    route.tolerance = 8 * math::sqrt(scalar_traits<R>::epsilon()) * scale;
    route.allowance = allowance<R>(sym.adapted.frame.columns()) * scale;
    const auto& c = part.active;
    linalg::Matrix<R> sc(c.rows(), c.columns()), image(c.rows(), c.columns());
    linalg::multiply(none, none, R(1), sym.overlap, c, R(0), sc);
    for (std::size_t k = route.atomic ? 0U : 2U; k < 3; ++k) {
        const auto t = symmetry::rotation_derivative(sym.basis, sym.group.axes[k]);
        linalg::Matrix<R> a(c.columns(), c.columns());
        linalg::multiply(none, none, R(1), t, c, R(0), image);
        linalg::multiply(transpose, none, R(1), sc, image, R(0), a);
        const auto& codes = route.coordinate_codes;
        route.generators.push_back({k, codes[(k + 1) % 3] ^ codes[(k + 2) % 3], std::move(a)});
    }
    check_generators(route, part.levels);
    return route;
}
} // namespace mahoqc::ci::detail
#endif
