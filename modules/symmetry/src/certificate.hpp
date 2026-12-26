#pragma once
#include "mahoqc/linalg/metric.hpp"
#include "shells.hpp"

namespace mahoqc::symmetry::detail {
template <RealScalar R> std::string diagnostic(Index rank, const R& defect, const R& bound) {
    return " rank=" + std::to_string(rank) + " defect=" + format_decimal(defect) +
           " gate=" + format_decimal(bound);
}
template <RealScalar R>
void within(const char* message, Index rank, const R& defect, const R& bound) {
    if (!(defect <= bound))
        require(false, message + diagnostic(rank, defect, bound));
}
template <RealScalar R> void certified(const char* message, const R& defect, const R& bound) {
    if (!(defect <= bound))
        require(false, message + (" defect=" + format_decimal(defect)) +
                           " gate=" + format_decimal(bound));
}

// Test the retained transform that is returned, after its last correction, which acts from the
// right and may mix species and copies. Finite group: the common copy frame of every species
// (SYM-EQ-007). Linear molecules and atoms: every tested action, unit and generator keeps the
// columns of a species in their span. `functions` is the number K of AO functions.
template <RealScalar R>
void certify(const Adaptation<R>& a, const PointGroup<R>& g, const SpeciesSet<R>& catalogue,
             Index functions) {
    const Index rank = a.retained.rows();
    for (std::size_t t = 0; t < a.blocks.size(); ++t) {
        const auto& block = a.blocks[t];
        const Index copies = block.copies, width = block.dimension * copies;
        if (!width)
            continue;
        const auto v = columns(a.retained, block.offset, width);
        const R root = math::sqrt(number<R>(width));
        if (g.continuous) {
            const R limit = math::max(gate<R>(functions), a.invariance);
            for (const auto& [action, scale] : a.checks) {
                auto image = mm(action, v);
                const auto within = mm(v, image, true);
                certified("Species closure failure",
                          frob(difference(std::move(image), mm(v, within))),
                          R(limit * number<R>(scale) * root));
            }
            continue;
        }
        const auto& model = catalogue.species[t].members.front();
        const bool pair = catalogue.species[t].members.size() == 2;
        const Index d = model.degree, order = std::ssize(g.operations);
        const R limit = math::max(gate<R>(std::max(functions, order)), a.invariance);
        for (Index h = 0; h < order; ++h) {
            auto residual = mm(a.checks[slot(h)].first, v);
            for (Index j = 0; j < block.dimension; ++j)
                for (Index i = 0; i < block.dimension; ++i) {
                    Entry<R> z = model.matrices[slot(pair ? h : h * d * d + j * d + i)];
                    R coeff = pair && i != j ? (i ? z.imag : R(-z.imag)) : z.real;
                    for (Index c = 0; c < copies; ++c)
                        for (Index u = 0; u < rank; ++u)
                            residual(u, j * copies + c) -= coeff * v(u, i * copies + c);
                }
            certified("Partner transfer failure", frob(residual), R(limit * root));
        }
    }
}

// The last stage of adapt, apart so that a test can give it transforms that the stages before it
// do not return. Input: frame, blocks, checks, limits and the retained transform as built. The
// rows of a copy are images under actions that are orthogonal only to the invariance limit, so
// that the transform is corrected first. Its metric is one: its limits hold no condition number.
template <RealScalar R>
void complete(Adaptation<R>& out, const PointGroup<R>& g, const SpeciesSet<R>& catalogue,
              const Matrix<R>& s) {
    const Index rank = out.retained.rows();
    const auto unit = eye<R>(rank);
    const R target = gate<R>(rank) / R(2);
    const auto gram = [&] { return frob(difference(mm(out.retained, out.retained, true), unit)); };
    if (gram() > target)
        out.retained =
            std::move(linalg::orthonormalize<R>(unit, std::move(out.retained), target).vectors);
    certify(out, g, catalogue, s.rows());
    within("Adapted retained metric failure", rank, gram(), gate<R>(s.rows()));
    out.coefficients = mm(out.frame, out.retained);
    const auto image = linalg::multiply_accurate<R>(s, out.coefficients);
    out.metric_defect = frob(difference(mm(out.coefficients, image, true), unit));
    within("Adapted metric failure", rank, out.metric_defect, out.metric);
}
} // namespace mahoqc::symmetry::detail
