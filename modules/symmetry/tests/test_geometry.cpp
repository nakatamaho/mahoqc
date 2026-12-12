// SYM-EQ-001: composition of restricted actions, and arithmetic holdouts.
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/symmetry/geometry.hpp"
#include <algorithm>
#include <iostream>
#include <stdexcept>

namespace {
using namespace mahoqc;
using namespace mahoqc::symmetry;
void check(bool ok) {
    if (!ok)
        throw std::runtime_error("Geometry certificate failed");
}

template <RealScalar Real> void nested() {
    io::SystemInput<Real> input;
    input.multiplicity = 2;
    input.geometry.atoms = {{"H", {-1, -2, -2}}, {"He", {1, 2, 2}}};
    const auto mol = mahoqc::system::make_molecule(input);
    const auto parent = detect(mol);
    const auto finite = select_subgroup(parent, std::string("C2v"));
    // A finite line action need not originate in the continuous sign list.
    auto line = finite;
    line.sign_masks = false;
    for (auto& op : line.operations)
        op.normal_sign = 1;
    const auto mirror = select_subgroup(line, Indices{1});
    check(mirror.name == "Cs" && mirror.products[1][1] == 0);
    for (const Subgroup& request :
         {Subgroup{std::string("C1")}, Subgroup{std::string("Cs")}, Subgroup{Indices{1}}}) {
        for (int fault : {0, 1, 2, 3, 4, 5, 6}) {
            auto stale = fault ? finite : parent;
            stale.continuous = false;
            if (fault == 1)
                stale.products.front().clear();
            if (fault == 2)
                stale.products.back().back() = -1;
            if (fault == 3)
                stale.products.back().back() = 1;
            if (fault == 4)
                for (auto& op : stale.operations)
                    op.permutation = {0, 0}; // Idempotent but not a permutation.
            if (fault == 5)
                stale.operations.front().permutation = {1, 0};
            if (fault == 6)
                stale.operations.back().permutation = {1, 1};
            try {
                (void)select_subgroup(stale, request);
                check(false);
            } catch (const Error& error) {
                check(error.kind() == ErrorKind::invalid_input);
            }
        }
    }
    check(parent.continuous && parent.name == "Cinfv" && !finite.continuous && finite.sign_masks);
    for (const Subgroup& choice :
         {Subgroup{std::string("Cs")}, Subgroup{Indices{1}}, Subgroup{std::string("C2")}}) {
        const auto child = select_subgroup(finite, choice);
        check(child.operations.size() == 2 && child.site_count == 2 && child.rank == 1 &&
              child.radius == parent.radius && child.distance == parent.distance &&
              child.center == parent.center);
        for (const auto& op : child.operations) {
            check(op.permutation == Indices{0, 1});
            check(
                std::any_of(finite.operations.begin(), finite.operations.end(), [&](const auto& a) {
                    return op.matrix == a.matrix && op.permutation == a.permutation;
                }));
        }
        check(select_subgroup(child, Indices{}).operations.size() == 1);
    }
    try {
        (void)select_subgroup(finite, std::string("Ci"));
    } catch (const Error& error) {
        check(error.kind() == ErrorKind::invalid_input);
        return;
    }
    check(false);
}

template <RealScalar Real> void holdout() {
    nested<Real>();
    const Real e = scalar_traits<Real>::epsilon();
    const Real root = math::sqrt(e);
    const Real thin = Real(128) * root * math::sqrt(root);
    for (Index count : {4, 5, 6}) {
        io::SystemInput<Real> input;
        const Real h = count == 4 ? thin : Real(1);
        // A tilted half-turn swaps each pair. Neither a principal-axis
        // permutation nor reflection of just one pair preserves the cloud.
        const auto pair = [&](const std::string& element, Real x, Real y, Real z) {
            for (int sign : {1, -1}) {
                const Real u = Real(sign) * x, v = Real(sign) * y;
                input.geometry.atoms.push_back(
                    {element,
                     {u + Real(2) * (v - z), Real(2) * (u + z) + v, Real(2) * (u - v) - z}});
            }
        };
        pair("H", 3, 0, h);
        pair("C", 1, 3, -h);
        if (count == 5)
            input.geometry.atoms.push_back({"He", {0, 0, 0}});
        if (count == 6)
            pair("O", 2, -1, 2);
        const auto group = detect(mahoqc::system::make_molecule(input));
        check(group.name == "C2" && group.operations.size() == 2);
        Real frame = 0;
        for (Index i = 0; i < 3; ++i)
            for (Index j = 0; j < 3; ++j) {
                Real value = i == j ? -1 : 0;
                for (const auto& axis : group.axes)
                    value += axis[static_cast<std::size_t>(i)] * axis[static_cast<std::size_t>(j)];
                frame += value * value;
            }
        const auto ratio = [&](const Real& value, Index q) {
            const Real qe = math::from_integer<Real>(q) * e;
            const Real normalized = value * (Real(1) - qe) / qe;
            check(normalized <= Real(32));
            return format_decimal(normalized);
        };
        std::cout << "holdout " << scalar_traits<Real>::precision() << ' ' << count << ' '
                  << ratio(group.product_defect, 3) << ' ' << ratio(math::sqrt(frame), 3) << ' '
                  << ratio(group.svd_defect, count) << ' ' << ratio(group.projector_defect, count)
                  << ' ' << format_decimal(group.span_gap) << ' '
                  << format_decimal(group.projector_gap) << '\n';
    }
}
} // namespace
int main(int argc, char** argv) {
    using namespace mahoqc;
    establish_numerical_context({argc > 1 ? std::stol(argv[1]) : 256});
    if (argc == 1) {
        holdout<Binary32>();
        holdout<Binary64>();
#ifdef MAHOQC_ENABLE_BINARY128
        holdout<Binary128>();
#endif
    }
#ifdef MAHOQC_ENABLE_MPFR
    holdout<MultiPrecision>();
#endif
}
