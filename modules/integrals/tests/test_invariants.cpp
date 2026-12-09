// Tests of compute_integrals and of the invariants of docs/verification/
// integrals.md, "Invariants", for every enabled real type:
//
//   - every element of the repulsion tensor is written: the positions that
//     detail::for_each_quartet_position enumerates for the canonical quartets
//     of detail::canonical_quartets (the functions compute_integrals uses to
//     copy the blocks) are compared with all K^4 offsets, for bases of one to
//     four shells with mixed function counts, including repeated shells and
//     quartets with i = j, k = l, or ij = kl: every offset occurs, and the
//     positions of different canonical quartets are disjoint;
//   - for a water-like molecule in the plane x = 0 with a d shell on the
//     oxygen atom, a p shell on one hydrogen atom, and an s shell on the
//     other (many integrals vanish by symmetry), compute_integrals in
//     both kinds: every element agrees with the references of the whole basis
//     in the data file (contractions of oracle-3 values formed by
//     tools/reference/integrals-test-values.py) within its tolerance, so that
//     a position missed by the copying could not pass even where its value
//     is zero (compute_integrals also refuses a NaN left by its fill); S, T,
//     V are exactly symmetric and the repulsion tensor exactly invariant
//     under the eight permutations of ERI-EQ-005; S has a unit diagonal in
//     both kinds (GBS-EQ-018) and the solid-harmonic diagonal block of each
//     shell is the identity, within the tolerance of each element; for the
//     s and p functions the Cartesian and the solid-harmonic integrals are
//     equal up to the permutation x, y, z -> x, z, y within the sum of their
//     tolerances; S and T are
//     positive definite (smallest eigenvalue by linalg::symmetric_eigen
//     positive); the K^2 x K^2 matrix of repulsion integrals is positive
//     semidefinite (ERI-EQ-108) within the bound below; the Cauchy-Schwarz
//     inequality holds element by element within the tolerances;
//   - the analytic special cases for one normalized s primitive of exponent
//     xi = 0.8125 on a nucleus of charge Z = 1: S = 1, T = 3 xi/2,
//     V = -2 Z sqrt(2 xi/pi), (ss|ss) = 2 sqrt(xi/pi), in both kinds.
//
// Tolerances (floating-point plus algorithmic): those of reference_support.hpp
// for each element, with the data of the bound evaluator in the data file.
// The bound for the smallest eigenvalue of the repulsion matrix M follows
// from Weyl's inequality: the computed M differs from the exact one by at
// most ||E||_F, with E the tolerances of the elements, and the eigenvalues of
// the computed M by the back end by at most n eps_p ||M||_F (backward
// stability of the symmetric eigensolver, n = K^2), so
// lambda_min >= -(||E||_F + n eps_p ||M||_F). The closed forms of the
// analytic cases are evaluated in Real with at most four roundings and pi
// correct to eps_p, which adds 5 eps_p of their value to the tolerance.
// Positions 1.4375 etc. are dyadic, exact in every type.

#include "mahoqc/basis/basis_input.hpp"
#include "mahoqc/basis/basis_set.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/integrals/integrals.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/linalg/vector.hpp"
#include "reference_support.hpp"
#include "test_support.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <string>
#include <type_traits>
#include <vector>

namespace {

using mahoqc::Index;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
namespace basis = mahoqc::basis;
namespace integrals = mahoqc::integrals;
namespace linalg = mahoqc::linalg;
namespace math = mahoqc::math;
namespace test = mahoqc::test;
using basis::FunctionKind;

std::string data_path;

// ---------------------------------------------------------------------------
// Positions of the canonical quartets.

void test_positions() {
    const std::vector<std::vector<Index>> bases{
        {1}, {3}, {1, 3}, {3, 3}, {6, 1, 3}, {3, 3, 1, 6}, {1, 1, 1, 1}, {10, 3}};
    for (const std::vector<Index>& counts : bases) {
        const Index shells = static_cast<Index>(counts.size());
        std::vector<Index> first{0};
        for (const Index count : counts) {
            first.push_back(first.back() + count);
        }
        const Index k = first.back();
        const Index size = k * k * k * k;
        std::vector<Index> owner(static_cast<std::size_t>(size), -1);
        bool disjoint = true;
        bool in_range = true;
        Index quartet_index = 0;
        for (const std::array<Index, 4>& quartet : integrals::detail::canonical_quartets(shells)) {
            integrals::detail::QuartetShape shape;
            Index elements = 1;
            for (std::size_t s = 0; s < 4; ++s) {
                shape.shell[s] = quartet[s];
                shape.first[s] = first[static_cast<std::size_t>(quartet[s])];
                shape.count[s] = counts[static_cast<std::size_t>(quartet[s])];
                elements *= shape.count[s];
            }
            integrals::detail::for_each_quartet_position(k, shape, [&](Index offset, Index element) {
                if (offset < 0 || offset >= size || element < 0 || element >= elements) {
                    in_range = false;
                    return;
                }
                Index& slot = owner[static_cast<std::size_t>(offset)];
                if (slot != -1 && slot != quartet_index) {
                    disjoint = false;
                }
                slot = quartet_index;
            });
            ++quartet_index;
        }
        MAHOQC_CHECK(in_range);
        MAHOQC_CHECK(disjoint);
        bool complete = true;
        for (const Index slot : owner) {
            complete = complete && slot != -1;
        }
        MAHOQC_CHECK(complete);
        // The quartets with ij >= kl: n_pairs (n_pairs + 1)/2.
        const Index pairs = shells * (shells + 1) / 2;
        MAHOQC_CHECK(quartet_index == pairs * (pairs + 1) / 2);
    }
}

// ---------------------------------------------------------------------------
// The whole bases of the data file.

struct ShellText {
    int angular_momentum = 0;
    std::string center;
    std::vector<std::string> exponents;
    std::vector<std::string> coefficients;
};

struct BasisSetText {
    std::string nuclei;
    std::vector<std::string> shells;
};

struct DataFile {
    std::vector<std::vector<std::string>> lines;
    test::Geometry geometry;
    std::map<std::string, ShellText> shells;
    std::map<std::string, BasisSetText> sets;
};

DataFile read_data() {
    DataFile data;
    data.lines = test::read_data_lines(data_path);
    data.geometry.read(data.lines);
    for (const std::vector<std::string>& words : data.lines) {
        if (words[0] == "shell") {
            ShellText text;
            text.angular_momentum = static_cast<int>(test::to_integer(words[2]));
            text.center = words[3];
            const std::int64_t count = test::to_integer(words[4]);
            for (std::int64_t g = 0; g < count; ++g) {
                text.exponents.push_back(words[5 + 2 * static_cast<std::size_t>(g)]);
                text.coefficients.push_back(words[6 + 2 * static_cast<std::size_t>(g)]);
            }
            data.shells[words[1]] = text;
        } else if (words[0] == "basisset") {
            BasisSetText set;
            set.nuclei = words[2];
            const std::int64_t count = test::to_integer(words[3]);
            for (std::int64_t s = 0; s < count; ++s) {
                set.shells.push_back(words[4 + static_cast<std::size_t>(s)]);
            }
            data.sets[words[1]] = set;
        }
    }
    return data;
}

// The integrals of a whole basis with the tolerance of every element.
template <RealScalar Real> struct Computed {
    mahoqc::system::Molecule<Real> molecule;
    basis::BasisSet<Real> set;
    integrals::IntegralResult<Real> result;
    // Tolerances by kind: "overlap", "kinetic", "nuclear" (K x K) and
    // "repulsion" (K^4), for "cartesian" and "spherical"; -1 where no
    // reference was read.
    std::map<std::string, std::vector<Real>> tolerances;
};

template <RealScalar Real>
basis::BasisSet<Real> make_basis(const DataFile& data, const BasisSetText& text,
                                 const mahoqc::system::Molecule<Real>& molecule) {
    const std::vector<std::pair<std::int64_t, std::string>>& nuclei = data.geometry.nuclei.at(text.nuclei);
    basis::BasisInput input;
    input.functions = FunctionKind::both;
    for (std::size_t s = 0; s < text.shells.size(); ++s) {
        const ShellText& shell_text = data.shells.at(text.shells[s]);
        basis::ShellInput shell;
        for (std::size_t atom = 0; atom < nuclei.size(); ++atom) {
            if (nuclei[atom].second == shell_text.center) {
                shell.atom = static_cast<std::int64_t>(atom);
            }
        }
        shell.angular_momentum = shell_text.angular_momentum;
        shell.exponents = shell_text.exponents;
        shell.coefficients = shell_text.coefficients;
        shell.location = "basis.shells[" + std::to_string(s) + "]";
        input.shells.push_back(shell);
    }
    return basis::detail::make_basis_set(molecule, input, {});
}

template <RealScalar Real>
const linalg::Matrix<Real>& one_electron_matrix(const integrals::IntegralSet<Real>& set,
                                                const std::string& kind) {
    if (kind == "overlap") {
        return set.one_electron.overlap;
    }
    if (kind == "kinetic") {
        return set.one_electron.kinetic_energy;
    }
    return set.one_electron.nuclear_attraction;
}

// Computes the integrals of the basis `name` and reads the tolerance of every
// element from the IEEE table of the data file (the bound data do not depend
// on the type); with `values`, also compares every element with its
// reference (40 digits, enough for the IEEE types only).
template <RealScalar Real>
Computed<Real> compute_and_compare(const DataFile& data, const std::string& name, bool values) {
    const BasisSetText& text = data.sets.at(name);
    Computed<Real> out{test::make_test_molecule<Real>(data.geometry.nuclei_with_positions(text.nuclei)),
                       basis::BasisSet<Real>(make_basis<Real>(
                           data, text, test::make_test_molecule<Real>(
                                           data.geometry.nuclei_with_positions(text.nuclei)))),
                       {},
                       {}};
    out.result = integrals::compute_integrals(out.molecule, out.set);
    std::map<std::string, std::size_t> position;
    for (std::size_t s = 0; s < text.shells.size(); ++s) {
        position[text.shells[s]] = s;
    }
    const Real minus_one = Real(-1);
    for (const FunctionKind kind : {FunctionKind::cartesian, FunctionKind::spherical}) {
        const std::string functions = kind == FunctionKind::cartesian ? "cartesian" : "spherical";
        const Index k = out.set.function_count(kind);
        for (const std::string one : {"overlap", "kinetic", "nuclear"}) {
            out.tolerances[one + " " + functions].assign(static_cast<std::size_t>(k * k), minus_one);
        }
        out.tolerances["repulsion " + functions].assign(static_cast<std::size_t>(k * k * k * k), minus_one);
    }

    test::ErrorStatistics<Real> statistics;
    statistics.label = "whole basis " + name;
    bool active = false;
    std::array<std::size_t, 4> shell{};
    std::int64_t combinations = 1;
    Real gamma_cartesian = Real(1);
    Real gamma_spherical = Real(1);
    std::int64_t compared = 0;
    for (const std::vector<std::string>& words : data.lines) {
        if (words[0] == "block") {
            active = false;
            if (words[1] != "ieee") {
                continue;
            }
            const bool one = words[2] == "one";
            const std::size_t count = one ? 2 : 4;
            active = true;
            for (std::size_t s = 0; s < count; ++s) {
                const std::string& id = words[3 + s];
                const std::map<std::string, std::size_t>::const_iterator found = position.find(id);
                if (found == position.end()) {
                    active = false;
                    break;
                }
                shell[s] = found->second;
            }
            if (one && active && words[5] != text.nuclei) {
                active = false;
            }
            if (active) {
                const std::size_t after = one ? 6 : 7;
                combinations = test::to_integer(words[after + 1]);
                gamma_cartesian = test::reference_value<Real>(words[after + 2]);
                gamma_spherical = test::reference_value<Real>(words[after + 3]);
            }
            continue;
        }
        if (words[0] != "element" || !active) {
            continue;
        }
        const bool four = words[1] == "repulsion";
        const FunctionKind kind = words[2] == "cartesian" ? FunctionKind::cartesian : FunctionKind::spherical;
        const integrals::IntegralSet<Real>& set =
            kind == FunctionKind::cartesian ? out.result.cartesian : out.result.spherical;
        const Index k = out.set.function_count(kind);
        const std::size_t indices = four ? 4 : 2;
        std::array<Index, 4> f{};
        for (std::size_t s = 0; s < indices; ++s) {
            f[s] = out.set.first_function(static_cast<Index>(shell[s]), kind) + test::to_integer(words[3 + s]);
        }
        const std::size_t value_at = 3 + indices;
        const Real reference = test::reference_value<Real>(words[value_at]);
        const test::Bound<Real> bound = test::read_bound<Real>(words, value_at + 1);
        const Real allowed = test::tolerance(bound, reference, combinations,
                                             kind == FunctionKind::cartesian ? gamma_cartesian : gamma_spherical);
        std::vector<Real>& tolerances = out.tolerances[words[1] + " " + words[2]];
        Real computed = Real(0);
        if (four) {
            computed = set.electron_repulsion(f[0], f[1], f[2], f[3]);
            const std::array<std::array<Index, 4>, 8> permutations{{{f[0], f[1], f[2], f[3]},
                                                                    {f[1], f[0], f[2], f[3]},
                                                                    {f[0], f[1], f[3], f[2]},
                                                                    {f[1], f[0], f[3], f[2]},
                                                                    {f[2], f[3], f[0], f[1]},
                                                                    {f[3], f[2], f[0], f[1]},
                                                                    {f[2], f[3], f[1], f[0]},
                                                                    {f[3], f[2], f[1], f[0]}}};
            for (const std::array<Index, 4>& g : permutations) {
                tolerances[static_cast<std::size_t>(g[0] + k * (g[1] + k * (g[2] + k * g[3])))] = allowed;
            }
        } else {
            computed = one_electron_matrix(set, words[1])(f[0], f[1]);
            tolerances[static_cast<std::size_t>(f[0] + k * f[1])] = allowed;
            tolerances[static_cast<std::size_t>(f[1] + k * f[0])] = allowed;
        }
        if (!values) {
            continue; // the bounds only: the values have 40 digits
        }
        const Real difference = computed - reference;
        const Real error = math::abs(difference);
        const bool within = error <= allowed;
        MAHOQC_CHECK(within);
        if (!within) {
            std::cerr << "    basis " << name << ": computed " << mahoqc::format_decimal(computed) << ", element:";
            for (const std::string& word : words) {
                std::cerr << " " << word;
            }
            std::cerr << "\n";
        }
        statistics.add(computed, reference, bound, allowed);
        ++compared;
    }
    // Every element has a reference (the blocks cover the matrices and the
    // tensor through their symmetric positions).
    for (const auto& [key, tolerances] : out.tolerances) {
        bool covered = true;
        for (const Real& value : tolerances) {
            covered = covered && value >= Real(0);
        }
        MAHOQC_CHECK(covered);
        if (!covered) {
            std::cerr << "    basis " << name << ": elements of " << key << " without reference\n";
        }
    }
    if (values) {
        MAHOQC_CHECK(compared > 0);
        statistics.print(std::cerr);
    }
    return out;
}

template <RealScalar Real> Real smallest_eigenvalue(const Real* data, Index n) {
    linalg::Matrix<Real> matrix(n, n);
    for (Index column = 0; column < n; ++column) {
        for (Index row = 0; row < n; ++row) {
            matrix(row, column) = data[row + n * column];
        }
    }
    linalg::Vector<Real> eigenvalues(n);
    linalg::symmetric_eigen(matrix.view(), eigenvalues.view());
    Real smallest = eigenvalues(0);
    for (Index k = 1; k < n; ++k) {
        smallest = math::min(smallest, eigenvalues(k));
    }
    return smallest;
}

template <RealScalar Real> void test_water(std::type_identity<Real>) {
    if (test::reference_table<Real>() != "ieee") {
        std::cerr << "[" << scalar_traits<Real>::name << "] the whole-basis values are compared in the IEEE "
                     "types only; the invariants use the bounds of the data file\n";
    }
    const DataFile data = read_data();
    const bool with_references = test::reference_table<Real>() == "ieee";
    Computed<Real> computed = compute_and_compare<Real>(data, "W", with_references);

    const Real eps = test::unit_roundoff<Real>();
    for (const FunctionKind kind : {FunctionKind::cartesian, FunctionKind::spherical}) {
        const std::string functions = kind == FunctionKind::cartesian ? "cartesian" : "spherical";
        const integrals::IntegralSet<Real>& set =
            kind == FunctionKind::cartesian ? computed.result.cartesian : computed.result.spherical;
        const Index k = computed.set.function_count(kind);
        // Exact symmetry and finiteness.
        bool symmetric = true;
        bool finite = true;
        for (const std::string one : {"overlap", "kinetic", "nuclear"}) {
            const linalg::Matrix<Real>& matrix = one_electron_matrix(set, one);
            for (Index nu = 0; nu < k; ++nu) {
                for (Index mu = 0; mu < k; ++mu) {
                    symmetric = symmetric && test::same_representation(matrix(mu, nu), matrix(nu, mu));
                    finite = finite && math::is_finite(matrix(mu, nu));
                }
            }
        }
        const linalg::Tensor4<Real>& eri = set.electron_repulsion;
        for (Index d = 0; d < k; ++d) {
            for (Index c = 0; c < k; ++c) {
                for (Index b = 0; b < k; ++b) {
                    for (Index a = 0; a < k; ++a) {
                        const Real& value = eri(a, b, c, d);
                        finite = finite && math::is_finite(value);
                        symmetric = symmetric && test::same_representation(value, eri(b, a, c, d)) &&
                                    test::same_representation(value, eri(a, b, d, c)) &&
                                    test::same_representation(value, eri(c, d, a, b));
                    }
                }
            }
        }
        MAHOQC_CHECK(symmetric);
        MAHOQC_CHECK(finite);

        // Positive definiteness of S and T.
        const Real smallest_overlap = smallest_eigenvalue(set.one_electron.overlap.data(), k);
        const Real smallest_kinetic = smallest_eigenvalue(set.one_electron.kinetic_energy.data(), k);
        MAHOQC_CHECK(smallest_overlap > Real(0));
        MAHOQC_CHECK(smallest_kinetic > Real(0));

        const std::vector<Real>& overlap_tolerance = computed.tolerances.at("overlap " + functions);
        const std::vector<Real>& eri_tolerance = computed.tolerances.at("repulsion " + functions);
        // Unit diagonal; for solid harmonics the identity in each diagonal
        // block.
        const std::vector<basis::Shell<Real>>& shells = computed.set.shells();
        for (std::size_t s = 0; s < shells.size(); ++s) {
            const Index first = computed.set.first_function(static_cast<Index>(s), kind);
            const Index count = kind == FunctionKind::cartesian ? basis::cartesian_count(shells[s].angular_momentum)
                                                                 : basis::spherical_count(shells[s].angular_momentum);
            for (Index q = 0; q < count; ++q) {
                for (Index p = 0; p < count; ++p) {
                    if (kind == FunctionKind::cartesian && p != q) {
                        continue;
                    }
                    const Real expected = Real(p == q ? 1 : 0);
                    const Real value = set.one_electron.overlap(first + p, first + q);
                    const Real difference = value - expected;
                    const Real error = math::abs(difference);
                    const bool within =
                        error <= overlap_tolerance[static_cast<std::size_t>((first + p) + k * (first + q))];
                    MAHOQC_CHECK(within);
                }
            }
        }
        // Positive semidefiniteness of the K^2 x K^2 repulsion matrix.
        Real tolerance_squares = Real(0);
        Real norm_squares = Real(0);
        for (Index e = 0; e < eri.size(); ++e) {
            const Real& t = eri_tolerance[static_cast<std::size_t>(e)];
            const Real t2 = t * t;
            tolerance_squares = tolerance_squares + t2;
            const Real v2 = eri.data()[e] * eri.data()[e];
            norm_squares = norm_squares + v2;
        }
        const Real smallest_eri = smallest_eigenvalue(eri.data(), k * k);
        const Real norm = math::sqrt(norm_squares);
        const Real perturbation = math::sqrt(tolerance_squares);
        const Real n = math::from_integer<Real>(k * k);
        const Real backward_scale = n * eps;
        const Real backward = backward_scale * norm;
        const Real bound = perturbation + backward;
        const Real negative_bound = -bound;
        MAHOQC_CHECK(smallest_eri >= negative_bound);
        std::cerr << "[" << scalar_traits<Real>::name << "] " << functions
                  << ": smallest eigenvalues S " << mahoqc::format_decimal(smallest_overlap) << ", T "
                  << mahoqc::format_decimal(smallest_kinetic) << ", repulsion matrix "
                  << mahoqc::format_decimal(smallest_eri) << " (bound -" << mahoqc::format_decimal(bound)
                  << ")\n";
        // Cauchy-Schwarz, element by element.
        bool cauchy_schwarz = true;
        for (Index d = 0; d < k; ++d) {
            for (Index c = 0; c < k; ++c) {
                for (Index b = 0; b < k; ++b) {
                    for (Index a = 0; a < k; ++a) {
                        const std::size_t ab = static_cast<std::size_t>(a + k * (b + k * (a + k * b)));
                        const std::size_t cd = static_cast<std::size_t>(c + k * (d + k * (c + k * d)));
                        const std::size_t abcd = static_cast<std::size_t>(a + k * (b + k * (c + k * d)));
                        const Real left_bound = eri(a, b, a, b) + eri_tolerance[ab];
                        const Real right_bound = eri(c, d, c, d) + eri_tolerance[cd];
                        const Real product = left_bound * right_bound;
                        const Real root = math::sqrt(product);
                        const Real limit = root + eri_tolerance[abcd];
                        cauchy_schwarz = cauchy_schwarz && math::abs(eri(a, b, c, d)) <= limit;
                    }
                }
            }
        }
        MAHOQC_CHECK(cauchy_schwarz);
    }

    // l <= 1: the Cartesian and solid-harmonic integrals of the s and p
    // functions are equal up to x, y, z -> x, z, y, within the sum of the two
    // tolerances: U^(0) and U^(1) are permutations with entries exactly 1, but
    // within a diagonal shell block the element (y, z) and (z, y) are separate
    // evaluations, and the copying keeps a different one of the two in each
    // kind (docs/design/integrals.md, "Shell blocks and symmetry").
    std::vector<std::pair<Index, Index>> map; // Cartesian index -> spherical index
    const std::vector<basis::Shell<Real>>& shells = computed.set.shells();
    for (std::size_t s = 0; s < shells.size(); ++s) {
        const int l = shells[s].angular_momentum;
        if (l > 1) {
            continue;
        }
        const Index cartesian = computed.set.first_function(static_cast<Index>(s), FunctionKind::cartesian);
        const Index spherical = computed.set.first_function(static_cast<Index>(s), FunctionKind::spherical);
        if (l == 0) {
            map.emplace_back(cartesian, spherical);
        } else {
            map.emplace_back(cartesian, spherical);         // x <-> m = 1
            map.emplace_back(cartesian + 1, spherical + 2); // y <-> m = -1
            map.emplace_back(cartesian + 2, spherical + 1); // z <-> m = 0
        }
    }
    bool equal = true;
    const integrals::IntegralSet<Real>& cartesian = computed.result.cartesian;
    const integrals::IntegralSet<Real>& spherical = computed.result.spherical;
    const Index kc = computed.set.function_count(FunctionKind::cartesian);
    const Index ks = computed.set.function_count(FunctionKind::spherical);
    auto close = [](const Real& left, const Real& right, const Real& tolerance) -> bool {
        const Real difference = left - right;
        return math::abs(difference) <= tolerance;
    };
    for (const auto& [c1, s1] : map) {
        for (const auto& [c2, s2] : map) {
            for (const std::string one : {"overlap", "kinetic", "nuclear"}) {
                const Real tolerance =
                    computed.tolerances.at(one + " cartesian")[static_cast<std::size_t>(c1 + kc * c2)] +
                    computed.tolerances.at(one + " spherical")[static_cast<std::size_t>(s1 + ks * s2)];
                equal = equal && close(one_electron_matrix(cartesian, one)(c1, c2),
                                       one_electron_matrix(spherical, one)(s1, s2), tolerance);
            }
            for (const auto& [c3, s3] : map) {
                for (const auto& [c4, s4] : map) {
                    const Real tolerance =
                        computed.tolerances.at("repulsion cartesian")[static_cast<std::size_t>(
                            c1 + kc * (c2 + kc * (c3 + kc * c4)))] +
                        computed.tolerances.at("repulsion spherical")[static_cast<std::size_t>(
                            s1 + ks * (s2 + ks * (s3 + ks * s4)))];
                    equal = equal && close(cartesian.electron_repulsion(c1, c2, c3, c4),
                                           spherical.electron_repulsion(s1, s2, s3, s4), tolerance);
                }
            }
        }
    }
    MAHOQC_CHECK(equal);
    // The s and p functions of the basis: one p shell and one s shell.
    MAHOQC_CHECK(map.size() == 4);
}

template <RealScalar Real> void test_analytic(std::type_identity<Real>) {
    if (test::reference_table<Real>().empty()) {
        return; // mpfr at another precision: no tolerances for it
    }
    const DataFile data = read_data();
    const Computed<Real> computed =
        compute_and_compare<Real>(data, "H", test::reference_table<Real>() == "ieee");
    const Real xi = mahoqc::parse_decimal<Real>(data.shells.at("0-H0-1").exponents[0]);
    const Real pi = math::pi<Real>();
    const Real eps = test::unit_roundoff<Real>();
    // The closed forms (Z = 1).
    const Real three_xi = Real(3) * xi;
    const Real kinetic = three_xi / Real(2);
    const Real two_xi = Real(2) * xi;
    const Real ratio = two_xi / pi;
    const Real root = math::sqrt(ratio);
    const Real nuclear = Real(-2) * root;
    const Real ratio_eri = xi / pi;
    const Real root_eri = math::sqrt(ratio_eri);
    const Real repulsion = Real(2) * root_eri;
    const Real five_eps = Real(5) * eps;
    for (const FunctionKind kind : {FunctionKind::cartesian, FunctionKind::spherical}) {
        const std::string functions = kind == FunctionKind::cartesian ? "cartesian" : "spherical";
        const integrals::IntegralSet<Real>& set =
            kind == FunctionKind::cartesian ? computed.result.cartesian : computed.result.spherical;
        const std::array<std::pair<std::string, Real>, 4> cases{{{"overlap", Real(1)},
                                                                 {"kinetic", kinetic},
                                                                 {"nuclear", nuclear},
                                                                 {"repulsion", repulsion}}};
        for (const auto& [name, expected] : cases) {
            const Real value = name == "repulsion" ? set.electron_repulsion(0, 0, 0, 0)
                                                   : one_electron_matrix(set, name)(0, 0);
            const Real closed_error = five_eps * math::abs(expected);
            const Real allowed = computed.tolerances.at(name + " " + functions)[0] + closed_error;
            const Real difference = value - expected;
            const bool within = math::abs(difference) <= allowed;
            MAHOQC_CHECK(within);
            if (!within) {
                std::cerr << "    analytic " << name << " " << functions << ": " << mahoqc::format_decimal(value)
                          << " and " << mahoqc::format_decimal(expected) << "\n";
            }
        }
    }
}

} // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "usage: " << argv[0]
                  << " <integrals-contracted-references.txt> [--every <n>] [--mpfr-precision <bits>]\n";
        return 2;
    }
    data_path = argv[1];
    std::vector<char*> arguments = mahoqc::test::take_group_stride(argc - 1, argv + 1);
    return mahoqc::test::run(static_cast<int>(arguments.size()), arguments.data(), [] {
        test_positions();
        // The hostile-environment run ("--every <n>", n > 1) leaves out the
        // whole water-like basis; compute_integrals is still run there on the
        // basis of the analytic cases in every type.
        if (mahoqc::test::group_stride() == 1) {
            mahoqc::test::for_each_real_type([](auto type) { test_water(type); });
        }
        mahoqc::test::for_each_real_type([](auto type) { test_analytic(type); });
    });
}
