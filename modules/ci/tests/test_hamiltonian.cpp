// Part B: tools/reference/ci-oracle.py supplies the AO inputs, the filled-core
// vacuum and one-electron references, every MO permutation and the projected
// full-space dense matrix. Exact comparisons at identical dyadic inputs.
#include "cases.hpp"

#include "mahoqc/ci/hamiltonian.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/posthf/transform.hpp"

#include <algorithm>
#include <array>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace {
using namespace mahoqc;
using namespace mahoqc::ci;
using linalg::Matrix;
using linalg::Vector;

void require(bool condition, const char* what) {
    if (!condition) {
        throw std::runtime_error(what);
    }
}

template <typename Action>
void refuses(ErrorKind kind, Action action, const char* what = "expected refusal") {
    try {
        action();
    } catch (const Error& error) {
        require(error.kind() == kind, "wrong error kind");
        if (kind == ErrorKind::invalid_input) {
            require(error.location() == "ci.memory_mib", "wrong memory error location");
        }
        return;
    }
    throw std::runtime_error(what);
}

template <RealScalar Real> Index slot_bytes() {
    Index bytes = sizeof(Real);
#if defined(MAHOQC_ENABLE_MPFR)
    if constexpr (std::same_as<Real, MultiPrecision>) {
        // The limbs and, in front of them, the word with their number, which
        // core-stored_bytes measures.
        bytes += static_cast<Index>(mpfr_custom_get_size(process_mpfr_precision_bits())) +
                 Index{sizeof(mp_size_t)};
    }
#endif
    return bytes;
}

template <RealScalar Real> void check_case(const testing::Case& item, std::istream& input) {
    const StringSpace alpha(item.orbitals, item.alpha_electrons),
        beta(item.orbitals, item.beta_electrons);
    const CiSpace space(alpha, beta, item.model, item.twice_spin, item.target);
    const ReplacementTable a(alpha, space.alpha_groups()), b(beta, space.beta_groups());
    const Replacements tables{a, b};
    const Index n = alpha.orbital_count(), d = space.dimension();
    std::string name;
    Index dimension = 0, frozen = 0;
    input >> name >> dimension >> frozen;
    require(input && name == item.name && dimension == d && frozen >= 0 && frozen <= 2,
            "oracle case header");
    const Index k = n + frozen;
    const auto read = [&]() -> Real {
        Index numerator = 0;
        require(static_cast<bool>(input >> numerator), "short oracle data");
        return math::from_integer<Real>(numerator) / Real(1024);
    };
    const Real nuclear = read();
    Matrix<Real> overlap(k, k), kinetic(k, k), potential(k, k), inactive(k, frozen), active(k, n);
    for (Index j = 0; j < k; ++j) {
        overlap(j, j) = 1;
        for (Index i = 0; i < k; ++i) {
            (j < frozen ? inactive(i, j) : active(i, j - frozen)) = read();
        }
    }
    for (Index i = 0; i < k; ++i) {
        for (Index j = 0; j < k; ++j) {
            kinetic(i, j) = i == j ? 1 : 0;
            potential(i, j) = read() - kinetic(i, j);
        }
    }
    std::vector<Real> eri(static_cast<std::size_t>(k * k * k * k));
    for (Index i = 0; i < k; ++i) {
        for (Index j = 0; j < k; ++j) {
            for (Index l = 0; l < k; ++l) {
                for (Index m = 0; m < k; ++m) {
                    eri[static_cast<std::size_t>(i + k * (j + k * (l + k * m)))] = read();
                }
            }
        }
    }
    const scf::ScfProblem<Real> problem{overlap,
                                        kinetic,
                                        potential,
                                        eri,
                                        {k, k, k, k},
                                        frozen + alpha.electrons(),
                                        frozen + beta.electrons(),
                                        nuclear};
    const auto transformed = posthf::transform_active<Real>(problem, active, 1);
    const Index pairs = n * (n + 1) / 2;
    require(transformed.unique.size() == pairs * (pairs + 1) / 2, "unique count");
    const Index slots = n * k * k * k + n * n * k * k + n * n * n * k + n * n * n * n;
    require(transformed.peak_bytes == slot_bytes<Real>() * (slots + transformed.unique.size()),
            "peak bytes");
    const DenseTwoElectron<Real> source(n, transformed.unique);
    require(source.dimension() == n && source.symmetry() == IntegralSymmetry::real_eightfold,
            "integral metadata");
    const auto ham = inactive_fock<Real>(problem, inactive, active, source, frozen == 1);
    require(ham.core_energy == read(), "filled-core vacuum energy");
    for (Index i = 0; i < n; ++i) {
        for (Index j = 0; j < n; ++j) {
            require(ham.one_body(i, j) == read(), "filled-core one-electron Fock element");
        }
    }
    Matrix<Real> slice(n, n);
    Index unique = 0;
    for (Index p = 0; p < n; ++p) {
        for (Index q = 0; q < n; ++q) {
            source.pair_slice(p, q, slice.view());
            for (Index r = 0; r < n; ++r) {
                for (Index s = 0; s < n; ++s) {
                    const Real expected = read();
                    if (p >= q && r >= s && (p > r || (p == r && q >= s))) {
                        require(transformed.unique(unique++) == expected,
                                "canonical transformed integral");
                    }
                    require(source.value(p, q, r, s) == expected, "dense permutation");
                    require(slice(r, s) == expected, "pair slice");
                }
            }
        }
    }
    const auto exact = diagonal(space, tables, ham);
    const auto averaged = spin_averaged_diagonal(space, tables, ham);
    Vector<Real> c(d), y(d), mixed(d), reference(d);
    for (Index i = 0; i < d; ++i) {
        require(averaged(i) == read(), "spin-averaged diagonal");
        mixed(i) = i % 2 ? -1 : 1;
    }
    for (Index j = 0; j < d; ++j) {
        c(j) = 1;
        apply_hamiltonian<Real>(space, tables, ham, c, y);
        c(j) = 0;
        for (Index i = 0; i < d; ++i) {
            const Real expected = read();
            require(y(i) == expected, "Hamiltonian column");
            require(i != j || exact(i) == expected, "exact diagonal");
            reference(i) += expected * mixed(j);
        }
    }
    apply_hamiltonian<Real>(space, tables, ham, mixed, y);
    for (Index i = 0; i < d; ++i) {
        require(y(i) == reference(i), "mixed action");
    }
    refuses(ErrorKind::internal_error,
            [&] { apply_hamiltonian<Real>(space, tables, ham, mixed, mixed); });
    const ReplacementTable empty(alpha, {});
    refuses(ErrorKind::internal_error,
            [&] { static_cast<void>(diagonal(space, {empty, b}, ham)); });
}

template <RealScalar Real> void check_dense_access() {
    constexpr Index n = 2;
    Vector<Real> unique(6);
    for (Index i = 0; i < unique.size(); ++i) {
        unique(i) = math::from_integer<Real>(i + 1);
    }
    const DenseTwoElectron<Real> source(n, unique);
    Matrix<Real> padded(n + 2, n + 2);
    const auto out = padded.view().block(1, 1, n, n);
    constexpr auto kind = ErrorKind::internal_error;
    // Start with in-storage aliases: a flat range check alone cannot reject them.
    for (Index bad : {n, Index(-1)}) {
        refuses(kind, [&] { source.value(0, 0, bad, 0); }, "value r bound");
        refuses(kind, [&] { source.value(bad, 0, 0, 0); }, "value p bound");
        refuses(kind, [&] { source.value(0, bad, 0, 0); }, "value q bound");
        refuses(kind, [&] { source.value(0, 0, 0, bad); }, "value s bound");
        refuses(kind, [&] { source.pair_slice(bad, 0, out); }, "slice p bound");
        refuses(kind, [&] { source.pair_slice(0, bad, out); }, "slice q bound");
    }
    refuses(kind, [&] { source.pair_slice(1, 0, padded.view().block(1, 1, n + 1, n)); },
            "slice row count");
    refuses(kind, [&] { source.pair_slice(1, 0, padded.view().block(1, 1, n, n + 1)); },
            "slice column count");
    const Real sentinel(-1);
    for (Index j = 0; j < padded.columns(); ++j) {
        for (Index i = 0; i < padded.rows(); ++i) {
            padded(i, j) = sentinel;
        }
    }
    source.pair_slice(1, 0, out);
    for (Index j = 0; j < padded.columns(); ++j) {
        for (Index i = 0; i < padded.rows(); ++i) {
            if (i >= 1 && i <= n && j >= 1 && j <= n) {
                require(padded(i, j) == source.value(1, 0, i - 1, j - 1), "padded slice value");
            } else {
                require(padded(i, j) == sentinel, "slice padding");
            }
        }
    }
}

// CI-EQ-002: exact Hadamard columns, but adding half a spacing to one
// can round differently from subtracting it in the two projected entries.
template <RealScalar Real> void check_mirror() {
    constexpr Index k = 4;
    Matrix<Real> identity(k, k), h(k, k), zero(k, k), inactive(k, 0), active(k, 2);
    for (Index i = 0; i < k; ++i) {
        identity(i, i) = 1;
        active(i, 0) = Real(1) / Real(2);
        active(i, 1) = Real(i % 2 ? -1 : 1) / Real(2);
    }
    h(0, 0) = 1;
    h(0, 1) = h(1, 0) = scalar_traits<Real>::epsilon() / Real(2);
    const std::vector<Real> eri(k * k * k * k, Real(0));
    const scf::ScfProblem<Real> problem{identity, h, zero, eri, {k, k, k, k}, 1, 1, Real(0)};
    const Vector<Real> unique(6);
    const DenseTwoElectron<Real> source(2, unique);
    const auto ham = inactive_fock<Real>(problem, inactive, active, source, false);
    require(ham.one_body(0, 1) == ham.one_body(1, 0), "projected Fock mirror");
}

// CI-EQ-002 wiring only. With four inactive coordinate columns, the active
// Coulomb sum encounters two half spacings between opposite unit terms.
template <RealScalar Real> void check_compensation() {
    constexpr Index k = 5, a = k - 1;
    Matrix<Real> identity(k, k), density(k, k), zero(k, k);
    std::vector<Real> eri(k * k * k * k, Real(0));
    identity(a, a) = 1;
    const Real half_spacing = scalar_traits<Real>::epsilon() / Real(2);
    const Real terms[] = {Real(1), half_spacing, half_spacing, Real(-1)};
    for (Index i = 0; i < a; ++i) {
        identity(i, i) = density(i, i) = 1;
        const Real& term = terms[i];
        eri[static_cast<std::size_t>(a + k * (a + k * (i + k * i)))] = term / Real(2);
        eri[static_cast<std::size_t>(i + k * (i + k * (a + k * a)))] = term / Real(2);
    }
    const scf::ScfProblem<Real> problem{identity, density, zero, eri, {k, k, k, k}, a, a, Real(1)};
    const auto inactive = identity.view().block(0, 0, k, a);
    const auto active = identity.view().block(0, a, k, 1);
    const Vector<Real> unique(1);
    const DenseTwoElectron<Real> source(1, unique);
    const auto check = [&](bool compensated) -> Real {
        const auto ref = scf::spin_fock<Real>(problem, scf::Method::rhf, density, density, compensated);
        const auto ham = inactive_fock<Real>(problem, inactive, active, source, compensated);
        require(ham.core_energy == problem.nuclear_repulsion + (ref.one_electron + ref.two_electron),
                "RHF core energy");
        require(ham.one_body(0, 0) == ref.alpha(a, a), "RHF compensation flag");
        return ref.alpha(a, a);
    };
    const Real ordinary = check(false);
    require(check(true) != ordinary, "indistinguishable RHF references");
}

// The bytes in use for check_budget with one and with eight MiB, by value; zero for
// a refusal. The binary types have 15, 7, 3 and then all 16 columns in a batch, as
// before the correction of 2026-12-24. MPFR at 256 bits has 6 of them in eight MiB,
// where it had 7 without the word that holds the number of limbs.
template <RealScalar Real> std::array<Index, 2> budget_peaks() {
    switch (scalar_traits<Real>::precision()) {
    case 24:
        return {1020304, 1085840};
    case 53:
        return {992032, 2171680};
    case 113:
        return {935488, 4343360};
    case 256:
        return {0, 7748640};
    default:
        throw std::runtime_error("unknown precision");
    }
}

// One MiB forces a clipped batch or refusal before any rectangle.
template <RealScalar Real> void check_budget() {
    constexpr Index k = 16, count = 9316, width_one = 4 * k * k * k;
    Matrix<Real> identity(k, k), columns(k, k), empty(k, 0);
    std::vector<Real> eri(k * k * k * k, Real(0));
    // Sort base-16 digits within and between pairs, independently of the
    // triangular map. Codes 1 through 65536 are exact even in binary32.
    const auto code = [](Index i, Index j, Index l, Index m) -> Real {
        const Index x = k * std::min(i, j) + std::max(i, j);
        const Index y = k * std::min(l, m) + std::max(l, m);
        return math::from_integer<Real>(1 + k * k * std::min(x, y) + std::max(x, y));
    };
    for (Index i = 0; i < k; ++i) {
        identity(i, i) = 1;
        columns(i, k - 1 - i) = 1;
        for (Index j = 0; j < k; ++j) {
            for (Index l = 0; l < k; ++l) {
                for (Index m = 0; m < k; ++m) {
                    eri[static_cast<std::size_t>(i + k * (j + k * (l + k * m)))] = code(i, j, l, m);
                }
            }
        }
    }
    const scf::ScfProblem<Real> problem{identity,     identity, identity, eri,
                                        {k, k, k, k}, 0,        0,        Real(0)};
    const auto zero = posthf::transform_active<Real>(problem, empty, 1);
    require(!zero.peak_bytes && !zero.unique.size(), "empty transform");
    const DenseTwoElectron<Real> vacuum(0, zero.unique);
    require(!inactive_fock<Real>(problem, empty, empty, vacuum, false).one_body.rows(),
            "empty projection");
    refuses(ErrorKind::unsupported,
            [&] { DenseTwoElectron<Real>(std::numeric_limits<Index>::max(), zero.unique); });
    refuses(ErrorKind::internal_error, [&] { DenseTwoElectron<Real>(1, zero.unique); });
    const auto run = [&](Index mib) {
        return posthf::transform_active<Real>(problem, columns, mib);
    };
    refuses(ErrorKind::invalid_input, [&] { run(0); });
    refuses(ErrorKind::invalid_input, [&] { run(std::numeric_limits<Index>::max()); });
    const auto [one_mib, eight_mib] = budget_peaks<Real>();
    require(run(8).peak_bytes == eight_mib, "peak in eight MiB");
    const Index width = ((1 << 20) / slot_bytes<Real>() - count) / width_one;
    if (!width) {
        refuses(ErrorKind::invalid_input, [&] { run(1); });
        require(!one_mib, "refusal in one MiB");
        return;
    }
    const auto result = run(1);
    require(result.peak_bytes == one_mib, "peak in one MiB");
    require(width < k && result.peak_bytes == (count + width * width_one) * slot_bytes<Real>(),
            "batched peak");
    require(result.unique.size() == count, "batched unique count");
    const DenseTwoElectron<Real> source(k, result.unique);
    Index position = 0;
    for (Index p = 0; p < k; ++p) {
        const Index i = k - 1 - p;
        require(source.value(p, p, p, p) == code(i, i, i, i), "batch origin");
        // CI-EQ-108: lexicographic order on the two descending pairs.
        for (Index q = 0; q <= p; ++q) {
            for (Index r = 0; r < k; ++r) {
                for (Index s = 0; s <= r; ++s) {
                    if (p > r || (p == r && q >= s)) {
                        require(result.unique(position++) == code(i, k - 1 - q, k - 1 - r, k - 1 - s),
                                "batched canonical integral");
                    }
                }
            }
        }
    }
    require(position == count, "batched coverage");
}

template <RealScalar Real> void run(const std::string& data) {
    std::istringstream input(data);
    for (const auto& item : testing::cases()) {
        try {
            check_case<Real>(item, input);
        } catch (const std::exception& error) {
            throw std::runtime_error(item.name + ": " + error.what());
        }
    }
    require((input >> std::ws).eof(), "extra oracle data");
    check_dense_access<Real>();
    check_mirror<Real>();
    check_compensation<Real>();
    check_budget<Real>();
    std::cout << scalar_traits<Real>::name << ": Hamiltonian checks passed\n";
}
} // namespace

int main() {
    try {
        establish_numerical_context();
        std::ostringstream stream;
        stream << std::cin.rdbuf();
        const std::string data = stream.str();
        run<Binary32>(data);
        run<Binary64>(data);
#if defined(MAHOQC_ENABLE_BINARY128)
        run<Binary128>(data);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        run<MultiPrecision>(data);
#endif
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
