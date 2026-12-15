// FRQ-EQ-001..005: synthetic energies independent of electronic structure.
#include "mahoqc/core/constants.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/real_types.hpp"
#include "mahoqc/frequencies/frequencies.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/linalg/backend_control.hpp"
#include <iostream>
#include <stdexcept>

namespace {
using namespace mahoqc;
using namespace mahoqc::frequencies;

void check(bool condition, const char* detail) {
    if (!condition)
        throw std::runtime_error(detail);
}

enum class Fault { none, slope, curvature, overlap, provider };

template <class R> void run() {
    // A unit spring aligned with z at its minimum. Its longitudinal Hessian
    // is exact for the central difference. Different masses give 1/mu=3/2.
    const std::vector<std::array<R, 3>> positions{{R(0), R(0), R(-1)}, {R(0), R(0), R(1)}};
    io::SystemInput<R> input;
    input.geometry.unit = io::LengthUnit::bohr;
    for (const auto& p : positions) {
        io::Atom<R> atom;
        atom.element = "H";
        atom.position = p;
        input.geometry.atoms.push_back(atom);
    }
    input.charge = 0;
    input.multiplicity = 1;
    const R h = default_step<R>();
    // A few dozen operations and two small eigensolves; allow rounding
    // amplified by subtraction in the central difference.
    const R tolerance = R(128) * scalar_traits<R>::epsilon() / h;
    for (Fault fault :
         {Fault::none, Fault::slope, Fault::curvature, Fault::overlap, Fault::provider}) {
        Index calls = 0;
        auto evaluate = [&](const Matrix<R>& x, std::optional<Index> start) -> Evaluation<R> {
            ++calls;
            check(calls == 1 ? !start : start == 1, "wrong carried evaluation");
            for (Index k = 0; k < 6; ++k) {
                R target =
                    positions[static_cast<std::size_t>(k / 3)][static_cast<std::size_t>(k % 3)];
                if (calls > 1 && k == (calls - 2) / 2)
                    target += calls % 2 == 0 ? h : -h;
                check(x.data()[k] == target, "displacement order or restoration");
            }
            if (calls == 3 && fault == Fault::provider)
                throw Error(ErrorKind::not_converged, "test failure");
            const R q = x(2, 1) - x(2, 0) - R(2);
            R energy = q * q / R(2);
            Matrix<R> gradient(3, 2);
            for (Index k = 0; k < 6; ++k)
                gradient.data()[k] = R(0);
            gradient(2, 0) = -q;
            gradient(2, 1) = q;
            if ((calls == 2 && fault == Fault::slope) ||
                ((calls == 2 || calls == 3) && fault == Fault::curvature))
                energy += R(1);
            return {energy, energy, std::move(gradient),
                    calls == 3 && fault == Fault::overlap ? R(0) : R(1)};
        };
        Provider<R> provider{evaluate, R(0), system::make_molecule(input)};
        try {
            const auto result = finite_difference_hessian(provider, h);
            check(fault == Fault::none && calls == 13, "missed mutation or missing displacement");
            check(result.asymmetry == R(0) && result.warnings.empty(),
                  "asymmetry or unexpected warning");
            check(math::abs(R(result.matrix(2, 5) + R(1))) < tolerance, "spring force constant");
            for (int sign : {1, -1}) {
                auto matrix = result.matrix.clone();
                for (Index k = 0; k < 36; ++k)
                    matrix.data()[k] *= R(sign);
                const auto spectrum = harmonic_analysis(matrix, {R(1), R(2)}, positions);
                check(spectrum.external_count == 5 &&
                          spectrum.imaginary_count == (sign < 0 ? 1 : 0),
                      "mode count");
                check(math::abs(R(spectrum.energies[0] - R(sign) * math::sqrt(R(R(3) / R(2))))) <
                          tolerance,
                      "reduced mass or sign");
                // FRQ-EQ-103: divide the signed transition energy in J by h and c,
                // independent of the production conversion helper. The spring
                // subtraction dominates the few extra roundings in this scale.
                const auto& si = constants::codata2022;
                const R expected = R(sign) * math::sqrt(R(R(3) / R(2))) *
                                   parse_decimal<R>(si.hartree_energy) /
                                   parse_decimal<R>(si.planck_constant) /
                                   parse_decimal<R>(si.speed_of_light) / R(100);
                check(math::abs(R(spectrum.wavenumbers[0] / expected - R(1))) < tolerance,
                      "absolute signed wavenumber");
                check(spectrum.coupling < tolerance && spectrum.curvature < tolerance,
                      "rigid residual");
            }
        } catch (const Error& e) {
            check(calls == 3, "retry or premature failure");
            const bool provider_error = fault == Fault::provider;
            check(e.kind() ==
                      (provider_error ? ErrorKind::not_converged : ErrorKind::numerical_failure),
                  "failure kind");
            const std::string message = e.what();
            const char* name = provider_error              ? "Evaluation 3"
                               : fault == Fault::slope     ? "slope"
                               : fault == Fault::curvature ? "curvature"
                                                           : "overlap";
            check(fault != Fault::none && message.find(name) != std::string::npos &&
                      message.find("-h") != std::string::npos,
                  "failure context");
        }
    }
    // Inject D_xy=2, D_yx=0 only. Axis probes see zero longitudinal
    // derivatives; the symmetric xy entry is 1 and reflection in x flips it.
    auto skew = [](const Matrix<R>& x, std::optional<Index>) -> Evaluation<R> {
        Matrix<R> g(3, 2);
        for (Index i = 0; i < 6; ++i)
            g.data()[i] = R(0);
        g(0, 0) = R(2) * x(1, 0);
        return {R(0), R(0), std::move(g), R(1)};
    };
    Operation<R> reflection{{0, 1}, {}};
    for (std::size_t i = 0; i < 3; ++i)
        reflection.matrix[i][i] = R(i == 0 ? -1 : 1);
    const Provider<R> probe{skew, R(0), system::make_molecule(input)};
    const auto diagnostic = finite_difference_hessian(probe, h, {reflection});
    check(diagnostic.asymmetry == R(1) && diagnostic.matrix(0, 1) == R(1), "half difference");
    check(diagnostic.symmetry_defect == R(2), "reflection defect");

    // At a binade boundary the outward spacing is 1/64, inward 1/128.
    // A step of 3/128 is exact inward only. Neither sign may be evaluated.
    for (int sign : {-1, 1}) {
        auto shifted = input;
        for (auto& atom : shifted.geometry.atoms)
            atom.position[0] = R(sign) / (R(64) * scalar_traits<R>::epsilon());
        Index calls = 0;
        Provider<R> boundary{[&](const Matrix<R>& x, std::optional<Index> start) {
                                 ++calls;
                                 return skew(x, start);
                             }, R(0), system::make_molecule(shifted)};
        try {
            finite_difference_hessian(boundary, R(R(3) / R(128)));
            check(false, "accepted distorted endpoint");
        } catch (const Error& e) {
            check(calls == 1 && e.kind() == ErrorKind::numerical_failure &&
                      std::string(e.what()).find(sign > 0 ? "coordinate 0 +h" : "coordinate 0 -h") !=
                          std::string::npos,
                  "both signs must resolve before either evaluation");
        }
    }
    // Equal unit masses, two longitudinal springs. The nonzero eigenvalues
    // of the chain Laplacian are 1 and 3; two free bends stay in the spectrum.
    std::vector<std::array<R, 3>> sites{
        {R(-1), R(0), R(0)}, {R(0), R(0), R(0)}, {R(1), R(0), R(0)}};
    for (bool bent : {false, true}) {
        if (bent)
            sites[2] = {R(0), R(1), R(0)};
        Matrix<R> matrix(9, 9);
        for (Index k = 0; k < 81; ++k)
            matrix.data()[k] = R(0);
        for (Index a = 0; a < 2; ++a) {
            const Index i = 3 * a + (bent ? a : 0);
            matrix(i, i) += R(1);
            matrix(i + 3, i + 3) += R(1);
            matrix(i, i + 3) = matrix(i + 3, i) = R(-1);
        }
        const auto spectrum = harmonic_analysis(matrix, {R(1), R(1), R(1)}, sites);
        check(spectrum.external_count == (bent ? 6 : 5), "triatomic rank");
        // At right angles the two stretches are orthogonal and each has squared norm 2.
        const auto& w = spectrum.energies;
        check(math::abs(R(w.back() * w.back() - R(bent ? 2 : 3))) < tolerance,
              "highest triatomic mode");
        check(math::abs(R(w[w.size() - 2] * w[w.size() - 2] - R(bent ? 2 : 1))) < tolerance,
              "second stretch");
        for (std::size_t i = 0; i < w.size() - 2; ++i)
            check(w[i] * w[i] < tolerance, "free bend");
    }
}
} // namespace

int main() {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        linalg::set_backend_threads(1);
        run<Binary32>();
        run<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
        run<Binary128>();
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        run<MultiPrecision>();
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
