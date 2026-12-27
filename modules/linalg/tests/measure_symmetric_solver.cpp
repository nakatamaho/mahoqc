// Steps and reached residuals of linalg::solve_symmetric for random systems with chosen spectra;
// not a test. Prints the numbers of docs/verification/linalg.md, "Behaviour of the solver".
// Usage: measure_symmetric_solver [TYPE [SPECTRUM]]   TYPE as printed; SPECTRUM 0 to 4
//        measure_symmetric_solver --caps TYPE SPECTRUM ORDER SAMPLE
//
// A = Q diag(lambda) Q^T with Q the product of three random reflections 1 - 2 v v^T / v^T v, and
// y = A x with random x in [-1, 1], both formed in the working type, so that the zero eigenvalues
// are zero up to rounding only. The seed is 1000 n + sample, sample = 0, ..., 4, for every type and
// spectrum. The threshold is n units, one unit being e (max_i sum_j |a_ij| max |x| + max |y|),
// about the rounding of one product, so that it can be out of reach; the limit is 10 n steps. A
// second run has an eighth of the unit as its threshold and twice the steps of the first one as
// its limit. The residuals are those of the last cycle, not the smallest ones.
// --caps repeats the second run of one system with the limits 15, 25, 30, 40 and 100.
#include "test_support.hpp"

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/symmetric_solver.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <iostream>
#include <string>
#include <type_traits>
#include <vector>

namespace {
using mahoqc::Index;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
using mahoqc::linalg::Matrix;
using mahoqc::linalg::SolverOutcome;
using mahoqc::linalg::Vector;
namespace linalg = mahoqc::linalg;
namespace math = mahoqc::math;

// A linear congruential sequence; the numbers are multiples of 2^-20 in [0, 1).
class Numbers {
  public:
    explicit Numbers(std::uint64_t seed) : state_(seed) {}
    template <RealScalar Real> Real next() {
        state_ = state_ * 6364136223846793005U + 1442695040888963407U;
        return Real(static_cast<int>(state_ >> 44)) / Real(1048576);
    }

  private:
    std::uint64_t state_;
};

// The eigenvalues of a kind; `t` runs through [0, 1) at random.
template <RealScalar Real> Real eigenvalue(const std::string& kind, Index i, const Real& t) {
    const Real hundred(100), positive = math::exp(Real(t * math::log(hundred)));
    const Real sign = i % 2 == 0 ? Real(1) : Real(-1);
    if (kind == "definite, 1 to 100") {
        return positive;
    }
    if (kind == "definite, one at 1e-4") {
        return i == 0 ? Real(1) / Real(10000) : positive;
    }
    if (kind == "indefinite, 1 to 100") {
        return sign * positive;
    }
    if (kind == "singular, one in ten zero") {
        return i % 10 == 0 ? Real(0) : Real(sign * positive);
    }
    return i == 0 ? Real(math::sqrt(scalar_traits<Real>::epsilon()))
                  : Real(sign * positive); // nearly singular
}

template <RealScalar Real> void reflect(Matrix<Real>& a, Numbers& numbers) {
    const Index n = a.rows();
    Vector<Real> v(n), image(n);
    Real square(0), inner(0);
    for (Index i = 0; i < n; ++i) {
        v(i) = numbers.next<Real>() - Real(1) / Real(2);
        square += v(i) * v(i);
    }
    for (Index i = 0; i < n; ++i) {
        for (Index j = 0; j < n; ++j) {
            image(i) += a(i, j) * v(j);
        }
        inner += image(i) * v(i);
    }
    for (Index i = 0; i < n; ++i) {
        for (Index j = 0; j <= i; ++j) {
            const Real change = Real(2) * (image(i) * v(j) + v(i) * image(j)) / square -
                                Real(4) * inner * v(i) * v(j) / (square * square);
            a(i, j) -= change;
            a(j, i) = a(i, j);
        }
    }
}

const char* name(SolverOutcome outcome) {
    switch (outcome) {
    case SolverOutcome::solved:
        return "solved";
    case SolverOutcome::not_converged:
        return "not_converged";
    case SolverOutcome::no_progress:
        return "no_progress";
    case SolverOutcome::invalid_arithmetic:
        break;
    }
    return "invalid_arithmetic";
}

// All digits of binary64: rounded once more, for the record only.
template <RealScalar Real> std::string text(const Real& x) {
    return mahoqc::format_decimal(math::convert<mahoqc::Binary64>(x));
}

constexpr const char* spectra[] = {"definite, 1 to 100", "definite, one at 1e-4",
                                   "indefinite, 1 to 100", "singular, one in ten zero",
                                   "nearly singular, one at sqrt(e)"};

template <RealScalar Real> struct System {
    Matrix<Real> a;
    Vector<Real> x, y;
    Real largest_x = Real(0), largest_y = Real(0), unit = Real(0);

    System(const std::string& kind, Index n, Index sample) : a(n, n), x(n), y(n) {
        Numbers numbers(static_cast<std::uint64_t>(1000 * n + sample));
        for (Index i = 0; i < n; ++i) {
            a(i, i) = eigenvalue<Real>(kind, i, numbers.next<Real>());
        }
        for (int i = 0; i < 3; ++i) {
            reflect(a, numbers);
        }
        for (Index i = 0; i < n; ++i) {
            x(i) = Real(2) * numbers.next<Real>() - Real(1);
            largest_x = math::max(largest_x, Real(math::abs(x(i))));
        }
        apply(x, y);
        Real row(0);
        for (Index i = 0; i < n; ++i) {
            Real sum(0);
            for (Index j = 0; j < n; ++j) {
                sum += math::abs(a(i, j));
            }
            row = math::max(row, sum);
            largest_y = math::max(largest_y, Real(math::abs(y(i))));
        }
        unit = scalar_traits<Real>::epsilon() * (row * largest_x + largest_y);
    }

    void apply(linalg::ConstVectorView<Real> v, linalg::VectorView<Real> image) const {
        for (Index i = 0; i < v.size(); ++i) {
            Real sum(0);
            for (Index j = 0; j < v.size(); ++j) {
                sum += a(j, i) * v(j);
            }
            image(i) = sum;
        }
    }

    linalg::SymmetricSolution<Real> solve(const Real& threshold, Index steps) const {
        linalg::SymmetricSystem<Real> system;
        system.apply = [this](linalg::ConstVectorView<Real> v, linalg::VectorView<Real> image) {
            apply(v, image);
        };
        linalg::SymmetricSolverOptions<Real> options;
        options.threshold = threshold;
        options.max_iterations = steps;
        return linalg::solve_symmetric<Real>(system, y, options);
    }
};

template <RealScalar Real> void measure(const std::string& chosen) {
    for (const std::string kind : spectra) {
        if (!chosen.empty() && kind != chosen) {
            continue;
        }
        for (const Index n : {10, 20, 50, 100, 200}) {
            Index least = 0, most = 0, last_steps = 0, first = 0, cycles = 0, solved = 0,
                  negative = 0, near = 0;
            Real residual(0), reached(0), error(0);
            Index ends[4] = {};
            std::string others;
            constexpr Index samples = 5;
            for (Index sample = 0; sample < samples; ++sample) {
                const System<Real> system(kind, n, sample);
                const Real threshold = math::from_integer<Real>(n) * system.unit;
                const linalg::SymmetricSolution<Real> r = system.solve(threshold, 10 * n);
                // The same with a threshold that is out of reach: what the last cycle leaves.
                const linalg::SymmetricSolution<Real> last =
                    system.solve(Real(system.unit / Real(8)), 2 * r.iterations);
                reached = math::max(reached, Real(last.residual / system.unit));
                last_steps = std::max(last_steps, last.iterations);
                ends[static_cast<int>(last.outcome)]++;
                cycles = std::max(cycles, last.cycles);
                least = sample == 0 ? r.iterations : std::min(least, r.iterations);
                most = std::max(most, r.iterations);
                first = std::max(first, r.cycles);
                residual = math::max(residual, Real(r.residual / threshold));
                for (Index i = 0; i < n; ++i) {
                    const Real difference = math::abs(Real(r.solution(i) - system.x(i)));
                    error = math::max(error, Real(difference / system.largest_x));
                }
                negative += r.negative_curvature ? 1 : 0;
                near += r.near_singular ? 1 : 0;
                if (r.outcome == SolverOutcome::solved) {
                    ++solved;
                } else {
                    others += std::string(" ") + name(r.outcome);
                }
            }
            std::cout << "| " << scalar_traits<Real>::name << " | " << kind << " | " << n << " | "
                      << least << "-" << most << " | " << first << " | " << text(residual) << " | "
                      << text(error) << " | " << solved << others << " | " << negative << " | "
                      << near << " | " << last_steps << " | " << cycles << " | " << text(reached)
                      << " | " << ends[0] << " " << ends[1] << " " << ends[2] << " " << ends[3]
                      << " |" << std::endl;
        }
    }
}

template <RealScalar Real> void measure_caps(const std::string& kind, Index n, Index sample) {
    const System<Real> system(kind, n, sample);
    for (const Index steps : {15, 25, 30, 40, 100}) {
        const linalg::SymmetricSolution<Real> r = system.solve(Real(system.unit / Real(8)), steps);
        std::cout << "| " << steps << " | " << r.iterations << " | " << r.cycles << " | "
                  << name(r.outcome) << " | " << text(Real(r.residual / system.unit)) << " | "
                  << text(Real(r.residual / system.largest_y)) << " |" << std::endl;
    }
}
} // namespace

int main(int argc, char** argv) {
    const std::vector<std::string> words(argv + 1, argv + argc);
    const bool caps = !words.empty() && words[0] == "--caps";
    if (caps ? words.size() != 5 : words.size() > 2) {
        std::cerr << "usage: measure_symmetric_solver [TYPE [SPECTRUM]]\n"
                     "       measure_symmetric_solver --caps TYPE SPECTRUM ORDER SAMPLE\n";
        return 2;
    }
    const std::size_t first = caps ? 1 : 0;
    const std::string type = words.size() > first ? words[first] : "";
    return mahoqc::test::run([&] {
        const std::string kind =
            words.size() > first + 1 ? spectra[std::stoul(words[first + 1]) % 5] : "";
        std::cout << (caps
                          ? "| Limit | Steps | Cycles | Outcome | s / unit | s / max |y| |\n"
                          : "| Type | Spectrum | n | Steps | Cycles | s / threshold | error of z | "
                            "Solved of 5 | Negative | Near singular | Out of reach: steps | "
                            "Cycles | s / unit | solved, not_converged, no_progress, invalid |\n");
        mahoqc::test::for_each_real_type([&]<typename Real>(std::type_identity<Real>) {
            if (!type.empty() && type != scalar_traits<Real>::name) {
                return;
            }
            MAHOQC_CHECK(true); // the harness wants one
            if (caps) {
                measure_caps<Real>(kind, std::stol(words[3]), std::stol(words[4]));
            } else {
                measure<Real>(kind);
            }
        });
    });
}
