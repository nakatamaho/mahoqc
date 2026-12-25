// What the solver reaches with thresholds far below the default, and the error of
// a default run against the same data solved in the next wider type. It prints
// numbers for docs/verification/cc.md and judges nothing; it is not a test.
//
// "Room" and the default run use SolverOptions{}, whose residual threshold is the first
// term 8 e^(3/4) alone, as when part B was recorded. The default of mahoqc-cc also has
// the term 32 e n: docs/design/cc.md, "Default of cc_residual".
//
// Usage: measure_cc_solver binary32|binary64|binary128|mpfr [BASIS_DATA]
// With the directory of the basis sets also water in cc-pVDZ, its floors only.
#include "molecule.hpp"

#include <iomanip>

namespace {
using namespace mahoqc;
using namespace mahoqc::cc;
using namespace mahoqc::cc::test;
using linalg::Matrix;

template <typename High, typename Low> Matrix<High> wider(const Matrix<Low>& m) {
    Matrix<High> r(m.rows(), m.columns());
    for (Index k = 0; k < m.rows() * m.columns(); ++k) {
        r.data()[k] = math::convert<High>(m.data()[k]);
    }
    return r;
}
template <typename High, typename Low> Amplitudes<High> wider(const Amplitudes<Low>& t) {
    Amplitudes<High> r(t.counts(alpha), t.counts(beta));
    for (const Spin s : {alpha, beta}) {
        r.singles(s) = wider<High>(t.singles(s));
    }
    for (const auto& [s, u] :
         {std::pair{alpha, alpha}, std::pair{beta, beta}, std::pair{alpha, beta}}) {
        for (Index k = 0; k < t.doubles(s, u).size(); ++k) {
            r.doubles(s, u).data()[k] = math::convert<High>(t.doubles(s, u).data()[k]);
        }
    }
    return r;
}
template <typename Real>
Real residual_norm(const ReferenceSpace<Real>& space, const ContractionBackend<Real>& backend,
                   const Amplitudes<Real>& t) {
    const auto r = residual(space, backend, t);
    const cc::detail::SpinBlocks<Real> form(space);
    return cc::detail::norm<Real>(
        form, [&](const cc::detail::Position& p) { return cc::detail::element(r.omega, p); });
}
template <typename Real> std::string shown(const Real& x) {
    std::ostringstream out;
    const std::string all = format_decimal(x);
    const auto e = all.find('e');
    out << all.substr(0, std::min<std::size_t>(e, x < Real(0) ? 5 : 4)) << all.substr(e);
    return out.str();
}

template <typename Low, typename High>
void measure(const Recipe& r, const basis::DataLocation* library = nullptr) {
    const std::string& name = r.name;
    const Molecular<Low> m(
        r, Setup{r.method, r.frozen_core, false, Formulation::spin_orbital, library, "cc-pVDZ"});
    const Low e = scalar_traits<Low>::epsilon();
    const Index n = m.space().spins[0].fock.rows();
    std::cout << "| " << scalar_traits<Low>::name << " | " << name << ", " << n << ", "
              << m.problem.n_alpha << '+' << m.problem.n_beta;

    // Floors: the last ten of 60 or more rows.
    SolverOptions<Low> o;
    o.residual = o.energy_change = e * e * e;
    o.max_iterations = 40 + scalar_traits<Low>::precision();
    cc::detail::Trace<Low> trace;
    try {
        cc::detail::solve<Low>(m.space(), m.backend, o, trace);
    } catch (const Error& error) {
        check(error.kind() == ErrorKind::not_converged, error.what());
    }
    Low residual_floor(0), energy_floor(0);
    const auto& rows = trace.history;
    for (std::size_t k = rows.size() - std::min<std::size_t>(rows.size() - 1, 10); k < rows.size();
         ++k) {
        residual_floor = math::max(residual_floor, rows[k].residual);
        energy_floor = math::max(energy_floor, Low(math::abs(*rows[k].energy_change)));
    }
    std::cout << " | " << rows.size() << " | " << shown(residual_floor) << " | "
              << shown(energy_floor) << " | "
              << shown(Low(SolverOptions<Low>{}.residual / residual_floor)) << " | "
              << (energy_floor == Low(0)
                      ? std::string("-")
                      : shown(Low(SolverOptions<Low>{}.energy_change / energy_floor)));

    const auto s = solve(m.space(), m.backend, SolverOptions<Low>{});
    std::cout << " | " << s.history.size() << " | " << shown(s.history.back().residual);
    if constexpr (!std::is_same_v<Low, High>) {
        // The same data, every number of Low being one of High.
        const auto h = wider<High>(m.reference.one_body);
        std::vector<High> eri;
        for (const Low& x : m.problem.eri) {
            eri.push_back(math::convert<High>(x));
        }
        const AoBackend<High> backend(h.view(), eri);
        ReferenceSpace<High> space;
        for (std::size_t k = 0; k < 2; ++k) {
            const auto& from = m.space().spins[k];
            auto& to = space.spins[k];
            to.occupied = wider<High>(from.occupied);
            to.virtuals = wider<High>(from.virtuals);
            to.frozen_density = wider<High>(from.frozen_density);
        }
        complete(space, h, backend, math::convert<High>(m.problem.nuclear_repulsion));
        const High step = High(65536) * scalar_traits<High>::epsilon();
        SolverOptions<High> fine;
        fine.residual = fine.energy_change = step;
        fine.max_iterations = 400;
        const auto best = solve(space, backend, fine);
        std::cout << " | " << shown(residual_norm<High>(space, backend, wider<High>(s.amplitudes)))
                  << " | "
                  << shown(High(math::convert<High>(s.energy.total()) - best.energy.total()));
    } else {
        std::cout << " | - | -";
    }
    std::cout << " |" << std::endl;
}

template <typename Low, typename High>
void measure_all(std::initializer_list<const char*> names, const basis::DataLocation* library) {
    for (const char* name : names) {
        measure<Low, High>(recipe(name));
    }
    if (library != nullptr) {
        measure<Low, Low>(water_recipe("1.5152608290494988718", "1.0499011965171891144"), library);
    }
}

} // namespace

int main(int argc, char** argv) {
    try {
        establish_numerical_context({.mpfr_precision_bits = 256});
        const std::string_view type = argc > 1 ? argv[1] : "";
        basis::DataLocation location;
        if (argc > 2) {
            location.environment_value = argv[2];
        }
        const auto* library = argc > 2 ? &location : nullptr;
        if (type == "binary32") {
            measure_all<Binary32, Binary64>({"h2", "h2-triplet", "h3", "h4", "oh", "h2o"}, library);
#if defined(MAHOQC_ENABLE_BINARY128)
        } else if (type == "binary64") {
            measure_all<Binary64, Binary128>({"h2", "h2-triplet", "h3", "h4", "oh"}, library);
#if defined(MAHOQC_ENABLE_MPFR)
        } else if (type == "binary128") {
            measure_all<Binary128, MultiPrecision>({"h2", "h2-triplet", "h3", "h4"}, nullptr);
#endif
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        } else if (type == "mpfr") {
            measure_all<MultiPrecision, MultiPrecision>({"h2", "h2-triplet", "h3", "h4"}, nullptr);
#endif
        } else {
            check(false, "usage: measure_cc_solver binary32|binary64|binary128|mpfr [BASIS_DATA]");
        }
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
