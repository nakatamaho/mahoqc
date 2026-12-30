// Numbers for docs/verification/cc-gradients.md, "Results of part D, step 2"; it judges nothing
// and is not a test.
//
// Usage: measure_cc_gradient DATA_DIRECTORY MODE MOLECULE BASIS CORE
//   noise        the error of the gradient in binary64 against binary128 with the threshold of the
//                amplitudes or of the multipliers alone at 1e-5 to 1e-8 hartree, with a DIIS
//                history of 8 and without one, over the residual that was reached. First the error
//                with all defaults, which is the share of the other thresholds
//   checks:TYPE  the shares of the limits of energy_one, trace and of the two passes, and the last
//                limit over |E(T)|, with the default thresholds; both forms of a closed shell
//   covariance   with the point group, binary64: the covariance defect of the total against its
//                gate and against the residuals, for the thresholds of `noise`
//   chain        the errors of the gradients of CCSD, CCSD(T) and MP2 in binary64 against
//                binary128
// MOLECULE: a name of `molecule` below, with -uhf or -rohf for an open shell, and :FACTOR for all
// distances from the first nucleus multiplied by a decimal number.
#include "mp2_gradient_cases.hpp"

#include "cc_gradient_points.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <iostream>

namespace {
using namespace mahoqc;
using namespace mahoqc::app;
using namespace mahoqc::app::test;
using Narrow = std::type_identity_t<Binary64>;
using Wide = std::type_identity_t<Binary128>;

struct Input {
    Recipe recipe;
    std::string factor = "1";
    Index core = 0;
};
template <RealScalar R> Positions<R> places(const Input& x) {
    auto out = positions<R>(x.recipe);
    const R factor = parse_decimal<R>(x.factor);
    for (auto& p : out)
        for (std::size_t d = 0; d < 3; ++d)
            p[d] = out[0][d] + factor * (p[d] - out[0][d]);
    return out;
}

Input molecule(std::string name, const std::string& basis, const std::string& data) {
    Input x;
    if (const auto at = name.find(':'); at != std::string::npos) {
        x.factor = name.substr(at + 1);
        name.resize(at);
    }
    Recipe& r = x.recipe;
    r.method = name.ends_with("-uhf")    ? scf::Method::uhf
               : name.ends_with("-rohf") ? scf::Method::rohf
                                         : scf::Method::rhf;
    const std::string kind = name.substr(0, name.find('-'));
    const auto set = [&](Index open, std::vector<std::string> elements,
                         std::vector<std::array<std::string, 3>> at) {
        r.open = open;
        r.elements = std::move(elements);
        r.positions = std::move(at);
    };
    // Those with a slanted axis or without a symmetry are for the noise, the others for the group.
    if (kind == "water")
        set(0, {"O", "H", "H"},
            {{"0.0625", "-0.03125", "0.125"},
             {"0.25", "1.4375", "-0.875"},
             {"-0.125", "-1.375", "-0.9375"}});
    else if (kind == "nh2") { // 2B1
        set(1, {"N", "H", "H"},
            {{"0.02", "0.05", "0"}, {"1.55", "0", "1.20"}, {"-1.45", "0", "1.15"}});
        r.exchange = true;
        r.odd = {1, 0};
    } else if (kind == "ch2") {
        set(2, {"C", "H", "H"},
            {{"0", "0.03", "0"}, {"1.90", "0", "0.62"}, {"-1.80", "0", "0.70"}});
        r.odd = {1, 0};
    } else if (kind == "hf")
        set(0, {"F", "H"}, {{"0", "0", "0"}, {"0.10", "0.20", "1.72"}});
    else if (kind == "n2")
        set(0, {"N", "N"}, {{"0", "0", "0"}, {"0.10", "0.20", "2.07"}});
    else if (kind == "c2h4")
        set(0, {"C", "C", "H", "H", "H", "H"},
            {{"1.2661", "0", "0"},
             {"-1.2661", "0", "0"},
             {"2.3055", "1.7574", "0"},
             {"2.3055", "-1.7574", "0"},
             {"-2.3055", "1.7574", "0"},
             {"-2.3055", "-1.7574", "0"}});
    else if (kind == "water2")
        set(0, {"O", "H", "H", "O", "H", "H"},
            {{"0", "0", "0"},
             {"0", "1.43", "1.11"},
             {"0", "-1.43", "1.11"},
             {"5.5", "0", "0"},
             {"5.5", "1.43", "1.11"},
             {"5.5", "-1.43", "1.11"}});
    else if (kind == "ch3")
        set(1, {"C", "H", "H", "H"},
            {{"0", "0", "0"},
             {"2.04", "0", "0"},
             {"-1.02", "1.7667", "0"},
             {"-1.02", "-1.7667", "0"}});
    else if (kind == "nh3")
        set(0, {"N", "H", "H", "H"},
            {{"0", "0", "0"},
             {"1.77", "0", "0.72"},
             {"-0.885", "1.532864965", "0.72"},
             {"-0.885", "-1.532864965", "0.72"}});
    else if (kind == "h2o")
        set(0, {"O", "H", "H"}, {{"0", "0", "0"}, {"0", "1.43", "1.11"}, {"0", "-1.43", "1.11"}});
    else if (kind == "ch4")
        set(0, {"C", "H", "H", "H", "H"},
            {{"0", "0", "0"},
             {"1.19", "1.19", "1.19"},
             {"1.19", "-1.19", "-1.19"},
             {"-1.19", "1.19", "-1.19"},
             {"-1.19", "-1.19", "1.19"}});
    else if (kind == "no2")
        set(1, {"N", "O", "O"}, {{"0", "0", "0"}, {"2.08", "0", "0.88"}, {"-2.08", "0", "0.88"}});
    else if (kind == "h6") { // regressions/M000006/mp2-rhf-h6-chain
        set(0, std::vector<std::string>(6, "H"), {});
        for (int k = 0; k < 6; ++k)
            r.positions.push_back({"0", "0", std::to_string(k)});
    } else
        throw std::runtime_error("no molecule " + name);
    r.symmetry_distance = "1e-6"; // of ammonia
    r.name = name + (x.factor == "1" ? "" : " times " + x.factor) + ", " + basis;
    r.basis = basis;
    r.data = data;
    return x;
}

template <RealScalar R> Narrow off(const Matrix<R>& a, const Matrix<Wide>& b) {
    Wide most(0);
    for (Index q = 0; q < b.columns(); ++q)
        for (Index p = 0; p < b.rows(); ++p)
            most = math::max(most, Wide(math::abs(Wide(convert<Wide>(a(p, q)) - b(p, q)))));
    return math::convert<Narrow>(most);
}
template <RealScalar R> R last(const CcGradientRun<R>& run) {
    return run.multiplier_history.empty() ? R(0) : run.multiplier_history.back().residual;
}

// The options with one threshold loosened; the residual alone decides when an iteration stops.
struct Loosened {
    std::string what;
    CcGradientOptions<Narrow> options;
    bool amplitudes;
};
std::vector<Loosened> loosened(const CcGradientOptions<Narrow>& standard) {
    std::vector<Loosened> out;
    for (const bool amplitudes : {true, false})
        for (const Index diis : {8, 0})
            for (const char* threshold : {"1e-5", "1e-6", "1e-7", "1e-8"}) {
                auto o = standard;
                (amplitudes ? o.amplitudes.residual : o.multiplier_residual) =
                    parse_decimal<Narrow>(threshold);
                if (amplitudes)
                    o.amplitudes.energy_change = Narrow(1);
                o.amplitudes.diis_size = diis;
                o.amplitudes.max_iterations = o.multiplier_iterations = 2000;
                out.push_back({std::string(amplitudes ? "t " : "lambda ") + threshold + ", DIIS " +
                                   std::to_string(diis),
                               o, amplitudes});
            }
    return out;
}

void noise(const Input& x) {
    const Point<Wide> exact(x.recipe, places<Wide>(x));
    const Point<Narrow> p(x.recipe, places<Narrow>(x));
    std::cout << x.recipe.name << ", core " << x.core << ", states " << check_state(x.recipe, exact)
              << "; " << check_state(x.recipe, p) << ", E_SCF apart by "
              << text(Wide(convert<Wide>(p.result.total) - exact.result.total)) << std::endl;
    for (const cc::GradientModel model : both_models) {
        const auto patient = [&]<RealScalar R>(CcGradientOptions<R> o) { // stretched molecules
            o.amplitudes.max_iterations = o.multiplier_iterations = 2000;
            return o;
        };
        const auto wanted =
            cc_gradient_run<Wide>(point_of(exact), patient(default_options(exact, model, x.core)));
        const auto standard = patient(default_options(p, model, x.core));
        const auto usual = cc_gradient_run<Narrow>(point_of(p), standard);
        const Narrow floor = off(usual.gradient.total, wanted.gradient.total);
        const std::string head =
            "| " + x.recipe.name + ", " + std::to_string(x.core) + " | " + name_of(model) + " | ";
        std::cout << head << "defaults | " << text(usual.residual.residual) << ' '
                  << text(last(usual)) << ' ' << text(usual.response.response.residual) << ' '
                  << text(p.result.history.back().max_residual) << " | " << text(floor)
                  << " | | norms " << text(usual.amplitudes.singles_norm) << ' '
                  << text(usual.amplitudes.doubles_norm) << ' '
                  << text(usual.multipliers.singles_norm) << ' '
                  << text(usual.multipliers.doubles_norm) << std::endl;
        for (const auto& [what, options, amplitudes] : loosened(standard)) {
            CcGradientRun<Narrow> run;
            try {
                run = cc_gradient_run<Narrow>(point_of(p), options);
            } catch (const Error& e) { // without DIIS some stretched molecules do not converge
                std::cout << head << what << " | refused: " << e.what() << std::endl;
                continue;
            }
            const Narrow error = off(run.gradient.total, wanted.gradient.total),
                         residual = amplitudes ? run.residual.residual : last(run);
            std::cout << head << what << " | " << text(residual) << " | " << text(error) << " | "
                      << text(Narrow(error / residual)) << " | others "
                      << text(Narrow(floor / error)) << std::endl;
        }
    }
}

template <RealScalar R> void checks(const Input& x) {
    const Point<R> p(x.recipe, places<R>(x));
    using enum cc::Formulation;
    std::vector<cc::Formulation> forms{spin_orbital};
    if (x.recipe.method == scf::Method::rhf)
        forms.push_back(closed_shell);
    for (const cc::Formulation form : forms)
        for (const cc::GradientModel model : both_models) {
            auto o = default_options(p, model, x.core);
            o.formulation = form;
            const auto run = cc_gradient_run<R>(point_of(p), o);
            CheckShares<R> shares;
            shares.add(run);
            std::cout << "| " << scalar_traits<R>::name << " | " << x.recipe.name << ", "
                      << p.problem.overlap.rows() << " functions, core " << x.core
                      << (form == closed_shell ? ", closed" : ", blocks") << " | " << name_of(model)
                      << " | " << text(shares.energy) << " | " << text(shares.trace) << " | ";
            if (run.plan.triples > 0) {
                const CcTriplesRecord<R>& t = *run.triples;
                std::cout << text(R(math::abs(R(t.second_energy - t.correction)) /
                                    t.energy_limits[0]))
                          << " | " << text(R(t.energy_limits[0] / math::abs(t.correction))) << " | "
                          << text(t.correction);
            }
            std::cout << " |" << std::endl;
        }
}

void covariance(const Input& x) {
    Point<Narrow> p(x.recipe, places<Narrow>(x), true);
    p.gradient.enforce_symmetry = false; // the defect is wanted, also above its gate
    std::cout << x.recipe.name << ", core " << x.core << ", group " << p.group->name << std::endl;
    for (const cc::GradientModel model : both_models) {
        const auto standard = default_options(p, model, x.core);
        auto all = loosened(standard);
        all.insert(all.begin(), {"defaults", standard, true});
        for (const auto& [what, options, amplitudes] : all) {
            const auto run = cc_gradient_run<Narrow>(point_of(p), options);
            const Narrow defect = run.gradient.diagnostics.symmetry_defect.value(),
                         sum = run.residual.residual + last(run);
            std::cout << "| " << x.recipe.name << " | " << name_of(model) << " | " << what << " | "
                      << text(sum) << " | " << text(run.response.response.residual) << " | "
                      << text(defect) << " | " << text(run.gradient.covariance_gate) << " | "
                      << text(Narrow(defect / run.gradient.covariance_gate)) << " | "
                      << text(Narrow(defect / sum)) << " |" << std::endl;
        }
    }
}

void chain(const Input& x) {
    const Point<Wide> exact(x.recipe, places<Wide>(x));
    const Point<Narrow> p(x.recipe, places<Narrow>(x));
    const auto& s = p.reduction.spectrum;
    std::cout << x.recipe.name << ", condition number " << text(Narrow(s(s.size() - 1) / s(0)))
              << ", dropped " << p.reduction.dropped.columns() << std::endl;
    const auto line = [&](const char* model, const auto& found, const auto& wanted,
                          const Narrow& raw, const Wide& exact_raw) {
        const Wide energy = math::abs(Wide(convert<Wide>(raw) - exact_raw));
        std::cout << "| " << model << " | " << text(off(found.total, wanted.total)) << " | "
                  << text(off(found.two_electron_nonseparable, wanted.two_electron_nonseparable))
                  << " | " << text(energy) << " |" << std::endl;
    };
    const auto a = mp2_gradient_run<Narrow>(view(p), with<Narrow>(x.core));
    const auto b = mp2_gradient_run<Wide>(view(exact), with<Wide>(x.core));
    line("MP2", a.gradient, b.gradient, a.energy.total, b.energy.total);
    for (const cc::GradientModel model : both_models) {
        const auto d =
            cc_gradient_run<Wide>(point_of(exact), default_options(exact, model, x.core));
        auto o = default_options(p, model, x.core);
        for (const char* threshold : {"", "1e-9", "1e-8"}) { // the first is the default
            if (*threshold != 0)
                o.amplitudes.residual = o.multiplier_residual = parse_decimal<Narrow>(threshold);
            try {
                const auto c = cc_gradient_run<Narrow>(point_of(p), o);
                std::cout << "residuals " << text(c.residual.residual) << ' ' << text(last(c))
                          << ' ';
                line(name_of(model), c.gradient, d.gradient, c.total, d.total);
            } catch (const Error& e) {
                std::cout << name_of(model) << ": " << e.what() << std::endl;
            }
        }
    }
}
} // namespace

int main(int argc, char** argv) {
    try {
        check(argc == 6, "usage: see the head of the source");
        establish_numerical_context({.mpfr_precision_bits = 256});
        const std::string mode = argv[2];
        Input x = molecule(argv[3], argv[4], argv[1]);
        x.core = std::stoi(argv[5]);
        if (mode == "noise")
            noise(x);
        else if (mode == "covariance")
            covariance(x);
        else if (mode == "chain")
            chain(x);
        else if (mode == "checks:binary32")
            checks<std::type_identity_t<Binary32>>(x);
        else if (mode == "checks:binary64")
            checks<Narrow>(x);
        else if (mode == "checks:binary128")
            checks<Wide>(x);
        else if (mode == "checks:mpfr")
            checks<std::type_identity_t<MultiPrecision>>(x);
        else
            check(false, "no such mode");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
