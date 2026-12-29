// The evaluator of scf_gradient with the function of the second order, as the optimizer and the
// finite-difference Hessian call it. docs/verification/mp2-gradients.md, "Tests of the evaluator
// and the programs"; what needs an input key belongs to the programs. The parts are in the headers
// mp2_path_points, _exchange, _records, _failures and _drivers; _run has what they share.
#include "mp2_path_run.hpp" // first: it gives other names to calls of the library

#include "mp2_path_drivers.hpp"
#include "mp2_path_exchange.hpp"
#include "mp2_path_failures.hpp"
#include "mp2_path_points.hpp"
#include "mp2_path_records.hpp"

#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/linalg/backend_control.hpp"

#include <iostream>

using namespace mahoqc;
using namespace mahoqc::app::test;

int main(int argc, char** argv) {
    try {
        check(argc == 3, "MODE and binary32, binary64, binary128, binary, 256 or 512");
        std::string mode = argv[1], only;
        const std::string type = argv[2];
        if (const std::size_t colon = mode.find(':'); colon != std::string::npos) {
            only = mode.substr(colon + 1);
            mode = mode.substr(0, colon);
        }
        establish_numerical_context({.mpfr_precision_bits = type == "512" ? 512 : 256});
        linalg::set_backend_threads(1);
        int types = 0;
        // Parts, for the time with sanitizers.
        Index cases = 0; // of the selected part; a name that selects nothing is an error
        const auto part = [&](std::string_view name) {
            const bool chosen = only.empty() || only == name;
            cases += chosen ? 1 : 0;
            return chosen;
        };
        const auto select = [&](std::string_view name) { return only.empty() || only == name; };
        const auto run = [&]<RealScalar R>(std::type_identity<R>) {
            // MODE, MODE:REFERENCE, MODE:REFERENCE:CORE,
            // MODE:REFERENCE:MOLECULE or MODE:REFERENCE:MOLECULE:CORE
            const auto each = [&](const Recipe& recipe, std::initializer_list<Index> cores,
                                  const auto& f) {
                const std::string name = method_name(recipe.method);
                for (const Index core : cores)
                    if (select(name) || select(name + ":" + std::to_string(core)) ||
                        select(name + ":" + recipe.name) ||
                        select(name + ":" + recipe.name + ":" + std::to_string(core))) {
                        ++cases;
                        f(recipe, core);
                    }
            };
            if (mode == "points") {
                const auto f = [](const Recipe& x, Index core) { points<R>(x, core); };
                each(water(), {0, 1, 2, 3, 5}, f);
                each(hydroxyl(uhf), {0, 1}, f);
                each(amidogen(rohf), {0, 1}, f);
                each(hydrogens(rohf), {0, 1}, f);
                each(lithium_hydride_cation(uhf), {1}, f);
                each(lithium_hydride_cation(rohf), {1}, f);
            } else if (mode == "limiting") {
                const auto f = [](const Recipe& x, Index) { limiting_space<R>(x); };
                each(lithium_hydride_cation(uhf), {1}, f);
                each(lithium_hydride_cation(rohf), {1}, f);
            } else if (mode == "exchange") {
                const auto f = [](const Recipe& x, Index core) {
                    exchange<R>(x, core, Part::turned);
                };
                each(water(), {1, 2}, f);
                each(hydroxyl(uhf), {1}, f);
                each(amidogen(rohf), {1}, f);
                if (part("drivers"))
                    exchange_in_drivers<R>();
                if (part("proton"))
                    proton<R>();
            } else if (mode == "swapped") {
                const auto f = [](const Recipe& x, Index core) {
                    exchange<R>(x, core, Part::swapped);
                };
                each(water(), {1, 2}, f);
                each(hydroxyl(uhf), {1}, f);
                each(amidogen(rohf), {1}, f);
            } else if (mode == "one-sided") {
                const auto f = [](const Recipe& x, Index core) {
                    exchange<R>(x, core, Part::sides);
                };
                each(water(), {1, 2}, f);
                each(hydroxyl(uhf), {1}, f);
                each(amidogen(rohf), {1}, f);
            } else if (mode == "refused") {
                const auto f = [](const Recipe& x, Index core) { refused_by_hand<R>(x, core); };
                each(lithium_hydride_cation(rohf), {1}, f);
                each(water(), {1}, f);
                each(hydroxyl(uhf), {1}, f);
                each(amidogen(rohf), {1}, f);
            } else if (mode == "store") {
                if (part("records")) {
                    kept_records<R>();
                    summary<R>();
                }
                if (part("observations"))
                    observations<R>();
                if (part("noise")) {
                    noise<R>();
                    without_method<R>();
                }
            } else if (mode == "failures") {
                if (part("steps"))
                    failures<R>();
                if (part("order"))
                    failures_in_order<R>();
                if (part("outside"))
                    failures_outside<R>();
                if (part("optimizer"))
                    failures_in_drivers<R>(true);
                if (part("hessian"))
                    failures_in_drivers<R>(false);
            } else if (mode == "symmetry") {
                const auto f = [](const Recipe& x, Index) { symmetry_on<R>(x); };
                each(symmetric_recipe(rhf), {1}, f);
                each(symmetric_recipe(rohf), {1}, f);
                for (const scf::Method method : {rhf, uhf, rohf})
                    if (part("memory:" + method_name(method)))
                        displaced_memory<R>(symmetric_recipe(method));
            } else if (mode == "observed") {
                if (part("final"))
                    observed_optimizer<R>(true);
                if (part("refused"))
                    observed_optimizer<R>(false);
                if (part("hessian"))
                    observed_hessian<R>();
            } else if (mode == "optimization") {
                const auto f = [](const Recipe& x, Index core) {
                    optimization_with_refusal<R>(x, core);
                };
                each(lithium_hydride(), {1}, f);
                each(amidogen(uhf), {1}, f);
                each(amidogen(rohf), {1}, f);
            } else if (mode == "hessian") {
                const auto f = [](const Recipe& x, Index core) { hessian<R>(x, core); };
                each(lithium_hydride(), {1}, f);
                each(amidogen(uhf), {1}, f);
                each(amidogen(rohf), {1}, f);
                if (part("symmetric"))
                    hessian<R>(symmetric_recipe(rhf), 1, true);
            } else {
                check(false, "wrong mode");
            }
            check(cases > 0, "no part " + only + " of " + mode);
            shares<R>().print("path of molecules");
            ++types;
        };
        if (type.starts_with("binary")) {
            const auto wanted = [&](std::string_view name) {
                return type == "binary" || type == name;
            };
            if (wanted("binary32"))
                run(std::type_identity<Binary32>{});
            if (wanted("binary64"))
                run(std::type_identity<Binary64>{});
#if defined(MAHOQC_ENABLE_BINARY128)
            if (wanted("binary128"))
                run(std::type_identity<Binary128>{});
#endif
        } else if (type == "256" || type == "512") {
#if defined(MAHOQC_ENABLE_MPFR)
            run(std::type_identity<MultiPrecision>{});
#endif
        }
        check(types > 0, "no type " + type + " in this build");
        quotients.print();
    } catch (const std::exception& error) {
        std::cerr << "FAILED: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
