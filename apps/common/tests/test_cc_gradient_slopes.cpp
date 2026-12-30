// The gradients of CCSD and CCSD(T) against differences of energies with 512 bits, the decisive
// test of docs/verification/cc-gradients.md, "Part D": water and NH2 in STO-3G, RHF, UHF and ROHF,
// without and with one frozen orbital, three components each. Every component is a test of its own;
// all of them are long checks.
#include "cc_gradient_points.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <iostream>

// Usage: test_cc_gradient_slopes DATA_DIRECTORY water|nh2-uhf|nh2-rohf[-core] 0x|1z|2y
int main(int argc, char** argv) {
    using namespace mahoqc;
    using namespace mahoqc::app;
    using namespace mahoqc::app::test;
    using R = std::type_identity_t<MultiPrecision>;
    try {
        check(argc == 4, "wrong arguments");
        establish_numerical_context({.mpfr_precision_bits = 512});
        std::string system = argv[2];
        const std::string component = argv[3];
        const Index core = system.ends_with("-core") ? 1 : 0;
        if (core == 1)
            system.resize(system.size() - 5);
        check(system == "water" || system == "nh2-uhf" || system == "nh2-rohf", "no such system");
        check(component == "0x" || component == "1z" || component == "2y", "no such component");
        using enum scf::Method;
        Recipe r = planned_molecule(system.substr(0, system.find('-')),
                                    system == "water"     ? rhf
                                    : system == "nh2-uhf" ? uhf
                                                          : rohf,
                                    argv[1]);
        if (r.open == 1) { // 2B1, the ground state
            r.odd = {1, 0};
            r.exchange = true;
        }
        r.name = system;
        CcCenter<R> center(r, core, {both_models.begin(), both_models.end()});
        center.shares.print();
        center.difference(static_cast<std::size_t>(component[0] - '0'),
                          static_cast<std::size_t>(component[1] - 'x'));
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
