#pragma once
#include "mahoqc/gausslet_product/plan.hpp"
#include "mahoqc/system/elements.hpp"
#include "probe.hpp"

#include <array>
#include <string>
#include <utility>

// A molecule and the request of a plan as the probes of the module read them.

namespace mahoqc::gausslet_product::testing {

using gausslet::probe::count;
using gausslet::probe::number;
using gausslet::probe::word;

template <RealScalar Real> io::SystemInput<Real> read_system() {
    io::SystemInput<Real> input;
    const Index nuclei = count(0, 100);
    Index electrons = 0;
    for (Index a = 0; a < nuclei; ++a) {
        const int z = static_cast<int>(count(1, 118));
        electrons += z;
        io::Atom<Real> atom;
        atom.element = std::string(system::element_symbol(z));
        for (Real& x : atom.position)
            x = number<Real>();
        input.geometry.atoms.push_back(std::move(atom));
    }
    input.multiplicity = 1 + electrons % 2;
    return input;
}

template <RealScalar Real> ProductRequest<Real> read_request() {
    ProductRequest<Real> r{number<Real>(), number<Real>(), number<Real>(), Real(1), {}, {0}, {}};
    if (word() == "margin") {
        r.box = number<Real>();
    } else {
        std::array<SiteLabels, 3> sites;
        for (SiteLabels& s : sites) {
            s.first = count();
            s.last = count();
        }
        r.box = sites;
    }
    for (OnSites& x : r.alignment)
        x = word() == "both" ? OnSites::both : OnSites::first;
    r.accuracy.bits = count();
    r.accuracy.more_sites = count();
    r.accuracy.more_nodes = count();
    r.sum.tolerance = number<Real>();
    r.sum.range = number<Real>();
    r.sum.last_node = number<Real>();
    return r;
}

} // namespace mahoqc::gausslet_product::testing
