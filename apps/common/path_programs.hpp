// The method of `method.correlation` for mahoqc-optimize and mahoqc-frequencies. Included after
// scf_driver.hpp and ../scf_gradient/gradient.hpp.
#pragma once

// clang-format off: each file uses the ones before it.
#include "path_program.hpp"
#include "mp2_path_program.hpp"
#include "cc_path_program.hpp"
// clang-format on

namespace {

// Null without correlation. `later_without_symmetry`: whether later evaluations run without
// symmetry although the first one may have it.
template <mahoqc::RealScalar R>
std::shared_ptr<PathProgram<R>> read_path_program(const io::Input<R>& input, io::OutputParts& parts,
                                                  const mahoqc::system::Molecule<R>& molecule,
                                                  mahoqc::scf::Method method,
                                                  bool later_without_symmetry) {
    const std::string correlation = correlation_of(input.method);
    switch (path_method_of(correlation)) {
    case PathMethodKind::mp2:
        return std::make_shared<Mp2PathProgram<R>>(input, parts, molecule, later_without_symmetry);
    case PathMethodKind::cc:
        return std::make_shared<CcPathProgram<R>>(input, parts, molecule, method, correlation);
    case PathMethodKind::none:
        break;
    }
    return nullptr;
}

} // namespace
