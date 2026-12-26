// The handover of the limit for a missing invariance from the adaptation to the SCF in the driver
// of all executables built on the SCF (docs/verification/scf.md, "Metric step"): first
// adaptation, and the second one after a descent to a subgroup. The fixture is that of the
// record, four H atoms on a line with one dropped mode, where the limit, 112 e, lies between the
// gates of three and of four functions and so differs from every other limit.
#include <array>
#include <string_view>

namespace {
constexpr std::string_view program_name = "test_scf_symmetry";
constexpr std::array<std::string_view, 1> restart_programs{"mahoqc-scf"};
constexpr std::string_view restart_source_description = "mahoqc-scf";
} // namespace

#include "../scf_driver.hpp"

#include "mahoqc/core/scalar_traits.hpp"

#include <stdexcept>

namespace {

// The header is written for a main program, which uses all of it.
[[maybe_unused]] constexpr auto driver = &scf_driver_main<NoExtension>;

void check(bool ok, const char* message) {
    if (!ok) { throw std::runtime_error(message); }
}

template <mahoqc::RealScalar R> void handover() {
    io::Input<R> input;
    input.echo = JsonValue::object();
    input.settings.numerics.thresholds = JsonValue::object();
    input.system.geometry.unit = io::LengthUnit::bohr;
    mahoqc::basis::BasisInput shells;
    shells.functions = mahoqc::basis::FunctionKind::spherical;
    for (const int tenths : {0, 5, 9, 15}) {
        io::Atom<R> atom;
        atom.element = "H";
        atom.position = {R(0), R(0), R(R(tenths) / R(10))};
        shells.shells.push_back({std::ssize(input.system.geometry.atoms), 0, {"0.52"}, {"1"}, "basis"});
        input.system.geometry.atoms.push_back(atom);
    }
    const auto molecule = mahoqc::system::make_molecule(input.system);
    io::OutputParts parts;
    parts.input = JsonValue::object();
    parts.thresholds = JsonValue::object();
    auto options = scf::default_options<R>();
    std::string detected;
    Spatial<R> spatial(input, molecule, parts, options, detected);
    mahoqc::basis::DataUse use;
    const auto basis = mahoqc::basis::make_basis_set(molecule, shells, {}, use);
    const auto overlap = mahoqc::integrals::overlap(molecule, basis);
    scf::Orthogonalization<R> reduced = scf::reduce_overlap<R>(overlap.view(), R(R(1) / R(200)));
    const auto start = reduced.x.clone();
    const R e = mahoqc::scalar_traits<R>::epsilon();
    const R expected = e * (reduced.spectrum(3) / reduced.spectrum(1));
    check(reduced.x.columns() == 3 && expected > R(R(111) * e) && expected < R(R(113) * e), "fixture");
    const auto handed_over = [&](const char* message) {
        check(spatial.view.invariance == expected && spatial.adapted.invariance == expected &&
                  spatial.view.transform == &spatial.adapted.retained,
              message);
        for (Index j = 0; j < 3; ++j) {
            for (Index i = 0; i < 4; ++i) { check(spatial.adapted.frame(i, j) == start(i, j), "frame"); }
        }
    };
    const scf::Blocking<R>& view = spatial.prepare(basis, overlap, reduced.x);
    check(&view == &spatial.view && spatial.working.name == "Cinfv", "first adaptation");
    handed_over("invariance limit of the first adaptation");
    for (Index j = 0; j < 3; ++j) {
        for (Index i = 0; i < 4; ++i) { check(reduced.x(i, j) == start(i, j), "X is not changed"); }
    }
    spatial.view.invariance = R(0);
    view.descend({0, 0, 0, 1});
    check(spatial.working.name == "C2v", "descent");
    handed_over("invariance limit after the descent");
}

} // namespace

int main() {
    try {
        mahoqc::establish_numerical_context({.mpfr_precision_bits = 256});
        mahoqc::linalg::set_backend_threads(1);
        handover<mahoqc::Binary32>();
        handover<mahoqc::Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
        handover<mahoqc::Binary128>();
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        handover<mahoqc::MultiPrecision>();
#endif
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    std::cout << "all checks passed\n";
    return 0;
}
