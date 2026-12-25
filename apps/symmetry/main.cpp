#include "mahoqc/integrals/integrals.hpp"
#include "mahoqc/io/output.hpp"
#include "mahoqc/io/sidecar.hpp"
#include "mahoqc/linalg/backend_control.hpp"
#include "mahoqc/scf/scf.hpp"
#include "mahoqc/symmetry/species.hpp"

#include "../common/version.hpp"

#include <chrono>
#include <cstdlib>
#include <iostream>
#include <unistd.h>

namespace {
using namespace mahoqc;
using namespace mahoqc::symmetry;
using J = io::JsonValue;
constexpr std::string_view program = "mahoqc-symmetry";
constexpr std::string_view threshold = "symmetry_distance";
constexpr std::initializer_list<std::string_view> geometry_limits{threshold};
constexpr std::initializer_list<std::string_view> basis_limits{threshold, "overlap_eigenvalue"};
#include "../common/symmetry.hpp"
using namespace group_io;
io::LinearAlgebraBackEnd backend() {
    io::LinearAlgebraBackEnd result{linalg::backend_description(), std::nullopt};
    try {
        result.threads = linalg::backend_threads();
    } catch (const Error&) {
    }
    return result;
}
#include "../common/basis.hpp"
#include "catalogue.hpp"

template <RealScalar Real>
J calculate(const io::InputDocument& doc, const J& common, io::OutputParts& parts,
            std::string& detected) {
    parts.provenance = io::provenance_record(program, io::scalar_type_record<Real>(), backend());
    const auto thresholds = [](J t, J b) {
        J a = J::object();
        a.add(threshold, std::move(t));
        a.add("symmetry_arithmetic", std::move(b));
        return a;
    };
    parts.thresholds = thresholds({}, {});
    const auto input = io::read_input<Real>(common, doc.source,
                                            common.find("basis") ? basis_limits : geometry_limits);
    parts.input = input.echo;
    const J* controls = doc.json.find("symmetry");
    if (controls)
        io::require_known_keys(*controls, {"subgroup", "point_group"}, "symmetry");
    const auto mol = mahoqc::system::make_molecule(input.system);
    const auto request = subgroup(controls);
    Options<Real> options;
    const auto& numerics = input.settings.numerics;
    if (numerics.thresholds.find(threshold))
        options.distance = io::read_threshold<Real>(numerics, threshold, Real(0));
    detected = "undetermined";
    const auto* target = controls ? controls->find("point_group") : nullptr;
    std::optional<Realization<Real>> realized;
    if (target)
        realized = realize(mol, io::read_string(*target, "symmetry.point_group"), options);
    const auto g = realized ? std::move(realized->detected) : detect(mol, options);
    detected = g.name;
    if (g.rank)
        parts.thresholds = thresholds(io::real_value(g.distance), io::real_value(g.arithmetic));
    const auto projection = realized ? std::move(realized->projection) : symmetrize(mol, g);
    J results = J::object();
    J& out = results.add("symmetry", J::object());
    group_io::geometry(out, g, projection, target, true);
    const auto report = [&](const PointGroup<Real>& h) {
        out.add("working_group", J::string(h.name));
        out.add("working", descriptor(h));
    };
    std::optional<PointGroup<Real>> subgroup_action;
    if (request)
        subgroup_action = select_subgroup(g, *request);
    const PointGroup<Real>& working = request ? *subgroup_action : g;
    report(working);
    out.add("selection", J::string(request ? "requested" : "full"));
    const auto set = decompose(working);
    out.add("species", catalogue_record(set, std::ssize(working.operations)));
    if (!input.basis.is_null())
        basis_job(input, projection.molecule, working, set, parts, results, out);
    io::check_output_directory(input.settings.output);
    return results;
}
J run(const io::InputDocument& doc, io::OutputParts& parts, std::string& detected) {
    const J& common = doc.json;
    io::require_known_keys(common, {"schema", "system", "numerics", "output", "symmetry", "basis"},
                           "");
    const auto settings = io::read_run_settings(
        common, doc.source, common.find("basis") ? basis_limits : geometry_limits);
    try {
        linalg::set_backend_threads(settings.numerics.threads);
    } catch (const Error& e) {
        if (e.kind() == ErrorKind::invalid_input ||
            (e.kind() == ErrorKind::unsupported && backend().threads))
            io::throw_invalid_input("numerics.threads", e.what());
        throw;
    }
    establish_numerical_context(settings.numerics.numerical_context());
    const auto& type = settings.numerics.scalar_type;
    if (type == "binary32")
        return calculate<Binary32>(doc, common, parts, detected);
    if (type == "binary64")
        return calculate<Binary64>(doc, common, parts, detected);
#ifdef MAHOQC_ENABLE_BINARY128
    if (type == "binary128")
        return calculate<Binary128>(doc, common, parts, detected);
#endif
#ifdef MAHOQC_ENABLE_MPFR
    if (type == "mpfr")
        return calculate<MultiPrecision>(doc, common, parts, detected);
#endif
    throw Error(ErrorKind::unsupported, "Unavailable scalar type");
}
} // namespace
int main(int argc, char** argv) {
    if (const std::optional<int> status = app::answer_version(argc, argv, program))
        return *status;
    io::OutputParts parts;
    parts.run.started = std::chrono::system_clock::now();
    const auto start = std::chrono::steady_clock::now();
    const auto finish = [&]() {
        parts.run.wall_time = std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - start);
    };
    J output;
    std::string detected;
    int status = 0;
    try {
        parts.provenance = io::provenance_record(program, J(), backend());
        if (argc != 2)
            throw Error(ErrorKind::invalid_input, "usage: mahoqc-symmetry <input.json> or -");
        J results = run(io::load_input_document(argv[1]), parts, detected);
        finish();
        output = io::success_document(parts, std::move(results));
    } catch (...) {
        auto report = io::error_report(std::current_exception());
        if (!detected.empty())
            report.message = "Detected group: " + detected + "; " + report.message;
        finish();
        output = io::error_document(parts, report);
        status = 1;
    }
    std::cout << io::write_json(output) << std::flush;
    return std::cout ? status : 1;
}
