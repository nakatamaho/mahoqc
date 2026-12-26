// Write CI-EQ-007 from a successful mahoqc-ci archive. No integral-file reader.
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/io/output.hpp"
#include "mahoqc/io/sidecar.hpp"

#include "../common/version.hpp"

#include <chrono>
#include <filesystem>
#include <iostream>
#include <map>
#include <set>

namespace {
namespace io = mahoqc::io;
namespace fs = std::filesystem;
using io::JsonValue;
using mahoqc::Error;
using mahoqc::ErrorKind;
using mahoqc::Index;
constexpr std::string_view program = "mahoqc-fcidump";

const JsonValue& field(const JsonValue& object, std::string_view name) {
    io::require_kind(object, io::JsonKind::object, "source");
    return io::require_member(object, name, "source");
}
std::string text(const JsonValue& object, std::string_view name) {
    return io::read_string(field(object, name), "source");
}
Index integer(const JsonValue& object, std::string_view name) {
    return io::read_integer(field(object, name), "source");
}
const std::vector<JsonValue>& array(const JsonValue& object, std::string_view name) {
    const auto& value = field(object, name);
    io::require_kind(value, io::JsonKind::array, "source");
    return value.elements();
}
void check(bool ok, const char* message) {
    if (!ok)
        io::throw_invalid_input("source", message);
}

struct Header {
    Index electrons, ms, target;
    std::vector<Index> codes;
    JsonValue map = JsonValue::array();
};
Header header(const JsonValue& request, const JsonValue& results, const JsonValue& input) {
    const auto& ci = field(results, "ci");
    const auto& controls = field(input, "ci");
    const auto& orbitals = field(ci, "orbitals");
    const auto& counts = field(results, "electron_counts");
    const auto& blocking = field(ci, "blocking");
    const Index n = std::ssize(array(orbitals, "active"));
    const Index inactive = std::ssize(array(orbitals, "inactive"));
    const Index alpha = integer(counts, "n_alpha"), beta = integer(counts, "n_beta");
    Header h{};
    h.electrons = integer(orbitals, "active_electrons");
    h.ms = integer(ci, "twice_ms");
    check(io::read_boolean(field(controls, "write_integrals"), "source") &&
              text(ci, "method") == text(controls, "method") &&
              h.ms == integer(controls, "twice_ms") && alpha >= beta && beta >= inactive &&
              alpha - inactive <= n && h.electrons == (alpha - inactive) + (beta - inactive) &&
              h.ms >= -h.electrons && h.ms <= h.electrons && (h.electrons + h.ms) % 2 == 0 &&
              (h.electrons + h.ms) / 2 <= n && (h.electrons - h.ms) / 2 <= n,
          "Inconsistent CI controls or active counts");
    const auto& labels = array(blocking, "labels");
    const auto generators = array(blocking, "generators").size();
    check(generators <= 3 && labels.size() == (std::size_t{1} << generators),
          "Invalid sign subgroup");
    std::map<std::string, Index> codes;
    std::set<Index> seen;
    for (const auto& label : labels) {
        const auto name = text(label, "label");
        const auto& signs = array(label, "characters");
        check(signs.size() == generators, "Invalid generator characters");
        Index code = 0;
        for (std::size_t j = 0; j < generators; ++j) {
            const Index sign = io::read_integer(signs[j], "source");
            check(sign == -1 || sign == 1, "Invalid sign");
            if (sign < 0)
                code |= Index{1} << j;
        }
        check(!name.empty() && code == integer(label, "code") && seen.insert(code).second &&
                  codes.emplace(name, code).second,
              "Inconsistent label catalogue");
        auto entry = JsonValue::object();
        entry.add("code", JsonValue::integer(code + 1));
        entry.add("label", JsonValue::string(name));
        h.map.append(std::move(entry));
    }
    for (const auto& orbital : array(orbitals, "active")) {
        const auto name = text(orbital, "label");
        check(codes.contains(name), "Unknown orbital label");
        h.codes.push_back(codes.at(name));
    }
    std::set<std::string> solved;
    for (const auto& root : array(ci, "roots")) {
        const auto name = text(root, "label");
        check(codes.contains(name) &&
                  (text(controls, "species") == "all" || text(controls, "species") == name),
              "Inconsistent CI root label");
        solved.insert(name);
    }
    check(!solved.empty(), "No CI roots");
    const auto* choice = request.find("species");
    if (!choice && solved.size() != 1)
        io::throw_invalid_input("species", "Select one returned blocking label");
    const std::string name = choice ? io::read_string(*choice, "species") : *solved.begin();
    if (!solved.contains(name))
        io::throw_invalid_input("species", "No root for this label");
    h.target = codes.at(name);
    return h;
}

template <mahoqc::RealScalar R>
JsonValue convert(const JsonValue& source, const io::RunSettings& settings, io::OutputParts& parts,
                  const fs::path& target) {
    parts.provenance = io::provenance_record(program, io::scalar_type_record<R>(), {"none", {}});
    check(field(field(source, "provenance"), "scalar_type") == io::scalar_type_record<R>(),
          "Source scalar type or precision mismatch");
    const auto& results = field(source, "results");
    const auto h = header(parts.input, results, field(source, "input"));
    const auto& core = field(field(results, "ci"), "core_energy");
    check(text(core, "unit") == "hartree", "Expected core energy in hartree");
    const R energy = io::read_real<R>(field(core, "value"), "source");
    const Index n = std::ssize(h.codes);
    const auto read = [&](const char* key, std::size_t rank) {
        const auto& desc = field(field(results, "ci_integrals"), key);
        check(desc.find("file") && array(desc, "shape").size() == rank,
              "Expected CI integral side-car");
        for (const auto& size : array(desc, "shape"))
            check(io::read_integer(size, "source") == n, "Wrong integral dimensions");
        return io::read_array<R>(desc, "source", settings.output.directory, "hartree");
    };
    const auto one = read("one_body", 2), two = read("two_body", 4);
    io::CheckedFileWriter writer(target);
    writer.write("&FCI NORB=" + std::to_string(n) + ", NELEC=" + std::to_string(h.electrons) +
                 ", MS2=" + std::to_string(h.ms) + ",\n ORBSYM=");
    for (Index code : h.codes)
        writer.write(std::to_string(code + 1) + ",");
    writer.write("\n ISYM=" + std::to_string(h.target + 1) + ",\n/\n");
    const auto record = [&](const R& value, Index p, Index q, Index r, Index s) {
        writer.write(mahoqc::format_decimal(value) + " " + std::to_string(p) + " " +
                     std::to_string(q) + " " + std::to_string(r) + " " + std::to_string(s) + "\n");
    };
    // CI-EQ-108: triangular pairs in compound order. DET-EQ-005 is the
    // only omission rule; keep even exact zero if allowed by the labels.
    const auto pair = [&](Index p, Index q) {
        return h.codes[static_cast<std::size_t>(p)] ^ h.codes[static_cast<std::size_t>(q)];
    };
    Index pairs = 0, quartets = 0;
    for (Index p = 0; p < n; ++p)
        for (Index q = 0; q <= p; ++q)
            for (Index r = 0; r <= p; ++r)
                for (Index s = 0; s <= (p == r ? q : r); ++s)
                    if (pair(p, q) == pair(r, s)) {
                        const Index offset = p + n * (q + n * (r + n * s));
                        record(two.values[static_cast<std::size_t>(offset)], p + 1, q + 1, r + 1,
                               s + 1);
                        ++quartets;
                    }
    for (Index p = 0; p < n; ++p)
        for (Index q = 0; q <= p; ++q)
            if (!pair(p, q)) {
                record(one.values[static_cast<std::size_t>(p + n * q)], p + 1, q + 1, 0, 0);
                ++pairs;
            }
    record(energy, 0, 0, 0, 0);
    auto out = JsonValue::object();
    auto& file = out.add("fcidump", JsonValue::object());
    file.add("file", field(parts.input, "file"));
    file.add("sha256", JsonValue::string(writer.commit_exclusive()));
    file.add("two_body_records", JsonValue::integer(quartets));
    file.add("one_body_records", JsonValue::integer(pairs));
    file.add("core_records", JsonValue::integer(1));
    file.add("ms2", JsonValue::integer(h.ms));
    file.add("isym", JsonValue::integer(h.target + 1));
    file.add("labels", h.map);
    return out;
}

JsonValue run(std::string_view argument, io::OutputParts& parts) {
    const auto doc = io::load_input_document(argument);
    parts.input = doc.json;
    io::require_known_keys(parts.input, {"source", "file", "species"}, "");
    const auto path = [&](const char* key) -> fs::path {
        const auto name = io::read_string(io::require_member(parts.input, key, ""), key);
        if (name.empty() || name.find('\0') != std::string::npos)
            io::throw_invalid_input(key, "Invalid path");
        return fs::absolute(doc.source.directory / name);
    };
    const auto archive = path("source"), target = path("file");
    const auto saved = io::load_input_document(archive.string());
    const auto& source = saved.json;
    const auto& schema = field(source, "schema");
    check(text(schema, "name") == io::output_schema_name &&
              integer(schema, "version") == io::output_schema_version &&
              text(source, "status") == "success" &&
              text(field(source, "provenance"), "program") == "mahoqc-ci",
          "Expected a successful mahoqc-ci output");
    const auto settings =
        io::read_run_settings(field(source, "input"), saved.source,
                              {"overlap_eigenvalue", "energy_change", "orbital_gradient",
                               "symmetry_distance", "ci_residual", "ci_energy_change"},
                              {"ci"});
    mahoqc::establish_numerical_context(settings.numerics.numerical_context());
    const auto& type = settings.numerics.scalar_type;
    if (type == "binary32")
        return convert<mahoqc::Binary32>(source, settings, parts, target);
    if (type == "binary64")
        return convert<mahoqc::Binary64>(source, settings, parts, target);
#if defined(MAHOQC_ENABLE_BINARY128)
    if (type == "binary128")
        return convert<mahoqc::Binary128>(source, settings, parts, target);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
    if (type == "mpfr")
        return convert<mahoqc::MultiPrecision>(source, settings, parts, target);
#endif
    throw Error(ErrorKind::unsupported, "Unsupported scalar type", "source");
}
} // namespace

int main(int argc, char** argv) {
    if (const std::optional<int> status = mahoqc::app::answer_version(argc, argv, program))
        return *status;
    io::OutputParts parts;
    parts.run.started = std::chrono::system_clock::now();
    const auto start = std::chrono::steady_clock::now();
    const auto finish = [&] {
        parts.run.wall_time = std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now() - start);
    };
    int status = 0;
    try {
        parts.provenance = io::provenance_record(program, {}, {"none", {}});
        parts.thresholds = JsonValue::object();
        if (argc != 2)
            throw Error(ErrorKind::invalid_input, "usage: mahoqc-fcidump <input.json> or -");
        auto result = run(argv[1], parts);
        finish();
        std::cout << io::write_json(io::success_document(parts, std::move(result)));
    } catch (...) {
        finish();
        auto report = io::error_report(std::current_exception());
        std::cout << io::write_json(io::error_document(parts, report));
        status = 1;
    }
    std::cout.flush();
    if (!std::cout) {
        std::cerr << program << ": cannot write the output document\n";
        return 1;
    }
    return status;
}
