// The active space of an output document of mahoqc-gausslet-mp2 with its integrals, and through it
// the determinant of mahoqc-gausslet-scf, docs/design/gausslet-cc.md, "Program".
#pragma once

#include "../common/gausslet_reference.hpp"

#include "mahoqc/gausslet_cc/outside.hpp"

#include <algorithm>
#include <filesystem>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace mahoqc::app::gausslet_cc_program {

template <RealScalar Real, RealScalar Work> struct GivenSpace {
    GaussletReference<Real, Work> reference;
    linalg::Matrix<Real> orbitals; // of the active space, on the sites
    linalg::Matrix<Real> rotation; // from the exported to the canonical occupied orbitals
    gausslet_mp2::ActiveHamiltonian<Real> integrals;
    Real correlation; // of the second order in the active space
    // Of the whole basis: from a step, or exact with the deviation zero because the first space was
    // the whole empty one. Empty if the run had neither.
    std::optional<gausslet_cc::WholeSecondOrder<Real>> whole;
    std::optional<Real> left; // estimate of what that step leaves
};

namespace detail {

using app::detail::Place;

// The path of the export, and its digest for a check of the bytes that are read.
struct Export {
    std::filesystem::path path;
    std::string sha256;
};

template <RealScalar Real, RealScalar Work>
Export parse_space(const std::filesystem::path& path, Index occupied,
                   GivenSpace<Real, Work>& result, io::JsonValue& files) {
    const std::string bytes = app::detail::document_bytes(path);
    const io::JsonValue json = io::parse_json(bytes);
    const std::filesystem::path directory = path.parent_path();
    const Place document{&json, ""};
    app::detail::expect_run_of(document, "mahoqc-gausslet-mp2");
    app::detail::expect_same_type<Real>(document);
    const Place results = document["results"], active = results["active_space"];
    active.expect(!active.value->is_null(),
                  "The run wrote no active space; use gausslet_mp2.active with integrals");
    const Place two_body = active["two_body"];
    two_body.expect(!two_body.value->is_null(),
                    "The run wrote no integrals; use gausslet_mp2.active.integrals");
    const Place order = active["order"];
    order.expect(order.text() == order_of_integrals, "Another order of the integrals");
    const Place frozen = active["frozen"], holes = active["occupied"];
    frozen.expect(frozen.integer() == 0,
                  "The run had a frozen core; coupled cluster here correlates all electrons");
    holes.expect(holes.integer() == occupied, "Not the electrons of the molecule");
    const Index size = active["active"].integer();
    const std::vector<Index> orbitals = [&] {
        const Place shape = active["orbitals"]["shape"];
        std::vector<Index> found;
        for (std::size_t k = 0; k < shape.size(); ++k)
            found.push_back(shape[k].integer());
        shape.expect(found.size() == 2 && found[0] > 0 && found[1] == size && size > 0,
                     "Not the shape of the active orbitals");
        return found;
    }();
    const Index functions = orbitals[0];

    const Place energy = results["energy"], step = results["step"];
    result.correlation = active["correlation"].hartree<Real>();
    if (!step.value->is_null()) {
        result.whole = {energy["correlation"].hartree<Real>(),
                        step["standard_deviation"].hartree<Real>()};
        if (const Place left = step["left"]; !left.value->is_null())
            result.left = left["magnitude"].hartree<Real>();
    } else if (results["space"]["kept"].integer() == functions - occupied) {
        result.whole = {energy["correlation"].hartree<Real>(), Real(0)};
        result.left = Real(0);
    }

    // The export that the run has read is the first entry, and its key is relative to the directory
    // of this document.
    const Place read = document["provenance"]["data_files"];
    read.expect(read.size() > 0 && read[0]["kind"].text() == "gausslet_reference",
                "No record of the reference");
    const Export exported{
        directory / document["input"]["gausslet_mp2"]["reference"].text(),
        read[0]["sha256"].text(),
    };

    app::detail::add_file(files, "gausslet_space", "mahoqc-gausslet-mp2", path.filename().string(),
                          io::sha256_hex(bytes));
    const FileRecorder record = app::detail::file_recorder(files, "gausslet_space_file");
    const auto named = [&](const char* quantity) -> Place {
        const Place array = active[quantity], file = array["file"];
        file.expect(file.text().find(".gausslet_active_" + std::string(quantity) + ".") !=
                        std::string::npos,
                    "Not the file of this quantity");
        return array;
    };
    const auto matrix = [&](const char* quantity, const char* unit, Index rows,
                            Index columns) -> linalg::Matrix<Real> {
        const Place array = named(quantity);
        return array.matrix<Real>(unit, directory, rows, columns, record);
    };
    const Index m = occupied + size;
    result.orbitals = matrix("orbitals", "dimensionless", functions, size);
    result.rotation = matrix("rotation", "dimensionless", occupied, occupied);
    result.integrals.one_body = matrix("one_body", "hartree", m, m);
    const Place packed = named("two_body");
    io::ArrayData<Real> integrals =
        io::read_array<Real>(*packed.value, packed.location, directory, "hartree");
    record(*packed.value);
    packed["shape"].expect(integrals.shape.size() == 1,
                           "Not the list of the two-electron integrals");
    result.integrals.two_body = std::move(integrals.values);
    try {
        gausslet_cc::detail::check_packed(result.integrals, m);
    } catch (const Error& error) {
        packed["shape"].expect(false, error.what());
    }
    return exported;
}

} // namespace detail

// Both documents with their files, without an application of an operator. The export is that whose
// digest the first document has. `files` keeps what was accepted before a refusal; every refusal
// but those of the molecule is at `key`.
template <RealScalar Real, RealScalar Work>
GivenSpace<Real, Work> read_space(const std::filesystem::path& path, const std::string& key,
                                  Index occupied, const system::Molecule<Real>& molecule,
                                  io::JsonValue& files) {
    GivenSpace<Real, Work> result{};
    const detail::Export exported = app::detail::reading(path, key, [&]() -> detail::Export {
        return detail::parse_space<Real, Work>(path, occupied, result, files);
    });
    result.reference =
        app::read_reference<Real, Work>(exported.path, key, molecule, files, exported.sha256);
    app::detail::reading(path, key, [&] {
        if (result.reference.orbitals.rows() != result.orbitals.rows())
            io::throw_invalid_input("results.active_space.orbitals.shape",
                                    "Not the number of functions of the reference");
    });
    return result;
}

} // namespace mahoqc::app::gausslet_cc_program
