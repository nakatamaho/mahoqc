// The closed-shell determinant and the Hamiltonian of an output document of mahoqc-gausslet-scf, as
// the reference of a correlated calculation, docs/design/gausslet-mp2.md, "Reading the reference".
#pragma once

#include "gausslet_data.hpp"

#include "mahoqc/core/constants.hpp"
#include "mahoqc/gausslet_mp2/reference.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/output.hpp"
#include "mahoqc/system/molecule.hpp"

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <optional>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>
#include <utility>
#include <vector>

namespace mahoqc::app {

// Of the packed integrals of an active space, in the output of mahoqc-gausslet-mp2.
inline constexpr std::string_view order_of_integrals =
    "Functions: occupied orbitals, canonical, frozen ones first, then active virtual orbitals by "
    "level, from zero. (pq|rs) in chemists' order for p <= q, r <= s and pq <= rs with "
    "pq = q(q+1)/2+p is the number rs(rs+1)/2+pq. Every other element is one of these.";

template <RealScalar Real, RealScalar Work> struct GaussletReference {
    gausslet_product::HamiltonianData<Real, Work> hamiltonian;
    // As the solver returned them: the occupied orbitals and c_a . F c_b in row a, column b.
    linalg::Matrix<Real> orbitals, fock;
    // Of the record, in hartree.
    Real energy;           // total
    Real residual;         // norm
    Real energy_allowance; // for two energies of the same solution
    Work rounding; // of an element of F and of the residual, or the typical one of the energy
};

namespace detail {

// A member of the document with its location in it.
struct Place {
    const io::JsonValue* value;
    std::string location;

    Place operator[](std::string_view key) const {
        return {&io::require_member(*value, key, location), io::member_location(location, key)};
    }
    Place operator[](std::size_t k) const {
        return {&value->elements()[k], io::element_location(location, k)};
    }
    std::size_t size() const {
        io::require_kind(*value, io::JsonKind::array, location);
        return value->elements().size();
    }
    const std::string& text() const { return io::read_string(*value, location); }
    Index integer() const { return io::read_integer(*value, location); }
    template <RealScalar Real> Real hartree() const {
        const Place unit = (*this)["unit"];
        if (unit.text() != "hartree")
            io::throw_invalid_input(unit.location, "The unit is not \"hartree\"");
        const Place number = (*this)["value"];
        return io::read_real<Real>(*number.value, number.location);
    }
    template <RealScalar Real>
    linalg::Matrix<Real> matrix(std::string_view unit, const std::filesystem::path& directory,
                                Index rows, Index columns, const FileRecorder& record) const {
        const io::ArrayData<Real> data = io::read_array<Real>(*value, location, directory, unit);
        if (value->find("file") != nullptr)
            record(*value);
        if (data.shape != std::vector<Index>{rows, columns})
            io::throw_invalid_input(io::member_location(location, "shape"),
                                    "The shape is not " + std::to_string(rows) + " times " +
                                        std::to_string(columns));
        linalg::Matrix<Real> result(rows, columns);
        for (Index b = 0; b < columns; ++b)
            for (Index a = 0; a < rows; ++a)
                result(a, b) = data.values[static_cast<std::size_t>(a + rows * b)];
        return result;
    }
    void expect(bool good, const std::string& reason) const {
        if (!good)
            io::throw_invalid_input(location, reason);
    }
};

// An entry of provenance.data_files.
inline void add_file(io::JsonValue& files, std::string_view kind, std::string_view name,
                     std::string_view file, std::string_view sha256) {
    io::JsonValue& entry = files.append(io::JsonValue::object());
    entry.add("kind", io::JsonValue::string(kind));
    entry.add("name", io::JsonValue::string(name));
    entry.add("file", io::JsonValue::string(file));
    entry.add("sha256", io::JsonValue::string(sha256));
}

// The bytes of an output document that a calculation reads.
inline std::string document_bytes(const std::filesystem::path& path) {
    std::error_code ignored;
    std::ifstream stream;
    if (std::filesystem::is_regular_file(path, ignored))
        stream.open(path, std::ios::binary);
    std::string bytes{std::istreambuf_iterator<char>(stream), std::istreambuf_iterator<char>()};
    if (!stream.is_open() || stream.bad())
        throw Error(ErrorKind::io_failure, "Not a readable regular file");
    return bytes;
}

// A successful output document of this program.
inline void expect_run_of(const Place& document, const std::string& name) {
    document.expect(document.value->kind() == io::JsonKind::object, "Not an output document");
    const Place schema = document["schema"], provenance = document["provenance"];
    schema["name"].expect(schema["name"].text() == io::output_schema_name,
                          "Not an output document");
    schema["version"].expect(schema["version"].integer() == io::output_schema_version,
                             "Another version of the output document");
    const Place program = provenance["program"], status = document["status"];
    program.expect(program.text() == name, "Not an output document of " + name);
    status.expect(status.text() == "success", "The run was not successful");
}

// Computed in this scalar type with the constants of this program. Before any number is converted.
template <RealScalar Real> void expect_same_type(const Place& document) {
    const Place provenance = document["provenance"];
    const Place type = provenance["scalar_type"]["name"],
                bits = provenance["scalar_type"]["precision_bits"];
    type.expect(type.text() == scalar_traits<Real>::name,
                "Computed in " + type.text() + "; the scalar type of this run is " +
                    std::string(scalar_traits<Real>::name));
    bits.expect(bits.integer() == Index(scalar_traits<Real>::precision()),
                "Computed with " + std::to_string(bits.integer()) + " bits; this run has " +
                    std::to_string(Index(scalar_traits<Real>::precision())));
    const Place constants = provenance["constants_set"];
    constants.expect(constants.text() == constants::codata2022.name,
                     "Computed with other physical constants");
}

// Enters each file of a document that is accepted, <prefix>.<quantity>.<extension>.
inline FileRecorder file_recorder(io::JsonValue& files, std::string kind) {
    return [&files, kind = std::move(kind)](const io::JsonValue& description) {
        const std::string& file = description.find("file")->string_value();
        const std::string quantity = std::filesystem::path(file).stem().extension().string();
        add_file(files, kind, quantity.substr(1), file, description.find("sha256")->string_value());
    };
}

// `action` with every refusal at `key`; the message gets the name of the file and the place in it.
template <class Action>
std::invoke_result_t<const Action&> reading(const std::filesystem::path& path,
                                            const std::string& key, const Action& action) {
    try {
        return action();
    } catch (const Error& error) {
        const std::string place = error.location().empty() ? "" : ", " + error.location();
        throw Error(error.kind(),
                    io::to_valid_utf8(io::visible_text(path.filename().string())) + place + ": " +
                        error.what(),
                    key);
    }
}

// `files` gets the document when all that it says about its run is accepted, and then each of its
// files when that is accepted, so that a later refusal keeps them.
template <RealScalar Real, RealScalar Work>
GaussletReference<Real, Work> parse_reference(const std::filesystem::path& path,
                                              io::JsonValue& files,
                                              const std::optional<std::string>& expected) {
    const std::string bytes = document_bytes(path);
    if (expected && io::sha256_hex(bytes) != *expected)
        io::throw_invalid_input("", "Not the reference of the run that made the active space: "
                                    "its SHA-256 is another one");
    const io::JsonValue json = io::parse_json(bytes);
    const std::filesystem::path directory = path.parent_path();
    const Place document{&json, ""};
    expect_run_of(document, "mahoqc-gausslet-scf");
    const Place input = document["input"], method = input["method"]["name"];
    method.expect(method.text() == "rhf", "Not a closed-shell determinant, rhf");
    expect_same_type<Real>(document);

    const Place results = document["results"], solver = results["solver"];
    const Place outcome = solver["outcome"], residual = solver["residual"];
    outcome.expect(outcome.text() == "converged", "The solution is not converged");
    const Place thresholds = document["thresholds"];
    const auto threshold = [&](std::string_view key) -> Real {
        const Place x = thresholds[key];
        return io::read_real<Real>(*x.value, x.location);
    };
    residual.expect(residual.hartree<Real>() <= threshold("gausslet_residual"),
                    "The residual is above the threshold of its run");

    const Place exported = results["hamiltonian"];
    exported.expect(!exported.value->is_null(),
                    "The run exported no Hamiltonian; use gausslet.export.hamiltonian");
    add_file(files, "gausslet_reference", "mahoqc-gausslet-scf", path.filename().string(),
             io::sha256_hex(bytes));
    const FileRecorder record = file_recorder(files, "gausslet_reference_file");
    GaussletReference<Real, Work> result{
        read_hamiltonian<Real, Work>(*exported.value, exported.location, directory, record),
        {},
        {},
        results["energy"]["total"].hartree<Real>(),
        residual.hartree<Real>(),
        threshold("energy_allowance"),
        Work(0)};
    const auto& data = result.hamiltonian;
    exported.expect(data.interaction.has_value(), "The Hamiltonian has no interaction");

    // n_o doubly occupied orbitals for the electrons of the molecule.
    const Place counts = results["electron_counts"];
    const Index occupied = counts["n_alpha"].integer();
    counts.expect(occupied > 0 && counts["n_beta"].integer() == occupied, "Not a closed shell");
    Index electrons = -data.system.charge;
    for (const Index z : data.system.charges)
        electrons += z;
    counts.expect(electrons == 2 * occupied, "Not the electrons of the molecule");
    const Place charge = input["system"]["charge"], spin = input["system"]["multiplicity"];
    charge.expect(charge.integer() == data.system.charge, "Not the charge of the Hamiltonian");
    spin.expect(spin.integer() == 1, "Not a closed shell");
    const Place orbitals = results["orbitals"]["spatial"], occupations = orbitals["occupations"];
    bool paired = gausslet::detail::size(occupations.size()) == occupied;
    for (std::size_t a = 0; paired && a < occupations.size(); ++a)
        paired = occupations[a].integer() == 2;
    occupations.expect(paired, "Not a closed shell");
    Index functions = 1;
    for (const auto& axis : data.axes)
        functions *= axis.sites.last - axis.sites.first + 1;
    const Place coefficients = orbitals["coefficients"], file = coefficients["file"];
    file.expect(file.text().find(".gausslet_orbitals.") != std::string::npos,
                "Not the file of the orbitals");
    result.orbitals =
        coefficients.matrix<Real>("dimensionless", directory, functions, occupied, record);
    result.fock = orbitals["fock"].matrix<Real>("hartree", directory, occupied, occupied, record);

    const Place rounding = results["error_estimates"]["rounding"];
    const Place cautious = rounding["residual"];
    result.rounding = (cautious.value->is_null() ? rounding["typical"] : cautious).hartree<Work>();
    return result;
}

} // namespace detail

// Steps 1 to 4 of the design, without an application of an operator. The files are looked for
// beside the document. `key` is the key of the input that names it and the location of every
// refusal but of those of the molecule; the message has the place in the document. `files` is the
// list for the provenance and keeps what was accepted before a refusal. With `expected` only the
// document with this SHA-256 is read.
template <RealScalar Real, RealScalar Work>
GaussletReference<Real, Work>
read_reference(const std::filesystem::path& path, const std::string& key,
               const system::Molecule<Real>& molecule, io::JsonValue& files,
               const std::optional<std::string>& expected = std::nullopt) {
    GaussletReference<Real, Work> result =
        detail::reading(path, key, [&]() -> GaussletReference<Real, Work> {
            return detail::parse_reference<Real, Work>(path, files, expected);
        });
    const auto& system = result.hamiltonian.system;
    const auto& nuclei = molecule.nuclei();
    bool same = nuclei.size() == system.charges.size();
    for (std::size_t a = 0; same && a < nuclei.size(); ++a)
        same = Index(nuclei[a].atomic_number) == system.charges[a] &&
               nuclei[a].position == system.positions[a];
    if (!same)
        io::throw_invalid_input("system.geometry",
                                "The nuclei or their positions in bohr are not those of the "
                                "reference");
    if (Index(molecule.charge()) != system.charge)
        io::throw_invalid_input("system.charge", "The charge is not that of the reference, " +
                                                     std::to_string(system.charge));
    return result;
}

// Step 5: whether these orbitals solve the problem of these operators as the record says. n
// applications of h and n (n + 1) / 2 of the interaction for n orbitals. Returns the limit for the
// norm of the residual.
template <RealScalar Real, RealScalar Work>
Real check_reference(const GaussletReference<Real, Work>& reference,
                     const gausslet_product::ProductFactors<Real, Work>& factors,
                     const std::string& key) {
    const auto expect = [&](bool good, const char* reason) {
        if (!good)
            throw Error(ErrorKind::numerical_failure,
                        "Orbitals, operators and record of the reference do not belong together: " +
                            std::string(reason),
                        key);
    };
    const auto& orbitals = reference.orbitals;
    expect(gausslet_scf::orthonormality_defect<Work>(orbitals.view()) <=
               gausslet_mp2::detail::orthonormality_limit<Real, Work>(),
           "the orbitals are not orthonormal");
    const gausslet_scf::ClosedShellFock<Real> fock =
        gausslet_scf::closed_shell_fock(factors, orbitals.view());
    for (Index b = 0; b < orbitals.columns(); ++b)
        for (Index a = 0; a < orbitals.columns(); ++a)
            expect(math::abs(Work(math::convert<Work>(fock.epsilon(a, b)) -
                                  math::convert<Work>(reference.fock(a, b)))) <=
                       2 * reference.rounding,
                   "another Fock matrix");
    const Work limit = 2 * math::max(math::convert<Work>(reference.residual), reference.rounding);
    expect(math::convert<Work>(gausslet_scf::occupied_residual<Real>(orbitals.view(), fock).norm) <=
               limit,
           "a larger residual");
    expect(math::abs(Real(fock.energy.total() - reference.energy)) <= reference.energy_allowance,
           "another energy");
    return math::convert<Real>(limit);
}

} // namespace mahoqc::app
