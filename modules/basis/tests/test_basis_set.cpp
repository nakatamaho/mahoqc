// Tests of the basis of a molecule (basis_input.hpp, basis_data.hpp,
// basis_set.hpp) for every enabled real type, from basis-set data already
// read (detail::make_basis_set; the reading of the data directory is tested
// by test_data_directory.cpp): shells from basis-set data and
// from inline input, their order (GBS-DEF-002), the omission of primitives
// with zero coefficient text, function_type, the function counts and offsets,
// and every row of the error table of docs/design/basis.md, "Validation and
// errors", with kind, location, and message, and the order of the checks. See
// docs/verification/basis.md, "Shells from data and input".
//
// The basis-set data below is a small file in the program-neutral JSON format
// of the Basis Set Exchange, written for this test; its numbers are chosen for
// the test and are not taken from any published basis set.

#include "mahoqc/basis/basis_set.hpp"
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/json.hpp"
#include "mahoqc/system/molecule.hpp"
#include "test_support.hpp"

#include <array>
#include <cstddef>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace {

using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
namespace basis = mahoqc::basis;
namespace io = mahoqc::io;

// Written for this test (see the comment at the top of the file).
constexpr std::string_view test_set_text = R"({
  "molssi_bse_schema": {"schema_type": "complete", "schema_version": "0.1"},
  "name": "Test-Set",
  "version": "1",
  "description": "written for the tests of the basis module",
  "elements": {
    "1": {
      "electron_shells": [
        {"function_type": "gto", "region": "", "angular_momentum": [0],
         "exponents": ["3.375", "0.625", "0.171875"],
         "coefficients": [["0.15625", "0.53125", "0.4375"]]},
        {"function_type": "gto_spherical", "angular_momentum": [1],
         "exponents": ["0.75"], "coefficients": [["1.0"]]}
      ]
    },
    "2": {
      "electron_shells": [
        {"angular_momentum": [0], "exponents": ["1.5", "1.5"], "coefficients": [["1.0", "-1.0"]]}
      ]
    },
    "8": {
      "electron_shells": [
        {"function_type": "gto", "angular_momentum": [0],
         "exponents": ["100.5", "20.25", "5.125"],
         "coefficients": [["0.25", "0.5", "0.375"],
                          ["0.0", "-0.25", "1.0"],
                          ["0.0000000E+00", "0", "1.0"]]},
        {"function_type": "gto_cartesian", "angular_momentum": [0, 1],
         "exponents": ["2.5", "0.5"],
         "coefficients": [["-0.25", "1.0"], ["0.5", "0.625"]]},
        {"angular_momentum": [2], "exponents": ["1.25"], "coefficients": [["1"]]}
      ]
    },
    "9": {
      "electron_shells": [
        {"angular_momentum": [7], "exponents": ["1.0"], "coefficients": [["1.0"]]}
      ]
    },
    "10": {"references": []},
    "11": {
      "ecp_electrons": 10,
      "electron_shells": [
        {"angular_momentum": [0], "exponents": ["1.0"], "coefficients": [["1.0"]]}
      ],
      "ecp_potentials": []
    },
    "12": {"ecp_electrons": 10, "ecp_potentials": []},
    "13": {"ecp_electrons": 10, "electron_shells": [], "ecp_potentials": []},
    "14": {
      "electron_shells": [
        {"function_type": "sto", "angular_momentum": [0], "exponents": ["1.0"], "coefficients": [["1.0"]]}
      ]
    },
    "15": {
      "electron_shells": [
        {"function_type": "gaussian", "angular_momentum": [0], "exponents": ["1.0"], "coefficients": [["1.0"]]}
      ]
    },
    "16": {
      "electron_shells": [
        {"function_type": "sto", "angular_momentum": [0], "exponents": ["-1.0"], "coefficients": [["1.0"]]}
      ]
    }
  }
})";

// One malformed entry for element 1, wrapped in a complete file.
std::string malformed_file(std::string_view entry) {
    return R"({"elements": {"1": {"electron_shells": [)" + std::string(entry) + "]}}}";
}

struct Fixture {
    std::string name;
    std::string text;
};

const std::vector<Fixture>& fixtures() {
    static const std::vector<Fixture> list{
        {"test-set", std::string(test_set_text)},
        {"bad-elements", R"({"elements": []})"},
        {"bad-lengths", malformed_file(R"({"angular_momentum": [0], "exponents": ["1.0", "2.0"],
                                          "coefficients": [["1.0"]]})")},
        {"bad-combination", malformed_file(R"({"angular_momentum": [0, 1], "exponents": ["1.0"],
                                               "coefficients": [["1.0"], ["1.0"], ["1.0"]]})")},
        {"bad-zero-column", malformed_file(R"({"angular_momentum": [0], "exponents": ["1.0"],
                                               "coefficients": [["0.0"]]})")},
        {"bad-exponent", malformed_file(R"({"angular_momentum": [0], "exponents": ["-1.0"],
                                            "coefficients": [["1.0"]]})")},
        {"bad-momentum", malformed_file(R"({"angular_momentum": [-1], "exponents": ["1.0"],
                                            "coefficients": [["1.0"]]})")},
        {"bad-number", malformed_file(R"({"angular_momentum": [0], "exponents": ["one"],
                                          "coefficients": [["1.0"]]})")},
    };
    return list;
}

// The fixtures as basis-set data read and verified, as read_basis_set
// returns it.
std::vector<basis::BasisSetFile> make_library() {
    std::vector<basis::BasisSetFile> library;
    for (const Fixture& fixture : fixtures()) {
        library.push_back(
            basis::BasisSetFile{fixture.name, fixture.name + ".json", "Test-Set", "1", "0",
                                io::parse_json(fixture.text, io::JsonKeys::any_string)});
    }
    return library;
}

const std::vector<basis::BasisSetFile>& library() {
    static const std::vector<basis::BasisSetFile> instance = make_library();
    return instance;
}

// The fixture of a name, compared after conversion to lower case, as
// read_basis_set looks it up; null for an unknown name or inline shells.
const basis::BasisSetFile* find_fixture(const basis::BasisInput& input) {
    if (!input.name.has_value()) {
        return nullptr;
    }
    std::string lower = *input.name;
    for (char& character : lower) {
        if (character >= 'A' && character <= 'Z') {
            character = static_cast<char>(character - 'A' + 'a');
        }
    }
    for (const basis::BasisSetFile& set : library()) {
        if (set.name == lower) {
            return &set;
        }
    }
    return nullptr;
}

// The `numerics` section for Real at the precision of the process.
template <RealScalar Real> std::string numerics() {
    std::string text =
        R"("numerics": {"scalar_type": ")" + std::string(scalar_traits<Real>::name) + "\"";
    if constexpr (scalar_traits<Real>::name == "mpfr") {
        text += ", \"precision_bits\": " + std::to_string(scalar_traits<Real>::precision());
    }
    return text + "}";
}

// A molecule from element symbols, placed 2 bohr apart along z.
template <RealScalar Real>
mahoqc::system::Molecule<Real> molecule_of(const std::vector<std::string>& elements, int charge = 0,
                                           int multiplicity = 1) {
    std::string text = R"({"schema": {"name": "mahoqc-input", "version": 1}, "system": {)"
                       R"("geometry": {"unit": "bohr", "atoms": [)";
    for (std::size_t index = 0; index < elements.size(); ++index) {
        text += (index == 0 ? "" : ", ");
        text += R"({"element": ")" + elements[index] + R"(", "position": [0, 0, )" +
                std::to_string(2 * index) + "]}";
    }
    text += R"(]}, "charge": )" + std::to_string(charge) + R"(, "multiplicity": )" +
            std::to_string(multiplicity) + "}, " + numerics<Real>() + "}";
    const io::InputSource source = io::input_source_for_standard_input();
    return mahoqc::system::make_molecule(io::read_input<Real>(io::parse_json(text), source).system);
}

basis::BasisInput section(std::string_view text) {
    return basis::read_basis_input(io::parse_json(text));
}

template <RealScalar Real>
basis::BasisSet<Real> build(const mahoqc::system::Molecule<Real>& molecule, std::string_view text) {
    const basis::BasisInput input = section(text);
    return basis::detail::make_basis_set(molecule, input, find_fixture(input));
}

template <RealScalar Real> std::vector<Real> reals(const std::vector<std::string>& texts) {
    std::vector<Real> values;
    for (const std::string& text : texts) {
        values.push_back(mahoqc::parse_decimal<Real>(text));
    }
    return values;
}

// The normalization of a shell, recomputed by the functions of
// normalization.hpp, must equal the stored values bit for bit: make_basis_set
// uses exactly these functions in this order.
template <RealScalar Real> bool normalized_as_specified(const basis::Shell<Real>& shell) {
    const Real sum =
        basis::contraction_norm_sum(shell.angular_momentum, shell.exponents, shell.coefficients);
    const Real normalization = basis::contraction_normalization_from_sum(sum);
    bool same = mahoqc::test::same_representation(normalization, shell.contraction_normalization);
    same = same && shell.primitive_factors.size() == shell.exponents.size();
    for (std::size_t g = 0; same && g < shell.exponents.size(); ++g) {
        const Real primitive =
            basis::primitive_normalization(shell.angular_momentum, shell.exponents[g]);
        const Real factor =
            basis::primitive_factor(normalization, shell.coefficients[g], primitive);
        same = mahoqc::test::same_representation(factor, shell.primitive_factors[g]);
    }
    return same;
}

struct ExpectedShell {
    Index atom;
    int angular_momentum;
    std::vector<std::string> exponents;
    std::vector<std::string> coefficients;
    std::optional<std::string> function_type;
};

template <RealScalar Real>
void check_shells(const basis::BasisSet<Real>& basis_set,
                  const std::vector<ExpectedShell>& expected, std::string_view location) {
    const std::vector<basis::Shell<Real>>& shells = basis_set.shells();
    MAHOQC_CHECK(shells.size() == expected.size());
    for (std::size_t s = 0; s < shells.size() && s < expected.size(); ++s) {
        const basis::Shell<Real>& shell = shells[s];
        MAHOQC_CHECK(shell.atom_index == expected[s].atom);
        MAHOQC_CHECK(shell.angular_momentum == expected[s].angular_momentum);
        MAHOQC_CHECK(shell.exponents == reals<Real>(expected[s].exponents));
        MAHOQC_CHECK(shell.coefficients == reals<Real>(expected[s].coefficients));
        MAHOQC_CHECK(shell.function_type == expected[s].function_type);
        MAHOQC_CHECK(normalized_as_specified(shell));
        const std::string expected_location =
            location.empty() ? "basis.shells[" + std::to_string(s) + "]" : std::string(location);
        MAHOQC_CHECK(shell.location == expected_location);
    }
}

// Shells from data: a general contraction gives one shell per column in
// column order; an entry with angular momenta (0, 1) and two columns gives an
// s and a p shell; primitives with zero coefficient text are omitted;
// function_type is the text of the entry or empty; repeated elements repeat
// their shells in input order of the nuclei (GBS-DEF-002).
template <RealScalar Real> void test_shells_from_data() {
    const mahoqc::system::Molecule<Real> water = molecule_of<Real>({"O", "H", "H"});
    // The name is compared after conversion to lower case.
    const basis::BasisSet<Real> set =
        build(water, R"({"name": "TEST-Set", "functions": "spherical"})");
    const std::vector<ExpectedShell> oxygen{
        {0, 0, {"100.5", "20.25", "5.125"}, {"0.25", "0.5", "0.375"}, "gto"},
        {0, 0, {"20.25", "5.125"}, {"-0.25", "1.0"}, "gto"},
        {0, 0, {"5.125"}, {"1.0"}, "gto"},
        {0, 0, {"2.5", "0.5"}, {"-0.25", "1.0"}, "gto_cartesian"},
        {0, 1, {"2.5", "0.5"}, {"0.5", "0.625"}, "gto_cartesian"},
        {0, 2, {"1.25"}, {"1"}, std::nullopt},
    };
    std::vector<ExpectedShell> expected = oxygen;
    for (const Index atom : {Index{1}, Index{2}}) {
        expected.push_back(
            {atom, 0, {"3.375", "0.625", "0.171875"}, {"0.15625", "0.53125", "0.4375"}, "gto"});
        expected.push_back({atom, 1, {"0.75"}, {"1.0"}, "gto_spherical"});
    }
    check_shells(set, expected, "basis.name");
    MAHOQC_CHECK(set.requested() == basis::FunctionKind::spherical);
    // Centers are the positions of the nuclei.
    for (const basis::Shell<Real>& shell : set.shells()) {
        MAHOQC_CHECK(shell.center ==
                     water.nuclei()[static_cast<std::size_t>(shell.atom_index)].position);
    }
    // K^cart = 13 + 4 + 4 and K^sph = 12 + 4 + 4, with the offsets of GBS-DEF-002.
    MAHOQC_CHECK(set.function_count(basis::FunctionKind::cartesian) == 21);
    MAHOQC_CHECK(set.function_count(basis::FunctionKind::spherical) == 20);
    const std::array<Index, 10> cartesian_first{0, 1, 2, 3, 4, 7, 13, 14, 17, 18};
    const std::array<Index, 10> spherical_first{0, 1, 2, 3, 4, 7, 12, 13, 16, 17};
    for (std::size_t s = 0; s < cartesian_first.size(); ++s) {
        MAHOQC_CHECK(set.first_function(static_cast<Index>(s), basis::FunctionKind::cartesian) ==
                     cartesian_first[s]);
        MAHOQC_CHECK(set.first_function(static_cast<Index>(s), basis::FunctionKind::spherical) ==
                     spherical_first[s]);
    }
    MAHOQC_CHECK_THROWS(set.function_count(basis::FunctionKind::both), ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(set.first_function(0, basis::FunctionKind::both),
                        ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(set.first_function(10, basis::FunctionKind::cartesian),
                        ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(set.first_function(-1, basis::FunctionKind::cartesian),
                        ErrorKind::internal_error);
    // The order of the nuclei decides the order of the shells.
    const basis::BasisSet<Real> reversed =
        build(molecule_of<Real>({"H", "O", "H"}), R"({"name": "test-set"})");
    MAHOQC_CHECK(
        reversed.shells().size() == 10 && reversed.shells()[0].angular_momentum == 0 &&
        reversed.shells()[1].angular_momentum == 1 && reversed.shells()[2].atom_index == 1 &&
        reversed.shells()[7].angular_momentum == 2 && reversed.shells()[8].atom_index == 2);
    MAHOQC_CHECK(reversed.requested() == basis::FunctionKind::both);
}

// Inline shells: in input order, nondecreasing atoms, atoms without shells,
// zero-coefficient primitives omitted, no function_type.
template <RealScalar Real> void test_inline_shells() {
    const mahoqc::system::Molecule<Real> molecule = molecule_of<Real>({"H", "He", "H"});
    const basis::BasisSet<Real> set = build(molecule, R"({
        "functions": "cartesian",
        "shells": [
          {"atom": 0, "angular_momentum": 0, "exponents": ["1.0"], "coefficients": ["1.0"]},
          {"atom": 0, "angular_momentum": 6, "exponents": ["0.8125", 2.5], "coefficients": ["0.625", 0.5]},
          {"atom": 2, "angular_momentum": 3, "exponents": [4, "0.75", "0.1875"], "coefficients": ["0", "-0.5", 1.125]},
          {"atom": 2, "angular_momentum": 1, "exponents": ["1.5", "1.5"], "coefficients": ["0.25", "0.5"]}
        ]})");
    check_shells(set,
                 {
                     {0, 0, {"1.0"}, {"1.0"}, std::nullopt},
                     {0, 6, {"0.8125", "2.5"}, {"0.625", "0.5"}, std::nullopt},
                     {2, 3, {"0.75", "0.1875"}, {"-0.5", "1.125"}, std::nullopt},
                     {2, 1, {"1.5", "1.5"}, {"0.25", "0.5"}, std::nullopt},
                 },
                 "");
    MAHOQC_CHECK(set.requested() == basis::FunctionKind::cartesian);
    MAHOQC_CHECK(set.function_count(basis::FunctionKind::cartesian) == 1 + 28 + 10 + 3);
    MAHOQC_CHECK(set.function_count(basis::FunctionKind::spherical) == 1 + 13 + 7 + 3);
    // An empty list of shells is a basis without functions.
    const basis::BasisSet<Real> empty = build(molecule, R"({"shells": []})");
    MAHOQC_CHECK(empty.shells().empty() &&
                 empty.function_count(basis::FunctionKind::cartesian) == 0);
}

template <RealScalar Real>
void check_input_error(std::string_view text, ErrorKind kind, const std::string& location,
                       const std::string& message) {
    const mahoqc::system::Molecule<Real> molecule = molecule_of<Real>({"H", "H"});
    MAHOQC_CHECK_ERROR(build(molecule, text), kind, location, message);
}

// Every row of the error table of docs/design/basis.md, "Validation and
// errors", with kind, location, and message.
template <RealScalar Real> void test_errors() {
    const std::string type(scalar_traits<Real>::name);
    const mahoqc::system::Molecule<Real> h2 = molecule_of<Real>({"H", "H"});
    // Neither or both of name and shells.
    const std::string either = "The basis section must give either \"name\" or \"shells\"";
    check_input_error<Real>(R"({})", ErrorKind::invalid_input, "basis", either);
    check_input_error<Real>(R"({"functions": "both"})", ErrorKind::invalid_input, "basis", either);
    check_input_error<Real>(R"({"name": "test-set", "shells": []})", ErrorKind::invalid_input,
                            "basis", either);
    // Unknown keys, in the section and in a shell.
    check_input_error<Real>(R"({"name": "test-set", "nmae": "x"})", ErrorKind::invalid_input,
                            "basis.nmae", "Unknown key \"nmae\"");
    check_input_error<Real>(
        R"({"shells": [{"atom": 0, "angular_momentum": 0, "exponents": [], "coefficients": [], "type": 1}]})",
        ErrorKind::invalid_input, "basis.shells[0].type", "Unknown key \"type\"");
    // functions.
    const std::string functions = "\"functions\" must be \"cartesian\", \"spherical\", or \"both\"";
    check_input_error<Real>(R"({"name": "test-set", "functions": "Cartesian"})",
                            ErrorKind::invalid_input, "basis.functions", functions);
    check_input_error<Real>(R"({"name": "test-set", "functions": 1})", ErrorKind::invalid_input,
                            "basis.functions", functions);
    // A named basis set without its data is a defect of the caller. (Unknown
    // names are reported by read_basis_set, test_data_directory.cpp.)
    MAHOQC_CHECK_THROWS(
        basis::detail::make_basis_set(h2, section(R"({"name": "sto-3g"})"), nullptr),
        ErrorKind::internal_error);
    // Element without data; the name as given.
    MAHOQC_CHECK_ERROR(build(molecule_of<Real>({"H", "Li"}), R"({"name": "Test-SET"})"),
                       ErrorKind::invalid_input, "basis.name",
                       "The basis set \"Test-SET\" has no functions for Li (atoms[1])");
    MAHOQC_CHECK_ERROR(build(molecule_of<Real>({"Ne"}), R"({"name": "test-set"})"),
                       ErrorKind::invalid_input, "basis.name",
                       "The basis set \"test-set\" has no functions for Ne (atoms[0])");
    // An element with an effective core potential and no electron shells, or
    // an empty list of them, has no functions: that check comes first.
    MAHOQC_CHECK_ERROR(build(molecule_of<Real>({"Mg"}), R"({"name": "test-set"})"),
                       ErrorKind::invalid_input, "basis.name",
                       "The basis set \"test-set\" has no functions for Mg (atoms[0])");
    MAHOQC_CHECK_ERROR(build(molecule_of<Real>({"H", "Al"}), R"({"name": "test-set"})"),
                       ErrorKind::invalid_input, "basis.name",
                       "The basis set \"test-set\" has no functions for Al (atoms[1])");
    // Effective core potential.
    MAHOQC_CHECK_ERROR(build(molecule_of<Real>({"H", "H", "Na"}, 0, 2), R"({"name": "test-set"})"),
                       ErrorKind::unsupported, "basis.name",
                       "The basis set \"test-set\" uses an effective core potential for Na; "
                       "effective core potentials are not supported");
    // Angular momentum above 6, from data and inline.
    const std::string above = "Angular momentum 7 is not supported; the largest supported is 6";
    MAHOQC_CHECK_ERROR(build(molecule_of<Real>({"H", "F"}), R"({"name": "test-set"})"),
                       ErrorKind::unsupported, "basis.name", above);
    check_input_error<Real>(
        R"({"shells": [{"atom": 1, "angular_momentum": 7, "exponents": ["1"], "coefficients": ["1"]}]})",
        ErrorKind::unsupported, "basis.shells[0].angular_momentum", above);
    check_input_error<Real>(
        R"({"shells": [{"atom": 1, "angular_momentum": 9223372036854775807, "exponents": ["1"], "coefficients": ["1"]}]})",
        ErrorKind::unsupported, "basis.shells[0].angular_momentum",
        "Angular momentum 9223372036854775807 is not supported; the largest supported is 6");
    // Inline atom outside 0, ..., N_nuc - 1.
    check_input_error<Real>(
        R"({"shells": [{"atom": 2, "angular_momentum": 0, "exponents": ["1"], "coefficients": ["1"]}]})",
        ErrorKind::invalid_input, "basis.shells[0].atom",
        "Atom index 2 does not exist; the system has 2 atoms");
    check_input_error<Real>(
        R"({"shells": [{"atom": -1, "angular_momentum": 0, "exponents": ["1"], "coefficients": ["1"]}]})",
        ErrorKind::invalid_input, "basis.shells[0].atom",
        "Atom index -1 does not exist; the system has 2 atoms");
    // Inline shells not in nondecreasing atom order.
    check_input_error<Real>(
        R"({"shells": [{"atom": 1, "angular_momentum": 0, "exponents": ["1"], "coefficients": ["1"]},
                       {"atom": 0, "angular_momentum": 0, "exponents": ["1"], "coefficients": ["1"]}]})",
        ErrorKind::invalid_input, "basis.shells[1].atom",
        "Shells must be listed in nondecreasing order of \"atom\"");
    // Empty lists, or lists of different lengths.
    const std::string lists =
        "\"exponents\" and \"coefficients\" must be nonempty lists of equal length";
    check_input_error<Real>(
        R"({"shells": [{"atom": 0, "angular_momentum": 0, "exponents": [], "coefficients": []}]})",
        ErrorKind::invalid_input, "basis.shells[0]", lists);
    check_input_error<Real>(
        R"({"shells": [{"atom": 0, "angular_momentum": 0, "exponents": ["1", "2"], "coefficients": ["1"]}]})",
        ErrorKind::invalid_input, "basis.shells[0]", lists);
    // Exponent not positive.
    for (const std::string_view exponent : {"0", "-0.0", "-1.5", "0e10"}) {
        check_input_error<Real>(
            R"({"shells": [{"atom": 0, "angular_momentum": 0, "exponents": ["1.0", ")" +
                std::string(exponent) + R"("], "coefficients": ["1", "1"]}]})",
            ErrorKind::invalid_input, "basis.shells[0].exponents[1]",
            "An exponent must be positive");
    }
    // All coefficients zero.
    check_input_error<Real>(
        R"({"shells": [{"atom": 0, "angular_momentum": 2, "exponents": ["1", "2"], "coefficients": ["0.0", "-0e3"]}]})",
        ErrorKind::invalid_input, "basis.shells[0].coefficients",
        "A shell needs at least one nonzero coefficient");
    // Normalization sum not positive: equal exponents and opposite
    // coefficients give a sum of exactly zero, inline and from data.
    check_input_error<Real>(
        R"({"shells": [{"atom": 0, "angular_momentum": 0, "exponents": ["1"], "coefficients": ["1"]},
                       {"atom": 1, "angular_momentum": 1, "exponents": ["1.5", "1.5"], "coefficients": ["1.0", "-1.0"]}]})",
        ErrorKind::invalid_input, "basis.shells[1]",
        "The contracted function of shell 1 has no positive norm in " + type);
    MAHOQC_CHECK_ERROR(build(molecule_of<Real>({"H", "He"}, 0, 2), R"({"name": "test-set"})"),
                       ErrorKind::invalid_input, "basis.name",
                       "The contracted function of shell 2 has no positive norm in " + type);
    // Normalization sum not finite: in binary32 the products of coefficients
    // near 1e20 overflow (the sum is about 1e40 > 3.4e38).
    if constexpr (scalar_traits<Real>::name == "binary32") {
        check_input_error<Real>(
            R"({"shells": [{"atom": 0, "angular_momentum": 0, "exponents": ["1"], "coefficients": ["1e20"]}]})",
            ErrorKind::invalid_input, "basis.shells[0]",
            "The contracted function of shell 0 has no positive norm in binary32");
    }
    // Slater-type functions for an element of the molecule (Si, element 14);
    // the same entry for an element not in the molecule is not examined. The
    // function type is checked before the exponents (S, element 16, has a
    // negative exponent as well).
    MAHOQC_CHECK_ERROR(build(molecule_of<Real>({"H", "Si"}, 0, 2), R"({"name": "test-set"})"),
                       ErrorKind::unsupported, "basis.name",
                       "The basis set \"test-set\" has Slater-type functions for Si; they are not "
                       "supported");
    MAHOQC_CHECK_ERROR(build(molecule_of<Real>({"S"}), R"({"name": "Test-Set"})"),
                       ErrorKind::unsupported, "basis.name",
                       "The basis set \"Test-Set\" has Slater-type functions for S; they are not "
                       "supported");
    MAHOQC_CHECK(build(h2, R"({"name": "test-set"})").shells().size() == 4);
    // A function type outside the accepted values is malformed (P, element 15).
    MAHOQC_CHECK_ERROR(build(molecule_of<Real>({"H", "P"}), R"({"name": "test-set"})"),
                       ErrorKind::invalid_input, "basis.name",
                       "Basis-set data \"test-set\" is malformed: elements.15.electron_shells[0]: "
                       "function type \"gaussian\" is not gto, gto_spherical, gto_cartesian, or "
                       "sto");
    // Malformed data: invalid_input at basis.name (part C; internal_error in
    // part A), with the full message for a non-positive exponent and a column
    // of zeros (docs/design/basis.md, "Validation and errors", the format of
    // <detail>).
    MAHOQC_CHECK_ERROR(build(h2, R"({"name": "bad-exponent"})"), ErrorKind::invalid_input,
                       "basis.name",
                       "Basis-set data \"bad-exponent\" is malformed: "
                       "elements.1.electron_shells[0]: exponent 0 is not positive");
    MAHOQC_CHECK_ERROR(build(h2, R"({"name": "bad-zero-column"})"), ErrorKind::invalid_input,
                       "basis.name",
                       "Basis-set data \"bad-zero-column\" is malformed: "
                       "elements.1.electron_shells[0], coefficient column 0: every coefficient "
                       "is zero");
    for (const std::string_view name :
         {"bad-elements", "bad-lengths", "bad-combination", "bad-zero-column", "bad-exponent",
          "bad-momentum", "bad-number"}) {
        bool caught = false;
        try {
            static_cast<void>(build(h2, R"({"name": ")" + std::string(name) + "\"}"));
        } catch (const mahoqc::Error& error) {
            const std::string prefix =
                "Basis-set data \"" + std::string(name) + "\" is malformed: ";
            caught = error.kind() == ErrorKind::invalid_input && error.location() == "basis.name" &&
                     std::string(error.what()).rfind(prefix, 0) == 0;
            if (!caught) {
                std::cerr << "    found: " << error.what() << "\n";
            }
        }
        MAHOQC_CHECK(caught);
    }
    // Form errors of read_basis_input (locations of io).
    MAHOQC_CHECK_THROWS_AT(section(R"([])"), ErrorKind::invalid_input, "basis");
    MAHOQC_CHECK_THROWS_AT(section(R"({"name": 3})"), ErrorKind::invalid_input, "basis.name");
    MAHOQC_CHECK_THROWS_AT(section(R"({"shells": {}})"), ErrorKind::invalid_input, "basis.shells");
    MAHOQC_CHECK_THROWS_AT(section(R"({"shells": [3]})"), ErrorKind::invalid_input,
                           "basis.shells[0]");
    MAHOQC_CHECK_THROWS_AT(
        section(R"({"shells": [{"angular_momentum": 0, "exponents": [], "coefficients": []}]})"),
        ErrorKind::invalid_input, "basis.shells[0].atom");
    MAHOQC_CHECK_THROWS_AT(
        section(
            R"({"shells": [{"atom": 0.5, "angular_momentum": 0, "exponents": [], "coefficients": []}]})"),
        ErrorKind::invalid_input, "basis.shells[0].atom");
    MAHOQC_CHECK_ERROR(
        section(
            R"({"shells": [{"atom": 0, "angular_momentum": -1, "exponents": [], "coefficients": []}]})"),
        ErrorKind::invalid_input, "basis.shells[0].angular_momentum",
        "\"angular_momentum\" must be a nonnegative integer");
    MAHOQC_CHECK_THROWS_AT(
        section(
            R"({"shells": [{"atom": 0, "angular_momentum": 0, "exponents": "1", "coefficients": []}]})"),
        ErrorKind::invalid_input, "basis.shells[0].exponents");
    MAHOQC_CHECK_THROWS_AT(
        section(
            R"({"shells": [{"atom": 0, "angular_momentum": 0, "exponents": ["1", "x"], "coefficients": []}]})"),
        ErrorKind::invalid_input, "basis.shells[0].exponents[1]");
    MAHOQC_CHECK_THROWS_AT(
        section(
            R"({"shells": [{"atom": 0, "angular_momentum": 0, "exponents": [], "coefficients": [true]}]})"),
        ErrorKind::invalid_input, "basis.shells[0].coefficients[0]");
    // A decimal outside the range of the type is rejected by core at the item.
    if constexpr (scalar_traits<Real>::name == "binary32") {
        check_input_error<Real>(
            R"({"shells": [{"atom": 0, "angular_momentum": 0, "exponents": ["1", "1e39"], "coefficients": ["1", "1"]}]})",
            ErrorKind::invalid_input, "basis.shells[0].exponents[1]",
            "The number 1e39 is outside the range of binary32");
        // Each exponent is checked and converted before the next one.
        check_input_error<Real>(
            R"({"shells": [{"atom": 0, "angular_momentum": 0, "exponents": ["1e39", "-1"], "coefficients": ["1", "1"]}]})",
            ErrorKind::invalid_input, "basis.shells[0].exponents[0]",
            "The number 1e39 is outside the range of binary32");
        // The coefficients are converted after every exponent and after the
        // check for a nonzero coefficient.
        check_input_error<Real>(
            R"({"shells": [{"atom": 0, "angular_momentum": 0, "exponents": ["1", "2"], "coefficients": ["0", "-1e39"]}]})",
            ErrorKind::invalid_input, "basis.shells[0].coefficients[1]",
            "The number -1e39 is outside the range of binary32");
    }
}

// The order of the checks: shell by shell, the checks of one shell in the
// order atom, angular momentum, lists, exponents, coefficients; the
// normalization only after every shell has passed.
template <RealScalar Real> void test_check_order() {
    // Shell 0 fails before shell 1.
    check_input_error<Real>(
        R"({"shells": [{"atom": 0, "angular_momentum": 7, "exponents": ["1"], "coefficients": ["1"]},
                       {"atom": 5, "angular_momentum": 0, "exponents": ["1"], "coefficients": ["1"]}]})",
        ErrorKind::unsupported, "basis.shells[0].angular_momentum",
        "Angular momentum 7 is not supported; the largest supported is 6");
    // Within a shell: atom, then angular momentum, then lists.
    check_input_error<Real>(
        R"({"shells": [{"atom": 9, "angular_momentum": 7, "exponents": [], "coefficients": []}]})",
        ErrorKind::invalid_input, "basis.shells[0].atom",
        "Atom index 9 does not exist; the system has 2 atoms");
    check_input_error<Real>(
        R"({"shells": [{"atom": 0, "angular_momentum": 7, "exponents": [], "coefficients": []}]})",
        ErrorKind::unsupported, "basis.shells[0].angular_momentum",
        "Angular momentum 7 is not supported; the largest supported is 6");
    // Exponents before coefficients.
    check_input_error<Real>(
        R"({"shells": [{"atom": 0, "angular_momentum": 0, "exponents": ["-1"], "coefficients": ["0"]}]})",
        ErrorKind::invalid_input, "basis.shells[0].exponents[0]", "An exponent must be positive");
    // A shell without positive norm is reported only after the later shells
    // have passed their checks.
    check_input_error<Real>(
        R"({"shells": [{"atom": 0, "angular_momentum": 0, "exponents": ["2", "2"], "coefficients": ["1", "-1"]},
                       {"atom": 1, "angular_momentum": 0, "exponents": ["-2"], "coefficients": ["1"]}]})",
        ErrorKind::invalid_input, "basis.shells[1].exponents[0]", "An exponent must be positive");
    // Form errors come before every check of a shell.
    check_input_error<Real>(
        R"({"shells": [{"atom": 9, "angular_momentum": 0, "exponents": ["1"], "coefficients": ["1"]}], "functions": "none"})",
        ErrorKind::invalid_input, "basis.functions",
        "\"functions\" must be \"cartesian\", \"spherical\", or \"both\"");
    // Data: the element of an earlier nucleus is checked first.
    MAHOQC_CHECK_ERROR(build(molecule_of<Real>({"F", "Li"}), R"({"name": "test-set"})"),
                       ErrorKind::unsupported, "basis.name",
                       "Angular momentum 7 is not supported; the largest supported is 6");
    MAHOQC_CHECK_ERROR(build(molecule_of<Real>({"Li", "F"}), R"({"name": "test-set"})"),
                       ErrorKind::invalid_input, "basis.name",
                       "The basis set \"test-set\" has no functions for Li (atoms[0])");
}

// read_basis_input: the default and the three values of "functions".
void test_functions_option() {
    MAHOQC_CHECK(section(R"({"name": "x"})").functions == basis::FunctionKind::both);
    MAHOQC_CHECK(section(R"({"name": "x", "functions": "both"})").functions ==
                 basis::FunctionKind::both);
    MAHOQC_CHECK(section(R"({"name": "x", "functions": "cartesian"})").functions ==
                 basis::FunctionKind::cartesian);
    MAHOQC_CHECK(section(R"({"name": "x", "functions": "spherical"})").functions ==
                 basis::FunctionKind::spherical);
    const basis::BasisInput input = section(
        R"({"shells": [{"atom": 1, "angular_momentum": 2, "exponents": [1.5, "2e1"], "coefficients": ["-0.5", 3]}]})");
    MAHOQC_CHECK(!input.name.has_value() && input.shells.size() == 1);
    MAHOQC_CHECK(input.shells[0].atom == 1 && input.shells[0].angular_momentum == 2);
    MAHOQC_CHECK(input.shells[0].exponents == (std::vector<std::string>{"1.5", "2e1"}));
    MAHOQC_CHECK(input.shells[0].coefficients == (std::vector<std::string>{"-0.5", "3"}));
    MAHOQC_CHECK(input.shells[0].location == "basis.shells[0]");
}

} // namespace

int main(int argc, char** argv) {
    return mahoqc::test::run(argc, argv, [] {
        test_functions_option();
        mahoqc::test::for_each_real_type([]<typename Real>(std::type_identity<Real>) {
            test_shells_from_data<Real>();
            test_inline_shells<Real>();
            test_errors<Real>();
            test_check_order<Real>();
        });
    });
}
