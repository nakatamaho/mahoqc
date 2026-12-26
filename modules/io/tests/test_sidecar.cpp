// Tests of array quantities and side-car files (sidecar.hpp) for every enabled
// real type and its complex type. The expected file contents come from exact
// rational arithmetic and the definition of the IEEE 754 interchange formats
// (tools/reference/io-test-values.py); see docs/verification/io.md.

#include "file_access.hpp"
#include "mahoqc/io/json.hpp"
#include "mahoqc/io/sha256.hpp"
#include "mahoqc/io/sidecar.hpp"
#include "reference_values.hpp"
#include "test_support.hpp"

#include <cerrno>
#include <fstream>
#include <iterator>
#include <string>
#include <system_error>
#include <vector>

#include <unistd.h>

namespace {

using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::RealScalar;
using mahoqc::scalar_traits;
using mahoqc::io::JsonValue;
using mahoqc::io::parse_json;
namespace reference = mahoqc::test::reference;

const std::string location = "results.matrix";

std::string read_bytes(const std::filesystem::path& path) {
    std::ifstream stream(path, std::ios::binary);
    return std::string((std::istreambuf_iterator<char>(stream)), std::istreambuf_iterator<char>());
}

void write_bytes(const std::filesystem::path& path, std::string_view bytes) {
    std::ofstream stream(path, std::ios::binary | std::ios::trunc);
    stream.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
}

std::string to_hex(std::string_view bytes) {
    static constexpr std::string_view digits = "0123456789abcdef";
    std::string text;
    for (const char character : bytes) {
        const unsigned byte = static_cast<unsigned char>(character);
        text += digits[byte >> 4];
        text += digits[byte & 0x0FU];
    }
    return text;
}

// The values of the reference file: the decimals, and for the IEEE types the
// largest finite value, minus the smallest normal value, and the smallest
// subnormal value 2^(emin - p + 1), the smallest normal value times epsilon
// 2^(1 - p).
template <RealScalar Real> std::vector<Real> reference_values() {
    std::vector<Real> values;
    for (const std::string_view text : reference::sidecar_decimals) {
        values.push_back(mahoqc::parse_decimal<Real>(text));
    }
    if constexpr (mahoqc::io::stored_in_binary_file<Real>()) {
        const Real smallest_normal = scalar_traits<Real>::smallest_normal();
        values.push_back(scalar_traits<Real>::largest());
        values.push_back(Real(-smallest_normal));
        values.push_back(Real(smallest_normal * scalar_traits<Real>::epsilon()));
    }
    return values;
}

// Complex element k is the pair of values k and k + 1, cyclically.
template <RealScalar Real>
std::vector<typename scalar_traits<Real>::complex_type>
complex_values(const std::vector<Real>& real) {
    using Complex = typename scalar_traits<Real>::complex_type;
    std::vector<Complex> values;
    for (std::size_t index = 0; index < real.size(); ++index) {
        values.push_back(Complex(real[index], real[(index + 1) % real.size()]));
    }
    return values;
}

template <typename Scalar> bool same_element(const Scalar& left, const Scalar& right) {
    using Real = typename scalar_traits<Scalar>::real_type;
    if constexpr (scalar_traits<Scalar>::is_complex) {
        return mahoqc::test::same_representation(Real(left.real()), Real(right.real())) &&
               mahoqc::test::same_representation(Real(left.imag()), Real(right.imag()));
    } else {
        return mahoqc::test::same_representation(left, right);
    }
}

template <typename Scalar>
bool same_elements(const std::vector<Scalar>& left, const std::vector<Scalar>& right) {
    if (left.size() != right.size()) {
        return false;
    }
    for (std::size_t index = 0; index < left.size(); ++index) {
        if (!same_element(left[index], right[index])) {
            return false;
        }
    }
    return true;
}

template <RealScalar Real> reference::ExpectedFile expected_file(bool is_complex) {
    constexpr std::string_view name = scalar_traits<Real>::name;
    if constexpr (name == "binary32") {
        return is_complex ? reference::binary32_complex_file : reference::binary32_real_file;
    } else if constexpr (name == "binary64") {
        return is_complex ? reference::binary64_complex_file : reference::binary64_real_file;
    } else if constexpr (name == "binary128") {
        return is_complex ? reference::binary128_complex_file : reference::binary128_real_file;
    } else {
        return is_complex ? reference::mpfr256_complex_file : reference::mpfr256_real_file;
    }
}

mahoqc::io::OutputOptions options_in(const std::filesystem::path& directory) {
    mahoqc::io::OutputOptions output;
    output.directory = directory;
    output.prefix = "water";
    return output;
}

// Writes `values` to a side-car file, compares the file with the reference,
// and reads it back.
template <typename Scalar>
void check_reference_file(const std::vector<Scalar>& values, reference::ExpectedFile expected) {
    using Real = typename scalar_traits<Scalar>::real_type;
    constexpr bool binary = mahoqc::io::stored_in_binary_file<Real>();
    constexpr bool is_complex = scalar_traits<Scalar>::is_complex;
    mahoqc::test::TemporaryDirectory directory;
    const mahoqc::io::OutputOptions output = options_in(directory.path());
    const std::vector<Index> shape{static_cast<Index>(values.size())};
    const JsonValue description =
        mahoqc::io::side_car_array<Scalar>(values, shape, "hartree", "overlap", output);

    const std::string file_name = binary ? "water.overlap.bin" : "water.overlap.txt";
    const std::string bytes = read_bytes(directory.path() / file_name);
    MAHOQC_CHECK((binary ? to_hex(bytes) : bytes) == expected.hex);
    MAHOQC_CHECK(description.find("sha256")->string_value() == expected.sha256);
    // Only the final file is left in the directory.
    MAHOQC_CHECK(std::distance(std::filesystem::directory_iterator(directory.path()),
                               std::filesystem::directory_iterator()) == 1);

    std::string expected_description =
        R"({"unit": "hartree", "shape": [)" + std::to_string(values.size()) + R"(], "file": ")" +
        file_name + R"(", "element_type": ")" + std::string(scalar_traits<Real>::name) + "\", ";
    if (!binary) {
        expected_description += R"("precision_bits": 256, )";
    }
    expected_description += std::string(R"("complex": )") + (is_complex ? "true" : "false") + ", ";
    if (binary) {
        expected_description += R"("byte_order": "little", )";
    }
    expected_description +=
        R"("symmetry": "none", "sha256": ")" + std::string(expected.sha256) + "\"}";
    MAHOQC_CHECK(description == parse_json(expected_description));

    const mahoqc::io::ArrayData<Scalar> read =
        mahoqc::io::read_array<Scalar>(description, location, directory.path(), "hartree");
    MAHOQC_CHECK(read.unit == "hartree");
    MAHOQC_CHECK(read.shape == shape);
    MAHOQC_CHECK(same_elements(read.values, values));
}

// Writes `values` inline and reads them back.
template <typename Scalar> void check_inline(const std::vector<Scalar>& values) {
    const std::vector<Index> shape{static_cast<Index>(values.size())};
    const JsonValue description = mahoqc::io::inline_array<Scalar>(values, shape, "bohr");
    // Through the text, as a consumer of the output document reads it.
    const JsonValue reread = parse_json(mahoqc::io::write_json(description));
    const mahoqc::io::ArrayData<Scalar> read =
        mahoqc::io::read_array<Scalar>(reread, location, ".", "bohr");
    MAHOQC_CHECK(same_elements(read.values, values));
    MAHOQC_CHECK((description.find("complex") != nullptr) == scalar_traits<Scalar>::is_complex);
}

template <RealScalar Real> void test_reference_files() {
    using Complex = typename scalar_traits<Real>::complex_type;
    const std::vector<Real> values = reference_values<Real>();
    check_reference_file<Real>(values, expected_file<Real>(false));
    check_reference_file<Complex>(complex_values(values), expected_file<Real>(true));
    check_inline<Real>(values);
    check_inline<Complex>(complex_values(values));

    if constexpr (scalar_traits<Real>::name == "binary64") {
        // The inline form of binary64: the shortest decimal that reads back.
        const JsonValue description =
            mahoqc::io::inline_array<Real>(values, std::vector<Index>{11}, "bohr");
        const std::vector<JsonValue>& elements = description.find("values")->elements();
        for (std::size_t index = 0; index < elements.size(); ++index) {
            MAHOQC_CHECK(elements[index].number_text() == reference::binary64_inline[index]);
        }
    }
    if constexpr (!mahoqc::io::written_as_json_number<Real>()) {
        // Wider types are written as strings.
        const JsonValue description = mahoqc::io::inline_array<Real>(
            values, std::vector<Index>{static_cast<Index>(values.size())}, "bohr");
        MAHOQC_CHECK(description.find("values")->elements()[0].kind() ==
                     mahoqc::io::JsonKind::string);
    }
}

template <RealScalar Real> void test_inline_limit_and_shapes() {
    using Complex = typename scalar_traits<Real>::complex_type;
    mahoqc::test::TemporaryDirectory directory;
    mahoqc::io::OutputOptions output = options_in(directory.path());
    // An array of shape 2 x 3 x 2 with element (i, j, k) = i + 10 j + 100 k at
    // position i + 2 (j + 3 k): first index fastest.
    const std::vector<Index> shape{2, 3, 2};
    std::vector<Real> values;
    for (Index k = 0; k < 2; ++k) {
        for (Index j = 0; j < 3; ++j) {
            for (Index i = 0; i < 2; ++i) {
                values.push_back(mahoqc::math::from_integer<Real>(i + 10 * j + 100 * k));
            }
        }
    }
    output.inline_limit = 12;
    const JsonValue at_limit = mahoqc::io::array_quantity<Real>(values, shape, "bohr", "a", output);
    MAHOQC_CHECK(at_limit.find("values") != nullptr && at_limit.find("file") == nullptr);
    MAHOQC_CHECK(*at_limit.find("shape") == parse_json("[2, 3, 2]"));
    output.inline_limit = 11;
    const JsonValue above = mahoqc::io::array_quantity<Real>(values, shape, "bohr", "a", output);
    MAHOQC_CHECK(above.find("values") == nullptr && above.find("file") != nullptr);
    for (const JsonValue* description : {&at_limit, &above}) {
        const mahoqc::io::ArrayData<Real> read =
            mahoqc::io::read_array<Real>(*description, location, directory.path(), "bohr");
        MAHOQC_CHECK(read.shape == shape);
        MAHOQC_CHECK(same_elements(read.values, values));
        // Element (1, 2, 1) is at position 1 + 2 (2 + 3 * 1) = 11.
        MAHOQC_CHECK(read.values[11] == Real(121));
    }

    // A complex element counts as one element.
    const std::vector<Complex> complex = complex_values(values);
    output.inline_limit = 12;
    MAHOQC_CHECK(
        mahoqc::io::array_quantity<Complex>(complex, shape, "bohr", "c", output).find("values") !=
        nullptr);

    // Empty arrays.
    const std::vector<Real> none;
    const std::vector<Index> empty_shape{0, 4};
    output.inline_limit = 0;
    const JsonValue empty =
        mahoqc::io::array_quantity<Real>(none, empty_shape, "bohr", "e", output);
    MAHOQC_CHECK(empty.find("values") != nullptr);
    const JsonValue empty_file =
        mahoqc::io::side_car_array<Real>(none, empty_shape, "bohr", "e", output);
    MAHOQC_CHECK(mahoqc::io::read_array<Real>(empty_file, location, directory.path(), "bohr")
                     .values.empty());
}

// `description` with the member `key` replaced by `value`.
JsonValue replaced(const JsonValue& description, std::string_view key, const JsonValue& value) {
    JsonValue result = JsonValue::object();
    for (const mahoqc::io::JsonMember& member : description.members()) {
        result.add(member.key, member.key == key ? value : member.value);
    }
    return result;
}

template <RealScalar Real> void test_errors() {
    using Complex = typename scalar_traits<Real>::complex_type;
    const auto invalid = ErrorKind::invalid_input;
    mahoqc::test::TemporaryDirectory directory;
    const std::filesystem::path& path = directory.path();
    mahoqc::io::OutputOptions output = options_in(path);
    const std::vector<Real> values = reference_values<Real>();
    const std::vector<Index> shape{static_cast<Index>(values.size())};
    const JsonValue description =
        mahoqc::io::side_car_array<Real>(values, shape, "hartree", "overlap", output);
    const std::filesystem::path file = path / description.find("file")->string_value();
    const std::string bytes = read_bytes(file);
    const auto read = [&](const JsonValue& changed) {
        return mahoqc::io::read_array<Real>(changed, location, path, "hartree");
    };

    // The description.
    MAHOQC_CHECK_THROWS_AT(mahoqc::io::read_array<Real>(description, location, path, "bohr"),
                           invalid, "results.matrix.unit");
    MAHOQC_CHECK_THROWS_AT(mahoqc::io::read_array<Complex>(description, location, path, "hartree"),
                           invalid, "results.matrix.complex");
    const std::string_view other_type =
        scalar_traits<Real>::name == "binary32" ? "binary64" : "binary32";
    MAHOQC_CHECK_THROWS_AT(
        read(replaced(description, "element_type", JsonValue::string(other_type))), invalid,
        "results.matrix.element_type");
    MAHOQC_CHECK_THROWS_AT(read(replaced(description, "symmetry", JsonValue::string("packed"))),
                           invalid, "results.matrix.symmetry");
    MAHOQC_CHECK_THROWS_AT(read(replaced(description, "shape", parse_json("[-1]"))), invalid,
                           "results.matrix.shape[0]");
    MAHOQC_CHECK_THROWS_AT(read(replaced(description, "shape", parse_json("[]"))), invalid,
                           "results.matrix.shape");
    MAHOQC_CHECK_THROWS_AT(
        read(replaced(description, "shape", parse_json("[4294967296, 4294967296]"))), invalid,
        "results.matrix.shape");
    MAHOQC_CHECK_THROWS_AT(read(replaced(description, "shape", parse_json("[2.0]"))), invalid,
                           "results.matrix.shape[0]");
    MAHOQC_CHECK_THROWS_AT(read(replaced(description, "sha256", JsonValue::string("ABC"))), invalid,
                           "results.matrix.sha256");
    MAHOQC_CHECK_THROWS_AT(read(replaced(description, "file", JsonValue::string("../x.bin"))),
                           invalid, "results.matrix.file");
    MAHOQC_CHECK_THROWS_AT(read(replaced(description, "file", JsonValue::string("missing.bin"))),
                           ErrorKind::io_failure, "results.matrix.file");
    {
        JsonValue extra = description;
        extra.add("comment", JsonValue::string("x"));
        MAHOQC_CHECK_THROWS_AT(read(extra), invalid, "results.matrix.comment");
    }
    if constexpr (mahoqc::io::stored_in_binary_file<Real>()) {
        MAHOQC_CHECK_THROWS_AT(read(replaced(description, "byte_order", JsonValue::string("big"))),
                               invalid, "results.matrix.byte_order");
    } else {
        MAHOQC_CHECK_THROWS_AT(
            read(replaced(description, "precision_bits", JsonValue::integer(512))), invalid,
            "results.matrix.precision_bits");
    }

    // The file: a changed byte, a missing byte, an extra byte. The checksum
    // or the size detects each before the contents are used.
    std::string changed = bytes;
    changed[changed.size() / 2] = static_cast<char>(changed[changed.size() / 2] ^ 0x01);
    write_bytes(file, changed);
    MAHOQC_CHECK_THROWS_AT(read(description), invalid, "results.matrix.file");
    write_bytes(file, std::string_view(bytes).substr(0, bytes.size() - 1));
    MAHOQC_CHECK_THROWS_AT(read(description), invalid, "results.matrix.file");
    write_bytes(file, bytes + "0");
    MAHOQC_CHECK_THROWS_AT(read(description), invalid, "results.matrix.file");
    // A file whose checksum matches but whose contents are malformed.
    const std::string malformed = mahoqc::io::stored_in_binary_file<Real>()
                                      ? std::string(bytes.size(), '\xFF') // NaN encodings
                                      : bytes + "1e+00\n";
    write_bytes(file, malformed);
    MAHOQC_CHECK_THROWS_AT(
        read(replaced(description, "sha256", JsonValue::string(mahoqc::io::sha256_hex(malformed)))),
        invalid, "results.matrix.file");
    if constexpr (!mahoqc::io::stored_in_binary_file<Real>()) {
        // Each malformed text replaces a file written under its own quantity
        // name, since a name is written once per run.
        char name_suffix = 'a';
        for (const std::string& text :
             {std::string("1e+00 \n"), std::string("1e+00\r\n"), std::string("\n"),
              std::string("+1e+00\n"), std::string("1e+00")}) {
            const std::vector<Index> one{1};
            const JsonValue small =
                mahoqc::io::side_car_array<Real>(std::vector<Real>{Real(1)}, one, "hartree",
                                                 std::string("small") + name_suffix++, output);
            const std::filesystem::path small_file = path / small.find("file")->string_value();
            write_bytes(small_file, text);
            MAHOQC_CHECK_THROWS_AT(
                read(replaced(small, "sha256", JsonValue::string(mahoqc::io::sha256_hex(text)))),
                invalid, "results.matrix.file");
        }
    }

    // Writing: a value that is not finite, a missing prefix, a quantity name
    // that is not a key, a shape that does not match, and a missing directory.
    {
        mahoqc::test::TemporaryDirectory empty;
        const mahoqc::io::OutputOptions empty_output = options_in(empty.path());
        std::vector<Real> with_infinity = values;
        with_infinity.back() = Real(scalar_traits<Real>::largest() * 2);
        MAHOQC_CHECK_THROWS(mahoqc::io::side_car_array<Real>(with_infinity, shape, "hartree",
                                                             "overlap", empty_output),
                            ErrorKind::numerical_failure);
        // Neither the file nor its temporary is left behind.
        MAHOQC_CHECK(std::filesystem::is_empty(empty.path()));
        MAHOQC_CHECK_THROWS(mahoqc::io::inline_array<Real>(with_infinity, shape, "hartree"),
                            ErrorKind::numerical_failure);
    }
    mahoqc::io::OutputOptions no_prefix = output;
    no_prefix.prefix.clear();
    MAHOQC_CHECK_THROWS_AT(
        mahoqc::io::side_car_array<Real>(values, shape, "hartree", "overlap", no_prefix), invalid,
        "output.prefix");
    MAHOQC_CHECK_THROWS(
        mahoqc::io::side_car_array<Real>(values, shape, "hartree", "Overlap", output),
        ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(mahoqc::io::side_car_array<Real>(values, std::vector<Index>{2}, "hartree",
                                                         "overlap", output),
                        ErrorKind::internal_error);
    mahoqc::io::OutputOptions nowhere = output;
    nowhere.directory = path / "does-not-exist";
    MAHOQC_CHECK_THROWS(
        mahoqc::io::side_car_array<Real>(values, shape, "hartree", "overlap", nowhere),
        ErrorKind::io_failure);

    // A file name that is not a plain file name is refused on reading; the
    // writer obeys the same rule for the prefix.
    for (const std::string_view name : {"a\\b.bin", ".hidden.bin", "a b.bin", "", "x/y.bin"}) {
        MAHOQC_CHECK_THROWS_AT(read(replaced(description, "file", JsonValue::string(name))),
                               invalid, "results.matrix.file");
    }
    {
        mahoqc::io::OutputOptions backslash = output;
        backslash.prefix = "a\\b";
        MAHOQC_CHECK_THROWS(
            mahoqc::io::side_car_array<Real>(values, shape, "hartree", "other", backslash),
            ErrorKind::internal_error);
    }

    // Inline arrays.
    const JsonValue inline_description = mahoqc::io::inline_array<Real>(values, shape, "hartree");
    MAHOQC_CHECK_THROWS_AT(read(replaced(inline_description, "shape", parse_json("[2]"))), invalid,
                           "results.matrix.values");
    JsonValue bad_values = JsonValue::array();
    bad_values.append(JsonValue::string("NaN"));
    MAHOQC_CHECK_THROWS_AT(read(replaced(replaced(inline_description, "shape", parse_json("[1]")),
                                         "values", bad_values)),
                           invalid, "results.matrix.values[0]");
    JsonValue too_large = JsonValue::array();
    too_large.append(JsonValue::number("1e400000000"));
    MAHOQC_CHECK_THROWS_AT(read(replaced(replaced(inline_description, "shape", parse_json("[1]")),
                                         "values", too_large)),
                           invalid, "results.matrix.values[0]");
    MAHOQC_CHECK_THROWS_AT(read(replaced(inline_description, "values", JsonValue::string("x"))),
                           invalid, "results.matrix.values");
    {
        JsonValue claimed_complex = inline_description;
        claimed_complex.add("complex", JsonValue::boolean(true));
        MAHOQC_CHECK_THROWS_AT(read(claimed_complex), invalid, "results.matrix.complex");
    }
    // A complex inline array must state that it is complex, and each element
    // is a pair.
    const std::vector<Complex> complex = complex_values(values);
    const JsonValue complex_inline = mahoqc::io::inline_array<Complex>(complex, shape, "hartree");
    MAHOQC_CHECK_THROWS_AT(
        mahoqc::io::read_array<Complex>(inline_description, location, path, "hartree"), invalid,
        "results.matrix.complex");
    JsonValue triple = JsonValue::array();
    JsonValue& element = triple.append(JsonValue::array());
    element.append(JsonValue::integer(1));
    element.append(JsonValue::integer(2));
    element.append(JsonValue::integer(3));
    MAHOQC_CHECK_THROWS_AT(
        mahoqc::io::read_array<Complex>(
            replaced(replaced(complex_inline, "shape", parse_json("[1]")), "values", triple),
            location, path, "hartree"),
        invalid, "results.matrix.values[0]");
}

// A text file whose description claims far more elements than it holds, with
// a matching checksum, is rejected before storage for the claimed count is
// reserved.
template <RealScalar Real> void test_untrusted_shape() {
    mahoqc::test::TemporaryDirectory directory;
    const std::string text = mahoqc::io::stored_in_binary_file<Real>()
                                 ? std::string(sizeof(Real), '\0')
                                 : mahoqc::format_decimal(Real(1)) + "\n";
    write_bytes(directory.path() / "small.dat", text);
    std::string description = R"({"unit": "hartree", "shape": [1099511627776], "file": "small.dat",
                                  "element_type": ")" +
                              std::string(scalar_traits<Real>::name) + "\", ";
    if constexpr (mahoqc::io::stored_in_binary_file<Real>()) {
        description += R"("complex": false, "byte_order": "little", )";
    } else {
        description += "\"precision_bits\": " + std::to_string(scalar_traits<Real>::precision()) +
                       R"(, "complex": false, )";
    }
    description += R"("symmetry": "none", "sha256": ")" + mahoqc::io::sha256_hex(text) + "\"}";
    MAHOQC_CHECK_THROWS_AT(mahoqc::io::read_array<Real>(parse_json(description), location,
                                                        directory.path(), "hartree"),
                           ErrorKind::invalid_input, "results.matrix.file");
}

// A quantity is written at most once per output directory and prefix in a
// process; a second write is a defect of the caller and leaves the first file
// intact.
template <RealScalar Real> void test_written_once() {
    mahoqc::test::TemporaryDirectory directory;
    const mahoqc::io::OutputOptions output = options_in(directory.path());
    const std::vector<Index> shape{2};
    const std::vector<Real> first{Real(1), Real(2)};
    const JsonValue description =
        mahoqc::io::side_car_array<Real>(first, shape, "hartree", "fock", output);
    MAHOQC_CHECK_THROWS(mahoqc::io::side_car_array<Real>(std::vector<Real>{Real(3), Real(4)}, shape,
                                                         "hartree", "fock", output),
                        ErrorKind::internal_error);
    MAHOQC_CHECK(same_elements(
        mahoqc::io::read_array<Real>(description, location, directory.path(), "hartree").values,
        first));
    // Another spelling of the same directory is the same output.
    mahoqc::io::OutputOptions spelled = output;
    spelled.directory = directory.path() / "." / "";
    MAHOQC_CHECK_THROWS(mahoqc::io::side_car_array<Real>(first, shape, "hartree", "fock", spelled),
                        ErrorKind::internal_error);
    // Another prefix is another file.
    mahoqc::io::OutputOptions other = output;
    other.prefix = "ice";
    static_cast<void>(mahoqc::io::side_car_array<Real>(first, shape, "hartree", "fock", other));
    // A write that failed does not count.
    mahoqc::io::OutputOptions failing = output;
    failing.prefix = "failing";
    std::vector<Real> infinite = first;
    infinite.back() = Real(scalar_traits<Real>::largest() * 2);
    MAHOQC_CHECK_THROWS(
        mahoqc::io::side_car_array<Real>(infinite, shape, "hartree", "fock", failing),
        ErrorKind::numerical_failure);
    static_cast<void>(mahoqc::io::side_car_array<Real>(first, shape, "hartree", "fock", failing));
}

// stage_side_car: the bytes of side_car_array, a final name only at publish(), the
// members `packing` and `symmetry`, and the bound of the buffer.
template <RealScalar Real> void test_staged_files() {
    using Complex = typename scalar_traits<Real>::complex_type;
    mahoqc::test::TemporaryDirectory directory;
    const std::filesystem::path& path = directory.path();
    const mahoqc::io::OutputOptions output = options_in(path);
    // Longer than two blocks of the writer in every type. A number in text has at least
    // as many characters as the digits of 1/3 at 256 bits.
    constexpr Index two_blocks = 2 * Index{mahoqc::io::detail::write_block_size};
    Index count = two_blocks / 77 + 1000;
    if constexpr (mahoqc::io::stored_in_binary_file<Real>()) {
        count = two_blocks / mahoqc::io::binary_element_size<Real>() + 1;
    }
    std::vector<Real> values;
    for (Index i = 0; i < count; ++i) {
        values.push_back(Real(Real(i - 7) / Real(3)));
    }
    const std::vector<Index> shape{count};
    const JsonValue whole =
        mahoqc::io::side_car_array<Real>(values, shape, "dimensionless", "whole", output);
    const std::span<const Real> all(values);
    const std::vector<std::span<const Real>> pieces{all.first(3), all.subspan(3, 0),
                                                    all.subspan(3)};
    const std::string extension = mahoqc::io::stored_in_binary_file<Real>() ? ".bin" : ".txt";
    MAHOQC_CHECK(std::filesystem::file_size(path / ("water.whole" + extension)) > two_blocks);
    const std::filesystem::path file = path / ("water.pieces" + extension);
    write_bytes(file, "earlier");
    const auto files = [&path] {
        return std::distance(std::filesystem::directory_iterator(path),
                             std::filesystem::directory_iterator());
    };
    {
        auto staged =
            mahoqc::io::stage_side_car<Real>(pieces, shape, "dimensionless", "pieces", output);
        MAHOQC_CHECK(read_bytes(file) == "earlier" && files() == 3);
        // The final name appears when a moved file is published.
        auto moved = std::move(staged);
        moved.publish();
        MAHOQC_CHECK(files() == 2);
        MAHOQC_CHECK(read_bytes(file) == read_bytes(path / ("water.whole" + extension)));
        MAHOQC_CHECK(moved.description().find("sha256")->string_value() ==
                     whole.find("sha256")->string_value());
        MAHOQC_CHECK(moved.description().find("symmetry")->string_value() == "none");
        MAHOQC_CHECK(moved.description().find("packing") == nullptr);
    }
    // Without publish() nothing is left; the name counts as used all the same.
    {
        const auto dropped = mahoqc::io::stage_side_car<Real>(
            pieces, shape, "dimensionless", "dropped", output, mahoqc::io::SpinBlockPacking{2, 5});
        const JsonValue& packing = *dropped.description().find("packing");
        MAHOQC_CHECK(dropped.description().find("symmetry")->string_value() == "rdm_spin_blocks");
        MAHOQC_CHECK(packing.find("order")->number_text() == "2" &&
                     packing.find("orbitals")->number_text() == "5");
        MAHOQC_CHECK(files() == 3);
    }
    MAHOQC_CHECK(files() == 2);
    MAHOQC_CHECK_THROWS(
        mahoqc::io::stage_side_car<Real>(pieces, shape, "dimensionless", "pieces", output),
        ErrorKind::internal_error);
    MAHOQC_CHECK_THROWS(mahoqc::io::stage_side_car<Real>(pieces, std::vector<Index>{count - 1},
                                                         "dimensionless", "shape", output),
                        ErrorKind::internal_error);
    values.back() = Real(scalar_traits<Real>::largest() * 2);
    MAHOQC_CHECK_THROWS(
        mahoqc::io::stage_side_car<Real>(pieces, shape, "dimensionless", "infinite", output),
        ErrorKind::numerical_failure);
    MAHOQC_CHECK(files() == 2 && read_bytes(file) != "earlier");

    // The bound: every element of the longest text, and at most one block and an element.
    const Index one = mahoqc::io::side_car_buffer_bytes<Real>(1) - 1;
    for (const Real& value : {Real(-scalar_traits<Real>::largest()),
                              Real(-scalar_traits<Real>::smallest_normal() / Real(3))}) {
        std::string text;
        mahoqc::io::detail::append_element(text, value);
        MAHOQC_CHECK(static_cast<Index>(text.size()) <= one);
    }
    MAHOQC_CHECK(mahoqc::io::side_car_buffer_bytes<Real>(0) == 1);
    MAHOQC_CHECK(mahoqc::io::side_car_buffer_bytes<Real>(100) == 100 * one + 1);
    MAHOQC_CHECK(mahoqc::io::side_car_buffer_bytes<Real>(Index{1} << 60) == (1 << 20) + one);
    MAHOQC_CHECK(mahoqc::io::side_car_buffer_bytes<Complex>(100) == 200 * one + 1);
}

// The temporary file of a side-car file: created new, never through an
// existing name or symbolic link, and distinct for two writers of one final
// name.
void test_temporary_files() {
    using mahoqc::io::detail::AtomicFileWriter;
    mahoqc::test::TemporaryDirectory directory;
    const std::filesystem::path& path = directory.path();
    const std::filesystem::path final_path = path / "water.q.bin";
    write_bytes(path / "victim.txt", "precious\n");

    // A symbolic link at the first temporary name tried, and at the name
    // pattern of the random suffix.
    std::filesystem::create_symlink(path / "victim.txt", path / "water.q.bin.partial-fixed");
    std::filesystem::create_symlink(path / "victim.txt", path / "water.q.bin.partial");
    int calls = 0;
    const auto suffixes = [&calls]() -> std::string {
        return (calls++ == 0) ? ".partial-fixed" : ".partial-second";
    };
    {
        AtomicFileWriter writer(final_path, suffixes);
        MAHOQC_CHECK(calls == 2);
        MAHOQC_CHECK(writer.temporary_path() == path / "water.q.bin.partial-second");
        writer.write("data");
        writer.commit();
    }
    MAHOQC_CHECK(read_bytes(path / "victim.txt") == "precious\n");
    MAHOQC_CHECK(std::filesystem::is_regular_file(std::filesystem::symlink_status(final_path)));
    MAHOQC_CHECK(read_bytes(final_path) == "data");
    MAHOQC_CHECK(!std::filesystem::exists(path / "water.q.bin.partial-second"));

    // A writer that only ever meets existing names gives up with io_failure.
    MAHOQC_CHECK_THROWS(AtomicFileWriter(final_path, [] { return std::string(".partial-fixed"); }),
                        ErrorKind::io_failure);
    MAHOQC_CHECK(read_bytes(path / "victim.txt") == "precious\n");

    // Two writers of the same final name, open at the same time, have two
    // temporary files; the later commit wins and nothing is left behind.
    {
        AtomicFileWriter first(final_path);
        AtomicFileWriter second(final_path);
        MAHOQC_CHECK(first.temporary_path() != second.temporary_path());
        MAHOQC_CHECK(std::filesystem::exists(first.temporary_path()) &&
                     std::filesystem::exists(second.temporary_path()));
        const std::string pattern = "water.q.bin.partial-";
        const std::string name = first.temporary_path().filename().string();
        MAHOQC_CHECK(name.size() == pattern.size() + 16 && name.starts_with(pattern));
        first.write("first");
        second.write("second");
        first.commit();
        second.commit();
    }
    MAHOQC_CHECK(read_bytes(final_path) == "second");

    // A competitor appears after streaming begins. A refused commit releases
    // the path claim, so a subsequent exclusive writer can publish it.
    using Writer = mahoqc::io::CheckedFileWriter;
    const std::filesystem::path target = path / "export";
    {
        Writer writer(target);
        writer.write("ours");
        write_bytes(target, "competitor");
        MAHOQC_CHECK_THROWS_AT(writer.commit_exclusive(),
                               ErrorKind::invalid_input, "file");
        MAHOQC_CHECK(read_bytes(target) == "competitor");
    }
    // Inject faults only in cleanup after the failed exclusive link.
    for (const bool interrupted : {true, false}) {
        AtomicFileWriter writer(target);
        writer.write("ours");
        const auto temporary = writer.temporary_path();
        int attempts = 0;
        const auto cleanup = [&](const char* name) -> int {
            ++attempts;
            if (interrupted && attempts > 1) {
                return ::unlink(name);
            }
            errno = interrupted ? EINTR : EACCES;
            return -1;
        };
        try {
            writer.commit(true, cleanup);
            MAHOQC_CHECK(false);
        } catch (const mahoqc::Error& error) {
            MAHOQC_CHECK(error.kind() == ErrorKind::invalid_input && error.location() == "file");
            const std::string message = error.what();
            MAHOQC_CHECK(message.find("Target already exists") != std::string::npos);
            if (!interrupted) {
                MAHOQC_CHECK(message.find(temporary.string()) != std::string::npos);
                const auto reason = std::generic_category().message(EACCES);
                MAHOQC_CHECK(message.find(reason) != std::string::npos);
            }
        }
        MAHOQC_CHECK(attempts == (interrupted ? 2 : 1));
        MAHOQC_CHECK(std::filesystem::exists(temporary) == !interrupted);
        MAHOQC_CHECK(read_bytes(target) == "competitor");
        std::filesystem::remove(temporary);
    }
    std::filesystem::remove(target);
    {
        Writer writer(target);
        writer.write("abc");
        MAHOQC_CHECK(writer.commit_exclusive() ==
                     "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
        MAHOQC_CHECK(read_bytes(target) == "abc");
    }
    std::filesystem::remove(target); // Final directory count also checks for leaked temporaries.

    // close() is the first half of commit(): nothing can be written after it, and the
    // final name still appears only at commit().
    {
        AtomicFileWriter writer(path / "closed.bin");
        writer.write("complete");
        writer.close();
        MAHOQC_CHECK_THROWS(writer.write("more"), ErrorKind::internal_error);
        MAHOQC_CHECK(!std::filesystem::exists(path / "closed.bin"));
        writer.commit();
        MAHOQC_CHECK(read_bytes(path / "closed.bin") == "complete");
    }
    std::filesystem::remove(path / "closed.bin");

    // A writer destroyed before commit removes its temporary file; a failed
    // rename (onto a directory) removes it too.
    std::filesystem::path abandoned;
    {
        AtomicFileWriter writer(final_path);
        abandoned = writer.temporary_path();
        writer.write("x");
    }
    MAHOQC_CHECK(!std::filesystem::exists(abandoned));
    std::filesystem::create_directory(path / "taken.bin");
    {
        AtomicFileWriter writer(path / "taken.bin");
        abandoned = writer.temporary_path();
        MAHOQC_CHECK_THROWS(writer.commit(), ErrorKind::io_failure);
    }
    MAHOQC_CHECK(!std::filesystem::exists(abandoned));
    // Left: the victim, the two links, the final file, and the directory.
    MAHOQC_CHECK(std::distance(std::filesystem::directory_iterator(path),
                               std::filesystem::directory_iterator()) == 5);
}

} // namespace

int main() {
    return mahoqc::test::run([] {
        mahoqc::test::for_each_real_type([]<typename Real>(std::type_identity<Real>) {
            test_reference_files<Real>();
            test_inline_limit_and_shapes<Real>();
            test_errors<Real>();
            test_untrusted_shape<Real>();
            test_written_once<Real>();
            test_staged_files<Real>();
        });
        test_temporary_files();
    });
}
