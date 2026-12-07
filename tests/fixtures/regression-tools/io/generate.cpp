// Writes the io interop fixture of tests/test_regression_tools.py.
//
// For one scalar type, the program writes an input document and an XYZ file
// into a directory, reads them back with the io module exactly as a MahoQC
// executable does (io::load_input_document, io::read_input), and writes the
// output document io produces (io::success_document, io::write_json) with
// these results:
//
//   energy, amplitude              a real and a complex scalar quantity
//   inline_real, inline_complex    arrays written inline (io::inline_array)
//   file_real, file_complex        the same arrays in side-car files
//                                  (io::side_car_array)
//
// It also writes oracle.txt: every element of the real and complex arrays in
// the exact hexadecimal form of MPFR (%Ra), an independent statement of the
// values the side-car files must decode to.
//
// The values cover zero, negative zero, one, -1/3, 1/10, and, for the binary
// types, the largest finite value, the smallest normal value, the smallest
// subnormal value, and the largest subnormal value. The mpfr values stay within
// the decimal exponent bound of docs/design/regression-harness.md.
//
// The program needs a build with binary128 and mpfr enabled. The commands that
// produced the committed fixture are in README.md next to this file.

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/scalar.hpp"
#include "mahoqc/core/scalar_traits.hpp"
#include "mahoqc/io/input.hpp"
#include "mahoqc/io/json.hpp"
#include "mahoqc/io/output.hpp"
#include "mahoqc/io/sidecar.hpp"
#include "mahoqc/io/values.hpp"

#include <mpfr.h>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <string>
#include <type_traits>
#include <vector>

namespace {

using namespace mahoqc;

// The exact value of a real in MPFR's hexadecimal form.
template <typename Real> std::string hexadecimal(const Real& value) {
    char* text = nullptr;
    if constexpr (std::is_same_v<Real, MultiPrecision>) {
        mpfr_asprintf(&text, "%Ra", value.get_mpfr_t());
    } else {
        mpfr_t exact;
        mpfr_init2(exact, 113);
        if constexpr (std::is_same_v<Real, Binary32>) {
            mpfr_set_flt(exact, value, MPFR_RNDN);
        } else if constexpr (std::is_same_v<Real, Binary64>) {
            mpfr_set_d(exact, value, MPFR_RNDN);
        } else {
            mpfr_set_float128(exact, value, MPFR_RNDN);
        }
        mpfr_asprintf(&text, "%Ra", exact);
        mpfr_clear(exact);
    }
    std::string result(text);
    mpfr_free_str(text);
    return result;
}

template <typename Real> std::vector<Real> fixture_values() {
    std::vector<Real> values;
    values.push_back(Real(0));
    values.push_back(-Real(0));
    values.push_back(Real(1));
    values.push_back(-Real(1) / Real(3));
    values.push_back(parse_decimal<Real>("1e-01"));
    if constexpr (std::is_same_v<Real, MultiPrecision>) {
        values.push_back(parse_decimal<Real>("2.5e-99999"));
        values.push_back(parse_decimal<Real>("-7.25e+12345"));
    } else {
        const Real smallest_normal = scalar_traits<Real>::smallest_normal();
        const Real smallest_subnormal = smallest_normal * scalar_traits<Real>::epsilon();
        values.push_back(scalar_traits<Real>::largest());
        values.push_back(-smallest_normal);
        values.push_back(smallest_subnormal);
        values.push_back(-(smallest_normal - smallest_subnormal));
    }
    return values;
}

std::string input_text(const std::string& name) {
    const std::string precision = (name == "mpfr") ? ", \"precision_bits\": 256" : "";
    return "{\n"
           "  \"schema\": { \"name\": \"mahoqc-input\", \"version\": 1 },\n"
           "  \"system\": { \"geometry\": { \"file\": \"h2.xyz\" }, \"charge\": 0, \"multiplicity\": 1 },\n"
           "  \"method\": { \"name\": \"io-fixture\" },\n"
           "  \"numerics\": { \"scalar_type\": \"" +
           name + "\"" + precision +
           " },\n"
           "  \"output\": { \"directory\": \"files\", \"inline_limit\": 4 }\n"
           "}\n";
}

template <typename Real> int write_fixture(const std::filesystem::path& directory) {
    using Complex = typename scalar_traits<Real>::complex_type;
    const std::string name(scalar_traits<Real>::name);
    std::filesystem::create_directories(directory / "files");
    std::ofstream(directory / "input.json", std::ios::binary) << input_text(name);
    std::ofstream(directory / "h2.xyz", std::ios::binary)
        << "2\nHydrogen molecule, io interop fixture\nH 0.0 0.0 0.0\nH 0.0 0.0 +0.74\n";

    const io::InputDocument document = io::load_input_document((directory / "input.json").string());
    const io::Input<Real> input = io::read_input<Real>(document.json, document.source);

    const std::vector<Real> reals = fixture_values<Real>();
    std::vector<Complex> complexes;
    for (std::size_t index = 0; index < reals.size(); ++index) {
        complexes.push_back(Complex(reals[index], reals[(index + 1) % reals.size()]));
    }
    const std::vector<Index> shape{static_cast<Index>(reals.size())};
    const io::OutputOptions& output = input.settings.output;

    io::JsonValue results = io::JsonValue::object();
    results.add("energy", io::quantity(reals[3], "hartree"));
    results.add("amplitude", io::quantity(complexes[3], "hartree"));
    results.add("inline_real", io::inline_array<Real>(reals, shape, "hartree"));
    results.add("inline_complex", io::inline_array<Complex>(complexes, shape, "hartree"));
    results.add("file_real", io::side_car_array<Real>(reals, shape, "hartree", "file_real", output));
    results.add("file_complex",
                io::side_car_array<Complex>(complexes, shape, "hartree", "file_complex", output));

    io::OutputParts parts;
    parts.provenance = io::provenance_record("mahoqc-io-fixture", io::scalar_type_record<Real>(),
                                             io::LinearAlgebraBackEnd{"none", 1});
    parts.input = input.echo;
    parts.thresholds = io::JsonValue::object();
    parts.run.started = std::chrono::system_clock::time_point{};
    std::ofstream(directory / "output.json", std::ios::binary)
        << io::write_json(io::success_document(parts, std::move(results)));

    std::ofstream oracle(directory / "oracle.txt", std::ios::binary);
    for (std::size_t index = 0; index < reals.size(); ++index) {
        oracle << "real " << index << " " << hexadecimal(reals[index]) << "\n";
    }
    for (std::size_t index = 0; index < complexes.size(); ++index) {
        oracle << "complex " << index << " " << hexadecimal(Real(complexes[index].real())) << " "
               << hexadecimal(Real(complexes[index].imag())) << "\n";
    }
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: generate <directory> binary32|binary64|binary128|mpfr\n";
        return 2;
    }
    const std::filesystem::path directory = argv[1];
    const std::string type = argv[2];
    establish_numerical_context(NumericalContext{256});
    try {
        if (type == "binary32") {
            return write_fixture<Binary32>(directory);
        }
        if (type == "binary64") {
            return write_fixture<Binary64>(directory);
        }
        if (type == "binary128") {
            return write_fixture<Binary128>(directory);
        }
        if (type == "mpfr") {
            return write_fixture<MultiPrecision>(directory);
        }
    } catch (const std::exception& error) {
        std::cerr << "generate: " << error.what() << "\n";
        return 1;
    }
    std::cerr << "generate: unknown scalar type " << type << "\n";
    return 2;
}
