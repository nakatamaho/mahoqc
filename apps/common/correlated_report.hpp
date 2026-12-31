// What the programs with the gradient of a correlated energy read and print alike: a section of
// steps and density matrices, the terms of the gradient, the records of the response and of the
// checks of the density matrices (docs/design/mp2-gradients.md, "mahoqc-mp2-gradient", and
// docs/design/cc-gradients.md, "mahoqc-cc-gradient"). Nothing here knows a method. Included after
// scf_driver.hpp, gradient_report.hpp, reference_checks.hpp and correlated_run.hpp in the
// application namespace of the program.
#pragma once

namespace app = mahoqc::app;
namespace posthf = mahoqc::posthf;
namespace rdm = mahoqc::rdm;

constexpr const char* dimensionless = "dimensionless";

// `section` with its default for `max_iterations`, which goes to `iterations`, as the echo of the
// input. `density` gets the echo after this key and reads or refuses its member of this name.
template <mahoqc::RealScalar R, class Density>
void gradient_section(const io::Input<R>& input, io::OutputParts& parts, const std::string& section,
                      Index& iterations, const Density& density) {
    const JsonValue* given = input.echo.find(section);
    JsonValue echo = given ? *given : JsonValue::object();
    require_known_keys(echo, {"max_iterations", "density"}, section);
    if (!echo.find("max_iterations"))
        echo.add("max_iterations", JsonValue::integer(iterations));
    const std::string location = io::member_location(section, "max_iterations");
    iterations = read_integer(*echo.find("max_iterations"), location);
    if (iterations < 1)
        throw_invalid_input(location, "Expected at least 1");
    density(echo);
    parts.input = with_member(parts.input, section, echo);
}

// Sets one threshold in the echo.
inline void echo_threshold(io::OutputParts& parts, std::string_view key, const JsonValue& value) {
    const JsonValue numerics = member(parts.input, "numerics");
    const JsonValue thresholds = with_member(member(numerics, "thresholds"), key, value);
    parts.input =
        with_member(parts.input, "numerics", with_member(numerics, "thresholds", thresholds));
}
// Reads a threshold with this default into the echo and returns the one in effect: a larger
// request than the default does not loosen a run.
template <mahoqc::RealScalar R>
R capped_threshold(const io::Input<R>& input, io::OutputParts& parts, std::string_view key,
                   const R& fallback) {
    const R requested = io::read_threshold(input.settings.numerics, key, fallback);
    const JsonValue* given = input.settings.numerics.thresholds.find(key);
    echo_threshold(parts, key, given ? *given : io::scalar_value(fallback));
    return mahoqc::math::min(requested, fallback);
}

template <mahoqc::RealScalar R>
JsonValue correlation_terms(const mahoqc::scf_gradient::CorrelatedGradient<R>& g) {
    auto terms = JsonValue::object();
    terms.add("one_electron", gradient_quantity(g.one_electron));
    terms.add("two_electron_separable", gradient_quantity(g.two_electron_separable));
    terms.add("two_electron_nonseparable", gradient_quantity(g.two_electron_nonseparable));
    terms.add("overlap", gradient_quantity(g.overlap));
    terms.add("truncation", gradient_quantity(g.truncation));
    return terms;
}

template <mahoqc::RealScalar R>
JsonValue response_record(const mahoqc::response_gradient::ResponseSolution<R>& response,
                          Index unknowns) {
    auto record = JsonValue::object();
    record.add("unknowns", JsonValue::integer(unknowns));
    record.add("iterations", JsonValue::integer(response.iterations));
    record.add("residual_checks", JsonValue::integer(response.residual_checks));
    record.add("residual", hartree(response.residual));
    record.add("max_multiplier", io::quantity(response.largest_multiplier, dimensionless));
    record.add("negative_curvature_observed", JsonValue::boolean(response.negative_curvature));
    record.add("near_singular_observed", JsonValue::boolean(response.near_singular));
    // Owner decision of 2026-12-27: no missing warning may be read as a stable solution.
    record.add("stability", JsonValue::string("not_tested"));
    return record;
}

// The rotations of the determinant: RHF one set, UHF both spins, ROHF pairs of its classes.
template <mahoqc::RealScalar R> Index rotations(const posthf::SpinReference<R>& reference) {
    if (reference.method == mahoqc::scf::Method::rohf) {
        const auto& c = reference.common;
        return c.virtuals * c.closed + c.virtuals * c.open + c.open * c.closed;
    }
    Index count = 0;
    for (const auto& spin : reference.spins)
        count += spin.occupied * (spin.coefficients.columns() - spin.occupied);
    return count;
}

inline JsonValue name_or_null(std::string_view name) {
    return name.empty() ? JsonValue() : JsonValue::string(name);
}

// The first five members of a record, which `thresholds` repeats.
template <mahoqc::RealScalar R> JsonValue check_names(const posthf::DensityCheck<R>& check) {
    auto record = JsonValue::object();
    record.add("check", JsonValue::string(check.check));
    record.add("matrix", JsonValue::string(check.matrix));
    record.add("spin", name_or_null(check.spin));
    record.add("removed_spin", name_or_null(check.removed_spin));
    record.add("part", name_or_null(check.part));
    return record;
}

// Appends the records and their limits.
template <mahoqc::RealScalar R>
void add_checks(JsonValue& records, JsonValue& limits,
                const std::vector<posthf::DensityCheck<R>>& checks) {
    for (const auto& check : checks) {
        const bool energy = check.check == "theta_trace" || check.check == "energy_one" ||
                            check.check == "energy_two";
        const JsonValue limit = io::quantity(check.limit, energy ? "hartree" : dimensionless);
        auto record = check_names(check);
        record.add("value", io::quantity(check.value, energy ? "hartree" : dimensionless));
        record.add("limit", limit);
        records.append(std::move(record));
        limits.append(check_names(check)).add("limit", limit);
    }
}

template <mahoqc::RealScalar R>
JsonValue occupation_record(const posthf::Occupations<R>& occupations) {
    const auto list = [](const mahoqc::linalg::Vector<R>& values) {
        return io::inline_array<R>({values.data(), static_cast<std::size_t>(values.size())},
                                   std::array<Index, 1>{values.size()}, dimensionless);
    };
    auto record = JsonValue::object();
    record.add("spin_summed", list(occupations.spin_summed));
    for (std::size_t s = 0; s < occupations.spins.size(); ++s)
        record.add(spin_names[s], list(occupations.spins[s]));
    return record;
}

// `gradient_terms`: the five terms of Hartree-Fock with their sum, and the five of the correlation.
template <mahoqc::RealScalar R>
JsonValue gradient_terms_record(const mahoqc::scf_gradient::CorrelatedGradient<R>& gradient) {
    auto terms = JsonValue::object();
    auto& reference = terms.add("hartree_fock", JsonValue::object());
    add_gradient_terms(reference, gradient.reference);
    reference.add("total", gradient_quantity(gradient.reference.total));
    terms.add("correlation", correlation_terms(gradient));
    return terms;
}

// The coefficients in the output to which the matrices of each spin refer.
inline JsonValue coefficient_frame(bool uhf, Index orbitals) {
    auto frame = JsonValue::object();
    for (const char* spin : spin_names)
        frame.add(spin, JsonValue::string(std::string("coefficients_") + (uhf ? spin : "spatial")));
    frame.add("orbitals", JsonValue::integer(orbitals));
    return frame;
}

inline std::string stability_warning(mahoqc::scf::Method method) {
    using enum mahoqc::scf::Method;
    return std::string("stability of the ") +
           (method == rhf   ? "RHF"
            : method == uhf ? "UHF"
                            : "ROHF") +
           " solution was not tested";
}

// What a run with order one leaves open in the member `density` of its record.
struct DensityParts {
    JsonValue frame;     // null if the output has no coefficients
    JsonValue order_two; // null with order one
    JsonValue checks = JsonValue::array(), limits = JsonValue::array();
    JsonValue side_cars = JsonValue::object();
};

// The member `density`. `species` is null without symmetry.
template <mahoqc::RealScalar R>
JsonValue density_record(DensityParts parts,
                         const std::array<posthf::Occupations<R>, 2>& occupations,
                         JsonValue species) {
    auto density = JsonValue::object();
    density.add("max_order", JsonValue::integer(parts.order_two.is_null() ? 1 : 2));
    density.add("frame", std::move(parts.frame));
    auto& natural = density.add("natural_occupations", JsonValue::object());
    natural.add("unrelaxed", occupation_record(occupations[0]));
    natural.add("relaxed", occupation_record(occupations[1]));
    density.add("species_defect", std::move(species));
    density.add("order_two", std::move(parts.order_two));
    density.add("checks", std::move(parts.checks));
    density.add("side_cars", std::move(parts.side_cars));
    return density;
}
