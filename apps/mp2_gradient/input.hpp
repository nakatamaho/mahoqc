// Included in the application namespace after the common SCF driver: the section `mp2_gradient`
// and the threshold `mp2_response` (docs/design/mp2-gradients.md, "Input").
#pragma once

// The names of `mp2_gradient.density.write` in the order in which the files get their final names.
enum class MatrixFile : std::size_t {
    unrelaxed_mo,
    relaxed_mo,
    relaxed_ao,
    energy_weighted_ao,
    two_particle_unrelaxed,
    two_particle_relaxed
};
constexpr std::array<std::string_view, 6> matrix_file_names{
    "unrelaxed_mo",           "relaxed_mo",          "relaxed_ao", "energy_weighted_ao",
    "two_particle_unrelaxed", "two_particle_relaxed"};
constexpr bool needs_order_two(std::size_t file) {
    return file >= static_cast<std::size_t>(MatrixFile::two_particle_unrelaxed);
}

template <mahoqc::RealScalar R> struct Request {
    mahoqc::app::Mp2GradientOptions<R> run;
    std::array<bool, matrix_file_names.size()> files{};
    bool writes(MatrixFile file) const { return files[static_cast<std::size_t>(file)]; }
};

// `mp2_gradient.density` with its defaults, for the echo.
template <mahoqc::RealScalar R> JsonValue read_density(JsonValue echo, Request<R>& request) {
    require_kind(echo, JsonKind::object, "mp2_gradient.density");
    require_known_keys(echo, {"max_order", "write"}, "mp2_gradient.density");
    if (!echo.find("max_order"))
        echo.add("max_order", JsonValue::integer(1));
    request.run.max_order = read_integer(*echo.find("max_order"), "mp2_gradient.density.max_order");
    if (request.run.max_order != 1 && request.run.max_order != 2)
        throw_invalid_input("mp2_gradient.density.max_order", "Expected 1 or 2");
    if (!echo.find("write"))
        echo.add("write", JsonValue::array());
    const JsonValue& write = *echo.find("write");
    require_kind(write, JsonKind::array, "mp2_gradient.density.write");
    for (std::size_t i = 0; i < write.elements().size(); ++i) {
        const std::string location = io::element_location("mp2_gradient.density.write", i);
        const std::string& name = read_string(write.elements()[i], location);
        const auto at = std::find(matrix_file_names.begin(), matrix_file_names.end(), name);
        if (at == matrix_file_names.end())
            throw_invalid_input(location, "Unknown name of a density file");
        const std::size_t file = static_cast<std::size_t>(at - matrix_file_names.begin());
        if (request.files[file])
            throw_invalid_input(location, "Repeated name of a density file");
        if (needs_order_two(file) && request.run.max_order != 2)
            throw_invalid_input(location, "A matrix of order two needs max_order 2");
        request.files[file] = true;
    }
    return echo;
}

// Reads `mp2_gradient`, then the threshold, and adds the defaults to the echo.
template <mahoqc::RealScalar R>
Request<R> gradient_controls(const io::Input<R>& input, io::OutputParts& parts,
                             const Mp2Options& mp2) {
    Request<R> request;
    request.run.frozen_core = mp2.frozen_core;
    request.run.memory_mib = mp2.memory_mib;
    const JsonValue* section = input.echo.find("mp2_gradient");
    JsonValue echo = section ? *section : JsonValue::object();
    require_known_keys(echo, {"max_iterations", "density"}, "mp2_gradient");
    if (!echo.find("max_iterations"))
        echo.add("max_iterations", JsonValue::integer(request.run.response_iterations));
    request.run.response_iterations =
        read_integer(*echo.find("max_iterations"), "mp2_gradient.max_iterations");
    if (request.run.response_iterations < 1)
        throw_invalid_input("mp2_gradient.max_iterations", "Expected at least 1");
    const JsonValue* density = echo.find("density");
    echo = with_member(echo, "density",
                       read_density(density ? *density : JsonValue::object(), request));
    parts.input = with_member(parts.input, "mp2_gradient", echo);

    // The response takes the smaller one of this and the default.
    const R fallback = request.run.response_threshold;
    request.run.response_threshold =
        io::read_threshold(input.settings.numerics, "mp2_response", fallback);
    const JsonValue* given = input.settings.numerics.thresholds.find("mp2_response");
    const JsonValue numerics = member(parts.input, "numerics");
    const JsonValue thresholds = with_member(member(numerics, "thresholds"), "mp2_response",
                                             given ? *given : io::scalar_value(fallback));
    parts.input =
        with_member(parts.input, "numerics", with_member(numerics, "thresholds", thresholds));
    return request;
}
