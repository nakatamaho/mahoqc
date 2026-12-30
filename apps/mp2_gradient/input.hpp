// Included in the application namespace after mp2_gradient_report.hpp, which reads the rest of the
// section `mp2_gradient`, and density_files.hpp (docs/design/mp2-gradients.md, "Input").
#pragma once

template <mahoqc::RealScalar R> struct Request {
    mahoqc::app::Mp2GradientOptions<R> run;
    DensityRequest density;
};

// Reads `mp2_gradient`, then the threshold, and adds the defaults to the echo.
template <mahoqc::RealScalar R>
Request<R> gradient_controls(const io::Input<R>& input, io::OutputParts& parts,
                             const Mp2Options& mp2) {
    Request<R> request;
    request.run.frozen_core = mp2.frozen_core;
    request.run.memory_mib = mp2.memory_mib;
    mp2_gradient_controls(input, parts, request.run, [&](JsonValue& echo) {
        const JsonValue* density = echo.find("density");
        echo = with_member(echo, "density",
                           read_density(density ? *density : JsonValue::object(),
                                        "mp2_gradient.density", request.density));
    });
    request.run.max_order = request.density.max_order;
    return request;
}
