// The input of mahoqc-cc-gradient beyond that of mahoqc-scf (docs/design/cc-gradients.md,
// "mahoqc-cc-gradient"). Included in the application namespace after cc_gradient_input.hpp and
// density_files.hpp.
#pragma once

template <mahoqc::RealScalar R> struct Request {
    CcGradientRequest<R> gradient;
    DensityRequest density;
};

template <mahoqc::RealScalar R>
Request<R> gradient_controls(const io::Input<R>& input, mahoqc::scf::Method method,
                             io::OutputParts& parts, const mahoqc::system::ElectronCounts& counts) {
    Request<R> request;
    request.gradient = cc_gradient_controls(input, method, parts, counts, "", [&](JsonValue& echo) {
        const JsonValue* density = echo.find("density");
        echo = with_member(echo, "density",
                           read_density(density ? *density : JsonValue::object(),
                                        "cc_gradient.density", request.density));
    });
    request.gradient.run.max_order = request.density.max_order;
    return request;
}
