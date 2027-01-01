#include "mahoqc/gausslet/cascade.hpp"
#include "mahoqc/gausslet/gram.hpp"
#if defined(MAHOQC_ENABLE_MPFR)
#include "../src/certificate.hpp"
#endif

#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace mahoqc;
using namespace mahoqc::gausslet;

std::string word() {
    std::string text;
    if (!(std::cin >> text))
        throw std::runtime_error("Missing probe input");
    return text;
}

Index count() { return std::stol(word()); }

std::vector<Dyadic> dyadics(Index n) {
    std::vector<Dyadic> result;
    for (; n > 0; --n)
        result.push_back(parse_dyadic(word()));
    return result;
}

template <RealScalar Real> void line(std::string_view label, const std::vector<Real>& values) {
    std::cout << label;
    for (const Real& value : values)
        std::cout << ' ' << text(exact_dyadic(value));
    std::cout << '\n';
}

WidthRatio width() {
    const int numerator = static_cast<int>(count());
    return {numerator, static_cast<int>(count())};
}

// One rounding at the destination; the checker owns the expected values.
template <RealScalar Real> void transfer() {
    for (Index n = count(); n > 0; --n) {
        const Dyadic x = parse_dyadic(word());
        try {
            const Stored<Real> y = store<Real>(x);
            line("stored", std::vector<Real>{y.value, y.error});
        } catch (const Error& e) {
            std::cout << "error " << to_string(e.kind()) << '\n';
        }
    }
}

template <RealScalar Real> void gram() {
    const WidthRatio ratio = width();
    const int stages = static_cast<int>(count());
    const Index first = count(), halo = count();
    const std::vector<Dyadic> limits = dyadics(2); // destination budget, preparation bound
    FineTable table;
    table.width = width();
    table.precision = count();
    table.cutoff = count();
    table.lower = dyadics(count());
    table.upper = dyadics(count());
    table.omitted = parse_dyadic(word());
    table.tail = parse_dyadic(word());
    const Amplitudes<Real> line_in =
        receive<Real>(first, dyadics(1 - 2 * first), stages, ratio, limits[1]);
    line("taps", line_in.taps.values);
    line("storage", line_in.storage);
    line("preparation", std::vector<Real>{line_in.preparation});
    const auto fine = receive_fine<Real>(table, ratio);
    line("fine", fine.values);
    line("fine-radius", fine.radii);
    line("fine-tail", std::vector<Real>{fine.tail});
    const auto row = gram_row<Real>(line_in, fine, store<Real>(limits[0]).value, halo);
    line("values", row.values);
    line("radii", row.radii);
    line("bounds", std::vector<Real>{row.arithmetic, row.omitted, row.transfer, row.defect});
    const Index last = Index(row.values.size()) - 1;
    for (const auto& [j, l] : {std::pair<Index, Index>{0, 0}, {-3, -2}, {5, 3}, {1, last + 2}}) {
        const Stored<Real> x = overlap(row, j, l);
        line("overlap", std::vector<Real>{x.value, x.error});
    }
}

#if defined(MAHOQC_ENABLE_MPFR)
template <RealScalar Real> void produce() {
    Request request;
    request.bits = static_cast<int>(count());
    request.order = static_cast<int>(count());
    request.radius_cap = count();
    request.sample_cap = count();
    LineSpec spec;
    spec.width = width();
    for (Index r = count(); r > 0; --r) {
        Stage stage;
        stage.family = static_cast<FilterClass>(count());
        stage.exponent = static_cast<int>(count());
        stage.center = dyadics(count());
        spec.stages.push_back(std::move(stage));
    }
    const Preparation<Real> x = prepare(spec, request);
    std::cout << "counts " << x.samples << ' ' << x.cosines << ' ' << x.products << ' '
              << x.exponentials << '\n';
    if (x.retry_bits > 0) {
        std::cout << "retry " << x.retry_bits << ' ' << x.reason << '\n';
        return;
    }
    line("root", x.root.values);
    line("taps", x.line.taps.values);
    line("storage", x.line.storage);
    line("error", std::vector<Real>{x.line.preparation, x.mass});
    for (const auto& mask : x.masks) {
        line("mask", mask.taps);
        line("mask-radius", std::vector<Real>{mask.radius});
    }
    for (const auto& s : x.shares) {
        line("share", std::vector<Real>{s.root, s.masks, s.convolutions, s.residual, s.root_error,
                                        s.total_error});
        line("mask-stages", s.mask_stages);
        line("convolution-stages", s.convolution_stages);
    }
}

// The table for one destination, from exact integers in this guarded process.
void enclosures() {
    const WidthRatio ratio = width();
    const FineTable table = fine_table(ratio, static_cast<int>(count()));
    std::cout << "table " << table.width.numerator << ' ' << table.width.denominator << ' '
              << table.precision << ' ' << table.cutoff << '\n';
    for (const auto* ends : {&table.lower, &table.upper}) {
        std::cout << (ends == &table.lower ? "lower" : "upper");
        for (const Dyadic& x : *ends)
            std::cout << ' ' << text(x);
        std::cout << '\n';
    }
    std::cout << "tail " << text(table.omitted) << ' ' << text(table.tail) << '\n';
}

// The certificate of a supplied candidate, including inadequate ones.
template <RealScalar Real> void certificate() {
    const WidthRatio ratio = width();
    const int order = static_cast<int>(count());
    const Real cutoff = store<Real>(parse_dyadic(word())).value;
    std::vector<Real> q;
    for (const Dyadic& x : dyadics(count()))
        q.push_back(store<Real>(x).value);
    const auto fine = mahoqc::gausslet::detail::fine_gram<Real>(ratio, order, cutoff);
    const auto result = mahoqc::gausslet::detail::certify(q, fine, order);
    std::vector<Real> norm, tail, cost;
    for (std::size_t m = 0; m <= std::size_t(order); ++m) {
        norm.push_back(result.norm[m].v);
        tail.push_back(fine.tail[m].v);
        cost.push_back(result.cost[m].v);
    }
    line("fine", fine.values);
    line("tail", tail);
    line("norm", norm);
    line("cost", cost);
    line("residual", result.residual);
    line("mass", std::vector<Real>{result.mass});
    line("correction", std::vector<Real>{mahoqc::gausslet::detail::correction(
                           result.norm.back(), result.residual.back())});
}
#endif

template <RealScalar Real> void run(std::string_view mode) {
    if (mode == "transfer")
        transfer<Real>();
    else if (mode == "gram")
        gram<Real>();
    else
        throw std::runtime_error("Unknown probe mode");
}
} // namespace

// A library error is reported on standard output with exit status 3.
int main(int argc, char** argv) try {
    if (argc != 3)
        return 2;
    std::ios::sync_with_stdio(false);
    const int bits = std::stoi(argv[1]);
    const std::string_view mode = argv[2];
    establish_numerical_context({bits >= 256 ? bits : 256});
#if defined(MAHOQC_ENABLE_MPFR)
    if (mode == "prepare")
        produce<MultiPrecision>();
    else if (mode == "fine")
        enclosures();
    else if (mode == "certify")
        certificate<MultiPrecision>();
    else if (bits >= 256)
        run<MultiPrecision>(mode);
    else
#endif
#if defined(MAHOQC_ENABLE_BINARY128)
        if (bits == 113)
        run<Binary128>(mode);
    else
#endif
        if (bits == 24)
        run<Binary32>(mode);
    else if (bits == 53)
        run<Binary64>(mode);
    else
        return 2;
    return std::cout.flush() ? 0 : 1;
} catch (const Error& e) {
    std::cout << "error " << to_string(e.kind()) << ' ' << e.what() << '\n';
    return 3;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
