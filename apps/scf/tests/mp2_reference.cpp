// M6 library test using the existing M3/M4 calculation context. Stop before publication.
#include "mahoqc/core/decimal.hpp"
#include "mahoqc/posthf/mp2.hpp"
#include <string_view>
namespace {
constexpr std::string_view program_name = "mahoqc-scf";
constexpr std::array<std::string_view, 1> restart_programs{"mahoqc-scf"};
constexpr std::string_view restart_source_description = "mahoqc-scf";
} // namespace
#include "../../common/scf_driver.hpp"

namespace {
using namespace mahoqc;
using namespace mahoqc::posthf;
struct Done {};
void require(bool ok, const char* reason) {
    if (!ok)
        throw std::runtime_error(reason);
}

template <RealScalar R> void direct(const ScfContext<R>& ctx, const Mp2Result<R>& result) {
    // MP2-EQ-002,003: literal four-AO sum on the very same rounded arrays.
    // Use all ordered same-spin permutations with weight 1/4. No block labels.
    const auto& s = ctx.result;
    const auto& u = s.unrestricted;
    const Index k = s.coefficients.rows(), n = s.coefficients.columns();
    const auto& beta = u ? u->coefficients_beta : s.coefficients;
    const auto& eb = u ? u->orbital_energies_beta : s.orbital_energies;
    for (int sector : {0, 1, 2}) {
        const auto& x = sector == 1 ? beta : s.coefficients;
        const auto& y = sector == 0 ? s.coefficients : beta;
        const auto& ex = sector == 1 ? eb : s.orbital_energies;
        const auto& ey = sector == 0 ? s.orbital_energies : eb;
        const Index nx = sector == 1 ? s.n_beta : s.n_alpha,
                    ny = sector == 0 ? s.n_alpha : s.n_beta;
        auto integral = [&](Index i, Index a, Index j, Index b) {
            R value = 0;
            std::size_t t = 0;
            for (Index l = 0; l < k; ++l)
                for (Index r = 0; r < k; ++r)
                    for (Index q = 0; q < k; ++q)
                        for (Index p = 0; p < k; ++p) {
                            const R& eri = ctx.problem.eri[t++];
                            if (eri != 0)
                                value += eri * x(p, i) * x(q, a) * y(r, j) * y(l, b);
                        }
            return value;
        };
        R energy = 0;
        for (Index i = 0; i < nx; ++i)
            for (Index j = 0; j < ny; ++j)
                for (Index a = nx; a < n; ++a)
                    for (Index b = ny; b < n; ++b) {
                        if (sector != 2 && (i == j || a == b))
                            continue;
                        R xval = integral(i, a, j, b);
                        if (sector != 2)
                            xval -= integral(i, b, j, a);
                        energy += xval * xval / (ex(i) + ey(j) - ex(a) - ey(b));
                    }
        if (sector != 2)
            energy /= R(4);
        const R& library = sector == 0   ? result.alpha_alpha
                           : sector == 1 ? result.beta_beta
                                         : result.opposite_spin;
        std::cout << "sector " << sector << " direct=" << format_decimal(energy)
                  << " library=" << format_decimal(library) << '\n';
        // Diagnostic agreement scale for K<=10, a length-K^4 sum of
        // molecular terms; not a certified bound for arbitrary molecules.
        require(math::abs(R(energy - library)) <= R(10000) * scalar_traits<R>::epsilon(),
                "direct AO");
    }
}

template <RealScalar R> void loose_water(const ScfContext<R>& ctx) {
    const auto& s = ctx.result;
    auto half = s.density.clone();
    const auto& c = s.coefficients;
    const Index k = c.rows(), n = c.columns();
    for (Index i = 0; i < k; ++i)
        for (Index j = 0; j < k; ++j)
            half(i, j) /= R(2);
    const auto f = scf::spin_fock<R>(ctx.problem, scf::Method::rhf, half, half, true);
    R sum = 0;
    for (Index i = 0; i < n; ++i)
        for (Index j = 0; j < n; ++j) {
            R x = 0;
            for (Index p = 0; p < k; ++p)
                for (Index q = 0; q < k; ++q)
                    x += c(p, i) * f.alpha(p, q) * c(q, j);
            if (i == j)
                x -= s.orbital_energies(i);
            sum += x * x;
        }
    const R gap = s.orbital_energies(s.n_alpha) - s.orbital_energies(s.n_alpha - 1);
    std::cout << "loose water r=" << format_decimal(math::sqrt(sum))
              << " gap=" << format_decimal(gap) << '\n';
    require(R(4) * math::sqrt(sum) < gap, "loose gap");
}

struct Probe {
    std::string mode;
    template <RealScalar R>
    std::function<void(JsonValue&)> operator()(const ScfContext<R>& ctx) const {
        const auto& s = ctx.result;
        const auto& sp = ctx.spatial;
        const Mp2Reference<R> ref{ctx.problem, s, ctx.options, sp.enabled ? &sp.adapted : nullptr,
                                  sp.enabled ? &sp.catalogue : nullptr};
        if (mode == "loose") {
            loose_water(ctx);
            try {
                mp2(ref);
            } catch (const Error& e) {
                require(e.kind() == ErrorKind::numerical_failure &&
                            std::string_view(e.what()).find("achieved") != std::string_view::npos,
                        e.what());
                std::cout << e.what() << '\n';
                throw Done{};
            }
            throw std::runtime_error("accepted loose water");
        }
        if (mode == "subgroup")
            require(sp.selection == "requested", "requested group");
        if (mode == "descent")
            require(sp.selection == "partial_aufbau", "descent");
        if (mode == "oxygen")
            require(sp.working.name == "Dinfh" && s.n_alpha == 9 && s.n_beta == 7, "oxygen branch");
        if (mode == "oxygen") {
            // The first occupied pi multiplet of the fixed triplet is
            // below the smaller spin population in energy order.
            bool tested = false;
            for (Index cut = 1; cut <= s.n_beta; ++cut) {
                if (!s.labels[0][static_cast<std::size_t>(cut)].row)
                    continue;
                try {
                    mp2(ref, {cut});
                } catch (const Error& e) {
                    require(e.kind() == ErrorKind::invalid_input &&
                                e.location() == "mp2.frozen_core" &&
                                std::string_view(e.what()).find("splits") != std::string_view::npos,
                            e.what());
                    tested = true;
                }
                break;
            }
            require(tested, "oxygen split cut");
        }
        const auto r = mp2(ref);
        const auto& eig = s.overlap_eigenvalues;
        std::cout << mode << " bits=" << scalar_traits<R>::precision()
                  << " group=" << sp.working.name << " rank=" << s.coefficients.columns()
                  << " HF=" << format_decimal(s.total) << " gap=" << format_decimal(*r.alpha.gap)
                  << " defect=" << format_decimal(r.canonical_defect)
                  << " condition=" << format_decimal(R(eig(eig.size() - 1) / eig(0)))
                  << " residual=" << format_decimal(s.history.back().max_residual)
                  << " blocks=" << r.transformed << '/' << r.candidates << '\n';
        direct(ctx, r);
        if (mode == "water" || mode == "tight") {
            const auto core = mp2(ref, {1});
            require(core.alpha.frozen == std::vector<Index>{0} &&
                        core.beta.frozen == core.alpha.frozen && core.correlation != r.correlation,
                    "water core");
            // An independent M3 run in exactly the same projected geometry.
            auto options = ctx.options;
            options.prepare = {};
            auto off = scf::solve(ctx.problem, options);
            const auto dense = mp2(Mp2Reference<R>{ctx.problem, off, options}, {1});
            const auto& c = s.coefficients;
            require(off.coefficients.columns() == c.columns(), "off rank");
            // Branch comparison, not a fixed-input roundoff bound: allow
            // the M4 margin on the requested stationarity scale.
            const R tol = R(32) * options.orbital_gradient;
            if (mode == "water") {
                scf::ScfGuess<R> guess{linalg::Matrix<R>(c.rows(), s.n_alpha)};
                for (Index i = 0; i < c.rows(); ++i)
                    for (Index j = 0; j < s.n_alpha; ++j)
                        guess.occupied(i, j) = c(i, j);
                options.energy_change = options.orbital_gradient = R(1) / R(10);
                auto adequate = scf::solve(ctx.problem, options, guess);
                const auto loose = mp2(Mp2Reference<R>{ctx.problem, adequate, options});
                require(math::abs(R(loose.total - r.total)) < tol, "adequate loose request");
            }
            for (Index i = 0; i < c.rows(); ++i)
                for (Index j = 0; j < c.rows(); ++j) {
                    require(math::abs(R(s.density(i, j) - off.density(i, j))) < tol,
                            "occupied branch");
                    require(math::abs(R(c(i, 0) * c(j, 0) -
                                        off.coefficients(i, 0) * off.coefficients(j, 0))) < tol,
                            "core branch");
                }
            require(math::abs(R(s.total - off.total)) < tol &&
                        math::abs(R(core.alpha_alpha - dense.alpha_alpha)) < tol &&
                        math::abs(R(core.opposite_spin - dense.opposite_spin)) < tol &&
                        math::abs(R(core.total - dense.total)) < tol,
                    "on/off water");
        }
        throw Done{};
    }
};

template <RealScalar R> void test(std::string path, const std::string& mode) {
    auto doc = io::load_input_document(path);
    auto controls = member(doc.json, "numerics");
    controls = with_member(
        controls, "scalar_type",
        JsonValue::string(scalar_traits<R>::precision() == 113 ? "binary128" : "binary64"));
    if (mode == "loose" || mode == "tight") {
        const auto value = JsonValue::number(mode == "loose" ? "0.1" : "1e-13");
        auto thresholds = JsonValue::object();
        thresholds.add("energy_change", value);
        thresholds.add("orbital_gradient", value);
        controls = with_member(controls, "thresholds", thresholds);
    }
    doc.json = with_member(doc.json, "numerics", controls);
    if (mode == "descent" || mode == "subgroup" || mode == "off") {
        auto spatial = JsonValue::object();
        spatial.add("enabled", JsonValue::boolean(mode != "off"));
        if (mode == "subgroup")
            spatial.add("subgroup", JsonValue::string("C1"));
        doc.json = with_member(doc.json, "symmetry", spatial);
    }
    io::OutputParts parts;
    basis::DataUse use;
    std::string detected;
    try {
        calculate<R>(doc, parts, use, detected, Probe{mode});
    } catch (const Done&) {
        require(!data_directory_record(use).is_null() &&
                    data_files_record(use).elements().size() == 1,
                "expected one recorded STO-3G data file");
        return;
    }
    throw std::runtime_error("missing probe");
}
} // namespace
int main(int argc, char** argv) {
    try {
        set_threads(1);
        mahoqc::establish_numerical_context({});
        const std::string root = argv[1];
        const std::string water = root + "/M000004/sym-rhf-water/input.json",
                          oxygen = root + "/M000004/sym-uhf-o2/input.json",
                          oh = root + "/M000003/scf-uhf-oh-sto3g/input.json";
#if defined(MAHOQC_ENABLE_BINARY128)
        if (argc > 2) {
            test<mahoqc::Binary128>(oxygen, "oxygen");
            return 0;
        }
#endif
        (void)argc;
        for (const char* mode : {"water", "loose", "tight", "subgroup"})
            test<mahoqc::Binary64>(water, mode);
        test<mahoqc::Binary64>(oxygen, "oxygen");
        test<mahoqc::Binary64>(oh, "descent");
        test<mahoqc::Binary64>(oh, "off");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
