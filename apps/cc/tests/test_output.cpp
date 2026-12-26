// Compares results.cc and its thresholds in an output of mahoqc-cc with a calculation by
// the library from the echoed input: every leaf, and no other leaf. The expected values
// come from the results of the library calls, not from the encoder of the program; the
// norms and the largest amplitudes from loops over the arrays. The library calls are
// those of the program on the same machine, so that every number must have the same JSON
// type and the same text. Only singles_norm, doubles_norm and t1_diagnostic, which the
// loops sum in another way, are compared within 64 units. The names of all top-level
// thresholds are compared too. The input must not have set a threshold of cc: the echo does
// not tell a given number from a default. See docs/verification/cc.md, "Part F".
//
// Usage: test_cc_output OUTPUT.json DATA_DIRECTORY
#include "../../../modules/cc/tests/molecule.hpp"

#include "mahoqc/cc/diagnostics.hpp"
#include "mahoqc/cc/triples.hpp"
#include "mahoqc/io/json.hpp"
#include "mahoqc/io/values.hpp"

#include <algorithm>
#include <concepts>
#include <iostream>
#include <map>

namespace {
using namespace mahoqc;
using namespace mahoqc::cc::test;
using cc::Spin;
using io::JsonKind;
using io::JsonValue;

const JsonValue& at(const JsonValue& value, std::string_view key) {
    const JsonValue* found = value.find(key);
    check(found != nullptr, "missing member " + std::string(key));
    return *found;
}
std::string words(const JsonValue& value, std::string_view key) {
    return at(value, key).string_value();
}
std::string decimal(const JsonValue& value) {
    return value.kind() == JsonKind::string ? value.string_value() : value.number_text();
}

// A number and a string of the same characters differ, and so do null and "null".
struct Leaf {
    JsonKind kind;
    std::string text;
    bool operator==(const Leaf&) const = default;
};
std::string shown(const Leaf& leaf) {
    return leaf.text + " (" + std::string(io::describe(leaf.kind)) + ')';
}
Leaf leaf_of(const JsonValue& value) {
    switch (value.kind()) {
    case JsonKind::string:
        return {value.kind(), value.string_value()};
    case JsonKind::number:
        return {value.kind(), value.number_text()};
    case JsonKind::boolean:
        return {value.kind(), value.boolean_value() ? "true" : "false"};
    default:
        return {value.kind(), ""};
    }
}

// An empty object is a leaf; an array has one with its number of elements.
using Leaves = std::map<std::string, Leaf>;
void flatten(const JsonValue& value, const std::string& path, Leaves& out) {
    switch (value.kind()) {
    case JsonKind::object:
        if (value.members().empty()) {
            out[path] = leaf_of(value);
        }
        for (const auto& [key, item] : value.members()) {
            flatten(item, path.empty() ? key : path + '.' + key, out);
        }
        return;
    case JsonKind::array: {
        out[path + "[]"] = {JsonKind::array, std::to_string(value.elements().size())};
        std::size_t i = 0;
        for (const JsonValue& item : value.elements()) {
            flatten(item, path + '[' + std::to_string(i++) + ']', out);
        }
        return;
    }
    default:
        out[path] = leaf_of(value);
    }
}

template <RealScalar R> struct Expected {
    Leaves leaves;
    // Real numbers are JSON numbers in the narrow types and strings in the wide ones.
    static constexpr JsonKind real = std::same_as<R, Binary32> || std::same_as<R, Binary64>
                                         ? JsonKind::number
                                         : JsonKind::string;
    void leaf(const std::string& path, JsonKind kind, const std::string& text) {
        check(leaves.emplace(path, Leaf{kind, text}).second, "twice: " + path);
    }
    void text(const std::string& path, const std::string& value) {
        leaf(path, JsonKind::string, value);
    }
    void null(const std::string& path) { leaf(path, JsonKind::null, ""); }
    void count(const std::string& path, Index value) {
        leaf(path, JsonKind::number, std::to_string(value));
    }
    void array(const std::string& path, Index size) {
        leaf(path + "[]", JsonKind::array, std::to_string(size));
    }
    void plain(const std::string& path, const R& value) {
        leaf(path, real, decimal(io::scalar_value(value)));
    }
    void energy(const std::string& path, const std::optional<R>& value) {
        if (!value) {
            null(path);
            return;
        }
        plain(path + ".value", *value);
        text(path + ".unit", "hartree");
    }
};

// One amplitude in the original numbers of its spins.
template <RealScalar R> struct Entry {
    std::vector<Spin> spins;
    std::vector<Index> occupied, virtuals;
    R value;
};

template <RealScalar R> struct Loops {
    std::vector<Entry<R>> singles, doubles; // the unique ones, in the order of the solver
    R singles_square{0}, doubles_square{0}; // over all unique spin-orbital amplitudes
};

template <RealScalar R>
Loops<R> loops(const cc::Amplitudes<R>& t, const cc::ScfReference<R>& reference) {
    using enum Spin;
    Loops<R> out;
    const bool closed = t.closed_shell();
    const auto number = [&](Spin s, Index p) {
        return reference.orbitals[s == alpha ? 0 : 1].active.at(static_cast<std::size_t>(p));
    };
    for (const Spin s : {alpha, beta}) {
        const auto [o, v] = t.counts(s);
        for (Index i = 0; i < o; ++i) {
            for (Index a = 0; a < v; ++a) {
                const R x = t.singles(s)(a, i);
                out.singles_square += x * x;
                if (!closed || s == alpha) {
                    out.singles.push_back({{s}, {number(s, i)}, {number(s, o + a)}, x});
                }
            }
        }
    }
    const auto element = [&](Spin s, Spin u, Index a, Index b, Index i, Index j) -> R {
        if (closed && s == u) { // of the alpha-beta block
            const auto& d = t.doubles(alpha, beta);
            return d(a, b, i, j) - d(b, a, i, j);
        }
        return t.doubles(s, u)(a, b, i, j);
    };
    for (const auto& [s, u] :
         {std::pair{alpha, alpha}, std::pair{beta, beta}, std::pair{alpha, beta}}) {
        const auto [os, vs] = t.counts(s);
        const auto [ou, vu] = t.counts(u);
        for (Index j = 0; j < ou; ++j) {
            for (Index i = 0; i < (s == u ? j : os); ++i) {
                for (Index b = 0; b < vu; ++b) {
                    for (Index a = 0; a < (s == u ? b : vs); ++a) {
                        const R x = element(s, u, a, b, i, j);
                        out.doubles_square += x * x;
                        if (!closed) {
                            out.doubles.push_back({{s, u},
                                                   {number(s, i), number(u, j)},
                                                   {number(s, os + a), number(u, ou + b)},
                                                   x});
                        }
                    }
                }
            }
        }
    }
    if (closed) {
        const auto [o, v] = t.counts(alpha);
        for (Index p = 0; p < o * v; ++p) {
            for (Index q = 0; q <= p; ++q) {
                const Index i = p / v, a = p % v, j = q / v, b = q % v;
                out.doubles.push_back({{alpha, beta},
                                       {number(alpha, i), number(alpha, j)},
                                       {number(alpha, o + a), number(alpha, o + b)},
                                       t.doubles(alpha, beta)(a, b, i, j)});
            }
        }
    }
    for (auto* list : {&out.singles, &out.doubles}) {
        std::erase_if(*list, [](const Entry<R>& e) { return e.value == R(0); });
        std::ranges::stable_sort(*list, [](const Entry<R>& x, const Entry<R>& y) {
            return math::abs(x.value) > math::abs(y.value);
        });
        list->resize(std::min<std::size_t>(list->size(), 5), Entry<R>{{}, {}, {}, R(0)});
    }
    return out;
}

template <RealScalar R> void compare(const JsonValue& output, const char* data) {
    const JsonValue& input = at(output, "input");
    const JsonValue& controls = at(input, "cc");
    const JsonValue& found = at(at(output, "results"), "cc");
    const JsonValue& scf_results = at(output, "results");
    const auto integer = [](const JsonValue& o, std::string_view key) -> Index {
        return io::read_integer(at(o, key), std::string(key));
    };

    Recipe recipe;
    recipe.charge = static_cast<int>(integer(at(input, "system"), "charge"));
    recipe.n_alpha = integer(at(scf_results, "electron_counts"), "n_alpha");
    recipe.n_beta = integer(at(scf_results, "electron_counts"), "n_beta");
    const JsonValue& geometry = at(at(input, "system"), "geometry");
    check(words(geometry, "unit") == "bohr", "the test needs bohr");
    for (const JsonValue& atom : at(geometry, "atoms").elements()) {
        const auto& x = at(atom, "position").elements();
        recipe.atoms.push_back(
            {words(atom, "element"), {decimal(x[0]), decimal(x[1]), decimal(x[2])}});
    }
    const JsonValue& basis_input = at(input, "basis");
    basis::DataLocation library;
    library.environment_value = std::string(data);
    const bool named = basis_input.find("name") != nullptr;
    if (!named) {
        check(words(basis_input, "functions") == "cartesian", "the test needs Cartesian shells");
        for (const JsonValue& shell : at(basis_input, "shells").elements()) {
            const auto list = [&](std::string_view key) {
                std::vector<std::string> out;
                for (const JsonValue& x : at(shell, key).elements()) {
                    out.push_back(decimal(x));
                }
                return out;
            };
            recipe.contracted.push_back({integer(shell, "atom"),
                                         static_cast<int>(integer(shell, "angular_momentum")),
                                         list("exponents"), list("coefficients"), "basis"});
        }
    }
    const std::string name = words(at(input, "method"), "name");
    const scf::Method method = name == "rhf"   ? scf::Method::rhf
                               : name == "uhf" ? scf::Method::uhf
                                               : scf::Method::rohf;
    const bool closed = words(controls, "formulation") == "closed_shell";
    const bool corrected = words(controls, "model") == "ccsd(t)";
    const bool symmetric = at(at(input, "symmetry"), "enabled").boolean_value();
    const Molecular<R> m(
        recipe, Setup{method, integer(controls, "frozen_core"), symmetric,
                      closed ? cc::Formulation::closed_shell : cc::Formulation::spin_orbital,
                      named ? &library : nullptr, named ? words(basis_input, "name") : ""});
    cc::SolverOptions<R> options;
    options.residual = cc::default_residual<R>(m.result.coefficients.columns());
    options.max_iterations = integer(controls, "max_iterations");
    options.diis_size = integer(controls, "diis_size");
    options.memory_limit = integer(controls, "memory_mib") * 1048576;
    const auto run = [&] {
        if (corrected) {
            return cc::solve_with_triples<R>(m.reference, m.group(), m.backend, options);
        }
        auto ccsd = cc::solve<R>(m.space(), m.backend, options);
        auto forbidden = cc::check_forbidden<R>(ccsd.amplitudes, m.reference, m.group());
        return cc::CorrectedSolution<R>{std::move(ccsd), std::move(forbidden), {}, {}};
    }();
    const auto& [ccsd, forbidden, triples, need] = run;
    const auto& checks = m.reference.checks;

    Expected<R> e;
    e.text("model", corrected ? "ccsd(t)" : "ccsd");
    e.text("formulation", closed ? "closed_shell" : "spin_orbital");
    e.energy("reference_energy", m.result.total);
    e.energy("ccsd.singles", ccsd.energy.singles);
    e.energy("ccsd.same_spin", ccsd.energy.same_spin);
    e.energy("ccsd.opposite_spin", ccsd.energy.opposite_spin);
    e.energy("ccsd.correlation",
             R(ccsd.energy.singles + ccsd.energy.same_spin + ccsd.energy.opposite_spin));
    e.energy("ccsd.total", ccsd.total_energy);
    if (corrected) {
        e.energy("triples.correction", triples.correction);
        e.energy("triples.connected", triples.connected);
        e.energy("triples.singles", triples.singles);
        e.energy("triples.fock", triples.fock);
        e.energy("triples.total", triples.total_energy);
    } else {
        e.null("triples");
    }
    const auto& rows = ccsd.history;
    e.count("solver.iterations", std::ssize(rows));
    e.energy("solver.residual", rows.empty() ? std::optional<R>{} : rows.back().residual);
    e.energy("solver.energy_change", rows.empty() ? std::optional<R>{} : rows.back().energy_change);
    e.array("solver.history", std::ssize(rows));
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const std::string row = "solver.history[" + std::to_string(i) + "].";
        e.count(row + "iteration", static_cast<Index>(i) + 1);
        e.energy(row + "correlation_energy", rows[i].correlation_energy);
        e.energy(row + "energy_change",
                 i == 0 ? std::optional<R>{}
                        : R(rows[i].correlation_energy - rows[i - 1].correlation_energy));
        e.energy(row + "residual", rows[i].residual);
        e.count(row + "diis_pairs", rows[i].diis_pairs);
    }

    const Loops<R> sums = loops(ccsd.amplitudes, m.reference);
    const JsonValue& amplitudes = at(found, "amplitudes");
    const auto close = [&](std::string_view key, const R& expected) {
        const R value = parse_decimal<R>(decimal(at(amplitudes, key)));
        const R unit = scalar_traits<R>::epsilon() * math::max(expected, R(1));
        check(math::abs(R(value - expected)) <= R(64) * unit, std::string(key) + " by loops");
        e.leaf("amplitudes." + std::string(key), e.real, decimal(at(amplitudes, key)));
    };
    close("singles_norm", math::sqrt(sums.singles_square));
    close("doubles_norm", math::sqrt(sums.doubles_square));
    const Index correlated = m.space().spin(Spin::alpha).counts().occupied +
                             m.space().spin(Spin::beta).counts().occupied;
    if (method == scf::Method::rhf && correlated > 0) {
        close("t1_diagnostic",
              math::sqrt(R(sums.singles_square / math::from_integer<R>(2 * correlated))));
    } else {
        e.null("amplitudes.t1_diagnostic");
    }
    const auto spin = [](Spin s) { return s == Spin::alpha ? "alpha" : "beta"; };
    e.array("amplitudes.largest_singles", std::ssize(sums.singles));
    for (std::size_t i = 0; i < sums.singles.size(); ++i) {
        const std::string path = "amplitudes.largest_singles[" + std::to_string(i) + "].";
        const auto& x = sums.singles[i];
        e.text(path + "spin", spin(x.spins[0]));
        e.count(path + "occupied", x.occupied[0]);
        e.count(path + "virtual", x.virtuals[0]);
        e.plain(path + "value", x.value);
    }
    e.array("amplitudes.largest_doubles", std::ssize(sums.doubles));
    for (std::size_t i = 0; i < sums.doubles.size(); ++i) {
        const std::string path = "amplitudes.largest_doubles[" + std::to_string(i) + "].";
        const auto& x = sums.doubles[i];
        for (const char* key : {"spins", "occupied", "virtual"}) {
            e.array(path + key, 2);
        }
        for (std::size_t k = 0; k < 2; ++k) {
            const std::string place = '[' + std::to_string(k) + ']';
            e.text(path + "spins" + place, spin(x.spins[k]));
            e.count(path + "occupied" + place, x.occupied[k]);
            e.count(path + "virtual" + place, x.virtuals[k]);
        }
        e.plain(path + "value", x.value);
    }

    const std::array<Index, 2> electrons{recipe.n_alpha, recipe.n_beta};
    const bool open = method == scf::Method::rohf;
    for (std::size_t s = 0; s < 2; ++s) {
        const std::string which = s == 0 ? "alpha" : "beta";
        const auto& orbitals = m.reference.orbitals[s];
        const Index occupied = electrons[s] - std::ssize(orbitals.frozen);
        e.array(which + ".frozen", integer(controls, "frozen_core"));
        for (std::size_t i = 0; i < orbitals.frozen.size(); ++i) {
            e.count(which + ".frozen[" + std::to_string(i) + ']', orbitals.frozen[i]);
        }
        e.count(which + ".active_occupied", occupied);
        e.count(which + ".active_virtual", std::ssize(orbitals.active) - occupied);
        e.energy(which + ".gap", checks.gap[s]);
        e.energy(which + ".freeze_gap", checks.freeze_gap[s]);
        e.plain("reference_checks.metric_defect.scf." + which, checks.metric[s]);
        e.energy("reference_checks.fock_coupling." + which, checks.fock_coupling[s]);
        if (!open) {
            e.energy("reference_checks.stationarity.blocks." + which + "_occupied_virtual",
                     checks.stationarity[s]);
            continue;
        }
        e.plain("reference_checks.metric_defect.semicanonical." + which,
                checks.semicanonical->metric[s]);
        e.energy("semicanonical." + which + ".reduction_defect", checks.defect[s]);
        e.energy("semicanonical." + which + ".reduction_limit",
                 checks.semicanonical->reduction_limit[s]);
        const Index all = orbitals.energies.size();
        for (const auto& [key, from, to] :
             {std::tuple{".occupied_energies", Index{0}, electrons[s]},
              std::tuple{".virtual_energies", electrons[s], all}}) {
            const std::string path = "semicanonical." + which + key;
            e.text(path + ".unit", "hartree");
            e.array(path + ".shape", 1);
            e.count(path + ".shape[0]", to - from);
            e.array(path + ".values", to - from);
            for (Index p = from; p < to; ++p) {
                e.plain(path + ".values[" + std::to_string(p - from) + ']', orbitals.energies(p));
            }
        }
    }
    if (open) {
        e.energy("reference_checks.stationarity.blocks.alpha_open_virtual", checks.stationarity[0]);
        e.energy("reference_checks.stationarity.blocks.beta_closed_open", checks.stationarity[1]);
        e.energy("reference_checks.stationarity.blocks.sum_closed_virtual",
                 checks.stationarity_sum);
    } else {
        e.null("reference_checks.metric_defect.semicanonical");
        e.null("semicanonical");
    }
    e.energy("reference_checks.spectrum.defect", math::max(checks.defect[0], checks.defect[1]));
    e.energy("reference_checks.spectrum.scale", checks.scale);
    e.energy("reference_checks.spectrum.resolution", checks.resolution);
    e.energy("reference_checks.spectrum.gate", m.space().gap_limit);
    e.energy("reference_checks.stationarity.scale", checks.stationarity_scale);
    e.energy("reference_checks.stationarity.limit", checks.stationarity_limit);
    if (symmetric) {
        e.plain("symmetry.forbidden_singles", forbidden->singles);
        e.plain("symmetry.forbidden_doubles", forbidden->doubles);
    } else {
        e.null("symmetry");
    }
    e.count("memory.planned_bytes.ccsd", corrected ? need.ccsd_bytes : ccsd.planned_bytes);
    if (corrected) {
        e.count("memory.planned_bytes.triples", need.triples_bytes);
    } else {
        e.null("memory.planned_bytes.triples");
    }
    e.count("memory.limit_bytes", options.memory_limit);

    Leaves have;
    flatten(found, "", have);
    for (const auto& [path, value] : e.leaves) {
        const auto place = have.find(path);
        check(place != have.end(), "missing " + path);
        check(place->second == value,
              path + ": " + shown(place->second) + ", the library has " + shown(value));
        have.erase(place);
    }
    check(have.empty(), "unexpected " + (have.empty() ? "" : have.begin()->first));

    Expected<R> limits;
    limits.plain("cc_residual", options.residual);
    limits.plain("cc_energy_change", options.energy_change);
    limits.plain("cc_metric", checks.metric_limit);
    if (forbidden) {
        limits.plain("cc_forbidden", forbidden->limit);
    } else {
        limits.null("cc_forbidden");
    }
    Leaves thresholds;
    flatten(at(output, "thresholds"), "", thresholds);
    for (const auto& [path, value] : limits.leaves) {
        check(thresholds.contains(path) && thresholds[path] == value, "threshold " + path);
        thresholds.erase(path);
    }
    // The other five are those of mahoqc-scf; an atom and a run without symmetry have them too.
    for (const char* key : {"overlap_eigenvalue", "energy_change", "orbital_gradient",
                            "symmetry_distance", "symmetry_arithmetic"}) {
        check(thresholds.erase(key) == 1, "missing threshold " + std::string(key));
    }
    check(thresholds.empty(),
          "unexpected threshold " + (thresholds.empty() ? "" : thresholds.begin()->first));
    std::cout << e.leaves.size() << " leaves\n";
}
} // namespace

int main(int argc, char** argv) {
    try {
        check(argc == 3, "usage: test_cc_output OUTPUT.json DATA_DIRECTORY");
        const JsonValue output = io::read_json_file(argv[1]);
        const std::string type = words(at(at(output, "input"), "numerics"), "scalar_type");
        establish_numerical_context({.mpfr_precision_bits = 256});
        if (type == "binary32") {
            compare<Binary32>(output, argv[2]);
        } else if (type == "binary64") {
            compare<Binary64>(output, argv[2]);
#if defined(MAHOQC_ENABLE_BINARY128)
        } else if (type == "binary128") {
            compare<Binary128>(output, argv[2]);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        } else if (type == "mpfr") {
            compare<MultiPrecision>(output, argv[2]);
#endif
        } else {
            check(false, "scalar type " + type);
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
