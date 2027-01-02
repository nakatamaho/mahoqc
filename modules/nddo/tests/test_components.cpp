// The parts of the nddo module for every enabled real type, against the oracles of
// docs/verification/nddo.md, "Oracles for the code". The argument is the directory of the parameter
// sets in the build tree.

#include "support.hpp"

#include "mahoqc/integrals/slater_overlap.hpp"
#include "mahoqc/io/sha256.hpp"
#include "mahoqc/scf/scf.hpp"
#include "mahoqc/system/elements.hpp"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iterator>

#include <unistd.h>

namespace {

using namespace mahoqc;
using namespace mahoqc::test;
using linalg::ConstMatrixView;
using linalg::Matrix;
using nddo::Element;
using nddo::Method;

constexpr std::array<Method, 3> methods{Method::mndo, Method::am1, Method::pm3};

// ---- Parameter files -------------------------------------------------------------------------

std::string slurp(const std::filesystem::path& path) {
    std::ifstream file(path, std::ios::binary);
    return {std::istreambuf_iterator<char>(file), std::istreambuf_iterator<char>()};
}
void spill(const std::filesystem::path& path, const std::string& text) {
    std::ofstream(path, std::ios::binary) << text;
}
std::string replaced(std::string text, const std::string& from, const std::string& to) {
    const std::size_t at = text.find(from);
    check(at != std::string::npos, "the file has the text " + from);
    return at == std::string::npos ? text : text.replace(at, from.size(), to);
}

void parameter_files(const std::string& data) {
    const std::array<std::size_t, 3> counts{6, 4, 12};
    for (std::size_t m = 0; m < 3; ++m) {
        const nddo::ParameterSet set = nddo::read_parameter_set(data, methods[m]);
        check(set.elements.size() == counts[m], "number of elements");
        check(set.sha256 == io::sha256_file_hex(set.file), "SHA-256 of the set");
        for (const nddo::ElementParameters& e : set.elements) {
            check(e.atomic_heat.has_value(), "atomic heat");
        }
    }
    const nddo::ParameterSet mndo = nddo::read_parameter_set(data, Method::mndo);
    check(mndo.find(9) == nullptr ? false : mndo.find(9)->p->u == "-105.782137", "digits of the print");
    check(mndo.find(14) == nullptr, "MNDO has no silicon");

    // Changed copies. With the right checksum in the record the content is refused.
    const std::filesystem::path folder = std::filesystem::path(data) / "mndo";
    const std::filesystem::path scratch = std::filesystem::temp_directory_path() /
                                          ("mahoqc-nddo-" + io::sha256_hex(data).substr(0, 12) + "-" +
                                           std::to_string(::getpid()));
    std::filesystem::create_directories(scratch / "mndo");
    const std::string set = slurp(folder / "mndo.json"), record = slurp(folder / "mndo.provenance.json");
    const auto attempt = [&](const std::string& what, const std::string& text, bool sign) {
        spill(scratch / "mndo" / "mndo.json", text);
        spill(scratch / "mndo" / "mndo.provenance.json",
              sign ? replaced(record, io::sha256_hex(set), io::sha256_hex(text)) : record);
        refused(ErrorKind::io_failure, "method.name", what,
                [&] { static_cast<void>(nddo::read_parameter_set(scratch.string(), Method::mndo)); });
    };
    spill(scratch / "mndo" / "mndo.json", set);
    spill(scratch / "mndo" / "mndo.provenance.json", record);
    check(nddo::read_parameter_set(scratch.string(), Method::mndo).elements.size() == 6, "a copy is read");
    attempt("a wrong SHA-256", replaced(set, "-11.906276", "-11.906277"), false);
    const std::array<std::array<std::string, 3>, 16> changes{{
        {"another schema", "mahoqc-nddo-parameters", "mahoqc-other"},
        {"another version", "\"version\": 1", "\"version\": 2"},
        {"another name", "\"name\": \"mndo\"", "\"name\": \"am1\""},
        {"another unit", "reciprocal_bohr", "reciprocal_angstrom"},
        {"an extra unit", "\"units\": {", "\"units\": {\"bogus\": \"kelvin\", "},
        {"an unknown member", "\"g_ss\": \"12.848\"", "\"g_ss\": \"12.848\", \"x\": \"1\""},
        {"a missing member", "\"g_ss\": \"12.848\", ", ""},
        {"a number that is no string", "\"12.848\"", "12.848"},
        {"text that is no number", "\"12.848\"", "\"12,848\""},
        {"a negative exponent", "\"1.331967\"", "\"-1.331967\""},
        {"a zero exponent with a nonzero power of ten", "\"1.331967\"", "\"0e1\""},
        {"an integral of zero", "\"1.81\"", "\"0.00\""},
        {"an unknown element", "\"symbol\": \"H\"", "\"symbol\": \"Hx\""},
        {"an element twice", "\"symbol\": \"C\"", "\"symbol\": \"B\""},
        {"a configuration without core_charge electrons", "\"core_charge\": 4", "\"core_charge\": 5"},
        {"a heat in another unit", "kilocalorie_per_mole", "electronvolt"},
    }};
    for (const auto& [what, from, to] : changes) { attempt(what, replaced(set, from, to), true); }
    attempt("no JSON", "{", true);
    std::filesystem::remove(scratch / "mndo" / "mndo.json");
    refused(ErrorKind::io_failure, "method.name", "a missing file",
            [&] { static_cast<void>(nddo::read_parameter_set(scratch.string(), Method::mndo)); });
    std::filesystem::remove_all(scratch);
}

// ---- Derived parameters ----------------------------------------------------------------------

// Table IV of Dewar and Thiel (1977), p. 4905: E_at in eV, D_1, D_2, rho_0, rho_1, rho_2 in angstrom,
// half a unit of the last digit. Nitrogen: 1977 has h_pp = 0.70 eV and MahoQC 0.695, so that E_at and
// rho_2 are others (docs/formulation/nddo/mndo-am1-pm3.md, "One-center integrals").
template <RealScalar Real> void printed_table(const std::string& data) {
    struct Row {
        int z;
        std::array<std::string_view, 6> values;
    };
    constexpr std::array<Row, 6> rows{{
        {1, {"-11.906276", "", "", "0.560345", "", ""}},
        {5, {"-64.315950", "0.506893", "0.430113", "0.679822", "0.539446", "0.476128"}},
        {6, {"-120.500606", "0.427284", "0.362563", "0.588660", "0.430254", "0.395734"}},
        {7, {"", "0.338616", "0.287325", "0.529751", "0.337322", ""}},
        {8, {"-317.868506", "0.282894", "0.240043", "0.466882", "0.275822", "0.278628"}},
        {9, {"-476.683781", "0.268138", "0.227522", "0.425492", "0.243849", "0.255793"}},
    }};
    const nddo::ParameterSet set = nddo::read_parameter_set(data, Method::mndo);
    const Real bohr = method_bohr<Real>(), hartree = method_hartree<Real>();
    const Real half = number<Real>("0.0000005"); // a digit 5 after the last printed one is allowed
    for (const Row& row : rows) {
        const Element<Real> e = nddo::make_element<Real>(*set.find(row.z), false);
        const std::array<Real, 6> values{Real(e.atom_energy * hartree), Real(e.d1 * bohr),
                                         Real(e.d2 * bohr),             Real(e.rho[0] * bohr),
                                         Real(e.rho[1] * bohr),         Real(e.rho[2] * bohr)};
        for (std::size_t i = 0; i < 6; ++i) {
            if (row.values[i].empty()) { continue; }
            const Real printed = number<Real>(row.values[i]);
            const Real rounding = Real(100) * epsilon<Real>() * math::abs(printed);
            near<Real>(values[i], printed, Real(half + rounding), "table IV of MNDO",
                       "element " + std::to_string(row.z) + ", value " + std::to_string(i));
        }
    }
    const Element<Real> n = nddo::make_element<Real>(*set.find(7), false);
    const Real rho2 = *nddo::quadrupole_additive_term<Real>(Real(number<Real>("0.70") / hartree), n.d2);
    near<Real>(Real(rho2 * bohr), number<Real>("0.324853"), Real(half + Real(100) * epsilon<Real>()),
               "table IV of MNDO", "rho_2 of nitrogen with 0.70 eV");
    near<Real>(Real(n.h_pp * hartree), number<Real>("0.695"), Real(Real(100) * epsilon<Real>()),
               "h_pp of nitrogen", "production value");
}

// The left forms of NDI-EQ-006 and NDI-EQ-007, with subtraction, in the widest type of the build.
// From a chosen rho they give h without an iteration, and the code has to return rho. The subtraction
// loses about (rho/D)^4, so that small D need a type with more digits than the tested one.
template <RealScalar Real, RealScalar Wide> void additive_terms() {
    check(!nddo::dipole_additive_term<Real>(Real(0), Real(1)), "no solution for h_sp = 0");
    check(!nddo::quadrupole_additive_term<Real>(Real(-1), Real(1)), "no solution for h_pp < 0");
    for (const char* rho_text : {"0.3", "1.1", "47.0"}) {
        for (const char* ratio : {"0.02", "0.3", "0.83", "1.7", "60.0"}) { // D / rho
            if (std::string(ratio) == "0.02" && std::is_same_v<Real, Wide>) { continue; }
            const Wide rho = number<Wide>(rho_text), d = rho * number<Wide>(ratio);
            const Wide s1 = math::sqrt(Wide(rho * rho + d * d));
            const Wide s2 = math::sqrt(Wide(rho * rho + Wide(2) * d * d));
            const Wide h_sp = (Wide(1) / rho - Wide(1) / s1) / Wide(4);
            const Wide h_pp = (Wide(1) / rho - Wide(2) / s1 + Wide(1) / s2) / Wide(8);
            const Real expected = math::convert<Real>(rho);
            const Real limit = Real(100) * epsilon<Real>() * expected;
            const std::string what = std::string("rho ") + rho_text + ", D/rho " + ratio;
            near<Real>(*nddo::dipole_additive_term<Real>(math::convert<Real>(h_sp), math::convert<Real>(d)),
                       expected, limit, "rho_1", what);
            near<Real>(*nddo::quadrupole_additive_term<Real>(math::convert<Real>(h_pp), math::convert<Real>(d)),
                       expected, limit, "rho_2", what);
        }
    }
}

// D_1 and D_2 from NDI-EQ-002 as printed in the formulation, without joined powers, also for unequal
// quantum numbers.
template <RealScalar Real> void separations() {
    const auto factorial = [](int n) -> Real {
        Real result(1);
        for (int k = 2; k <= n; ++k) { result *= Real(k); }
        return result;
    };
    for (const auto& [n_s, n_p] : {std::array{2, 2}, std::array{3, 4}, std::array{6, 5}}) {
        const Real zeta_s = number<Real>("1.87"), zeta_p = number<Real>("2.31");
        const Real s = math::exp(Real(math::log(Real(Real(2) * zeta_s)) * Real(2 * n_s + 1) / Real(2)));
        const Real p = math::exp(Real(math::log(Real(Real(2) * zeta_p)) * Real(2 * n_p + 1) / Real(2)));
        const Real sum = math::integer_power(Real(zeta_s + zeta_p), Index{n_s + n_p + 2});
        const Real d1 = s * p * factorial(n_s + n_p + 1) /
                        (math::sqrt(Real(Real(3) * factorial(2 * n_s) * factorial(2 * n_p))) * sum);
        near<Real>(nddo::dipole_separation<Real>(n_s, zeta_s, n_p, zeta_p), d1,
                   Real(Real(100) * epsilon<Real>() * d1), "D_1", std::to_string(n_s));
        const Real d2 = nddo::quadrupole_separation<Real>(n_p, zeta_p);
        near<Real>(Real(Real(20) * d2 * d2 * zeta_p * zeta_p), Real((2 * n_p + 1) * (2 * n_p + 2)),
                   Real(Real(100) * epsilon<Real>() * Real((2 * n_p + 1) * (2 * n_p + 2))), "D_2",
                   std::to_string(n_p));
    }
}

// NDO-EQ-010 against the sum over the occupied spin orbitals of a determinant (NDO-EQ-103).
template <RealScalar Real> void free_atoms(const nddo::ParameterSet& set) {
    for (const nddo::ElementParameters& parameters : set.elements) {
        const Element<Real> e =
            nddo::make_element<Real>(parameters, nddo::has_quadrupole_limit(set.method));
        for (int a = 0; a <= 2; ++a) {
            for (int b = 0; b <= (e.has_p ? 6 : 0); ++b) {
                std::vector<std::array<std::size_t, 2>> occupied; // function and spin
                for (int i = 0; i < a; ++i) { occupied.push_back({0, static_cast<std::size_t>(i)}); }
                for (int i = 0; i < b; ++i) {
                    occupied.push_back({static_cast<std::size_t>(1 + i % 3), static_cast<std::size_t>(i / 3)});
                }
                Real energy(0);
                for (std::size_t i = 0; i < occupied.size(); ++i) {
                    const auto [m, s] = occupied[i];
                    energy += e.u[m == 0 ? 0 : 1];
                    for (std::size_t j = 0; j < i; ++j) {
                        const auto [n, t] = occupied[j];
                        const auto at = [](std::size_t x, std::size_t y) {
                            return static_cast<std::size_t>(nddo::product_index[x][y]);
                        };
                        energy += nddo::one_center_integral(e, at(m, m), at(n, n));
                        if (s == t) { energy -= nddo::one_center_integral(e, at(m, n), at(m, n)); }
                    }
                }
                const Real limit = Real(400) * epsilon<Real>() * math::max(Real(1), Real(math::abs(energy)));
                near<Real>(nddo::atom_energy(e, a, b), energy, limit, "energy of a free atom",
                           std::to_string(e.atomic_number) + " s" + std::to_string(a) + "p" + std::to_string(b));
            }
        }
    }
}

// ---- Two-center integrals --------------------------------------------------------------------

// NDI-EQ-103, NDI-EQ-104 and NDI-EQ-009: interactions of whole multipoles, collected by distance.
template <RealScalar Real> class Explicit {
  public:
    Explicit(const Element<Real>& a, const Element<Real>& b, const Real& r) : a_(&a), b_(&b), r_(r) {}
    Real ss_ss() const { return v(0, 0, Real(0), Real(0)); }
    Real ss_sz() const { return charge_dipole(); }
    Real ss_xx() const { return ss_ss() + charge_qx(); }
    Real ss_zz() const { return ss_ss() + charge_qz(); }
    Real sx_sx() const {
        const Real d = a_->d1 - b_->d1, s = a_->d1 + b_->d1;
        return (v(1, 1, Real(0), d) - v(1, 1, Real(0), s)) / Real(2);
    }
    Real sz_sz() const {
        const Real d = a_->d1 - b_->d1, s = a_->d1 + b_->d1;
        return (pair(1, 1, d, Real(0)) - pair(1, 1, s, Real(0))) / Real(4);
    }
    Real sx_xz() const {
        const Real d2 = b_->d2, minus = a_->d1 - d2, plus = a_->d1 + d2;
        return ((v(1, 2, d2, minus) - v(1, 2, d2, plus)) - (v(1, 2, Real(-d2), minus) - v(1, 2, Real(-d2), plus))) /
               Real(4);
    }
    Real sz_xx() const { return mirrored().ss_sz_reversed() + dipole_qx(); }
    Real sz_zz() const { return mirrored().ss_sz_reversed() + dipole_qz(); }
    Real xx_xx() const { return monopoles() + qx_qx(); }
    Real xx_yy() const { return monopoles() + qx_qy(); }
    Real xx_zz() const { return ss_ss() + charge_qz() + mirrored().charge_qx() + qx_qz(); }
    Real zz_zz() const { return ss_ss() + charge_qz() + mirrored().charge_qz() + qz_qz(); }
    Real xz_xz() const {
        const Real d = a_->d2 - b_->d2, s = a_->d2 + b_->d2;
        return (pair(2, 2, d, d) - pair(2, 2, d, s) - pair(2, 2, s, d) + pair(2, 2, s, s)) / Real(8);
    }
    // The two atoms exchanged.
    Explicit mirrored() const { return {*b_, *a_, r_}; }

  private:
    // NDI-EQ-102.
    Real v(std::size_t l, std::size_t k, const Real& along, const Real& across) const {
        const Real z = r_ + along, rho = a_->rho[l] + b_->rho[k];
        return Real(1) / math::sqrt(Real(z * z + across * across + rho * rho));
    }
    Real pair(std::size_t l, std::size_t k, const Real& along, const Real& across) const {
        return v(l, k, along, across) + v(l, k, Real(-along), across);
    }
    Real charge_dipole() const {
        return (v(0, 1, b_->d1, Real(0)) - v(0, 1, Real(-b_->d1), Real(0))) / Real(2);
    }
    // [mu_z, q] of the original pair from [q, mu_z] of the exchanged one: NDI-EQ-104.
    Real ss_sz_reversed() const { return -charge_dipole(); }
    Real charge_qx() const {
        return (v(0, 2, Real(0), Real(Real(2) * b_->d2)) - v(0, 2, Real(0), Real(0))) / Real(2);
    }
    Real charge_qz() const {
        return pair(0, 2, Real(Real(2) * b_->d2), Real(0)) / Real(4) - v(0, 2, Real(0), Real(0)) / Real(2);
    }
    Real dipole_qx() const {
        const Real b2 = Real(2) * b_->d2, d = a_->d1;
        return ((v(1, 2, Real(-d), b2) - v(1, 2, Real(-d), Real(0))) - (v(1, 2, d, b2) - v(1, 2, d, Real(0)))) /
               Real(4);
    }
    Real dipole_qz() const {
        const Real b2 = Real(2) * b_->d2, d = a_->d1;
        const auto part = [&](const Real& x) -> Real {
            return v(1, 2, Real(b2 + x), Real(0)) + v(1, 2, Real(x - b2), Real(0)) -
                   Real(2) * v(1, 2, x, Real(0));
        };
        return (part(Real(-d)) - part(d)) / Real(8);
    }
    Real monopoles() const { return ss_ss() + charge_qx() + mirrored().charge_qx(); }
    Real a2() const { return Real(2) * a_->d2; }
    Real b2() const { return Real(2) * b_->d2; }
    Real qx_qx() const {
        const Real zero(0);
        return (v(2, 2, zero, Real(a2() + b2())) + v(2, 2, zero, Real(a2() - b2()))) / Real(8) +
               (v(2, 2, zero, zero) - v(2, 2, zero, a2()) - v(2, 2, zero, b2())) / Real(4);
    }
    Real qx_qy() const {
        const Real zero(0), diagonal = math::sqrt(Real(a2() * a2() + b2() * b2()));
        return (v(2, 2, zero, diagonal) - v(2, 2, zero, a2()) - v(2, 2, zero, b2()) + v(2, 2, zero, zero)) /
               Real(4);
    }
    Real qx_qz() const {
        const Real zero(0);
        return (pair(2, 2, b2(), a2()) - pair(2, 2, b2(), zero)) / Real(8) +
               (v(2, 2, zero, zero) - v(2, 2, zero, a2())) / Real(4);
    }
    Real qz_qz() const {
        const Real zero(0);
        return (pair(2, 2, Real(a2() + b2()), zero) + pair(2, 2, Real(a2() - b2()), zero)) / Real(16) -
               (pair(2, 2, a2(), zero) + pair(2, 2, b2(), zero)) / Real(8) + v(2, 2, zero, zero) / Real(4);
    }
    const Element<Real>* a_;
    const Element<Real>* b_;
    Real r_;
};

// NDI-EQ-108: an integral in the molecular frame from the bond direction alone, without local axes.
template <RealScalar Real> class Oblique {
  public:
    Oblique(const Element<Real>& a, const Element<Real>& b, const Real& r, const std::array<Real, 3>& e)
        : x_(a, b, r), e_(e), reversed_{Real(-e[0]), Real(-e[1]), Real(-e[2])} {}

    // Functions 0 for s, 1 to 3 for p.
    Real operator()(Index m, Index n, Index l, Index k) const {
        if (m > n) { std::swap(m, n); }
        if (l > k) { std::swap(l, k); }
        const bool left = n > 0 && m == 0, right = k > 0 && l == 0;
        const bool left_pp = m > 0, right_pp = l > 0;
        if (n == 0) { return charge(x_, e_, l, k); }
        if (k == 0) { return charge(x_.mirrored(), reversed_, m, n); }
        if (left && right) {
            return delta(n, k) * x_.sx_sx() + at(n) * at(k) * (x_.sz_sz() - x_.sx_sx());
        }
        if (left && right_pp) { return dipole(x_, e_, n, l, k); }
        if (left_pp && right) { return dipole(x_.mirrored(), reversed_, k, m, n); }
        const Real big_k = x_.xx_yy(), big_l = (x_.xx_xx() - big_k) / Real(2);
        const Real zz_xx = x_.mirrored().xx_zz(), xx_zz = x_.xx_zz(), xz = x_.xz_xz();
        Real sum = delta(m, n) * delta(l, k) * big_k + at(m) * at(n) * delta(l, k) * (zz_xx - big_k) +
                   delta(m, n) * at(l) * at(k) * (xx_zz - big_k);
        sum += (delta(m, l) * delta(n, k) + delta(m, k) * delta(n, l)) * big_l;
        sum += (at(m) * at(l) * delta(n, k) + at(m) * at(k) * delta(n, l) + at(n) * at(l) * delta(m, k) +
                at(n) * at(k) * delta(m, l)) *
               (xz - big_l);
        sum += at(m) * at(n) * at(l) * at(k) *
               (x_.zz_zz() - zz_xx - xx_zz + big_k - Real(4) * xz + Real(2) * big_l);
        return sum;
    }

  private:
    static Real delta(Index i, Index j) { return Real(i == j ? 1 : 0); }
    static Real component(const std::array<Real, 3>& e, Index i) { return e[static_cast<std::size_t>(i - 1)]; }
    Real at(Index i) const { return component(e_, i); }
    static Real charge(const Explicit<Real>& x, const std::array<Real, 3>& e, Index l, Index k) {
        if (k == 0) { return x.ss_ss(); }
        if (l == 0) { return component(e, k) * x.ss_sz(); }
        return delta(l, k) * x.ss_xx() + component(e, l) * component(e, k) * (x.ss_zz() - x.ss_xx());
    }
    // (s p_i|p_k p_l)
    static Real dipole(const Explicit<Real>& x, const std::array<Real, 3>& e, Index i, Index k, Index l) {
        const Real ei = component(e, i), ek = component(e, k), el = component(e, l);
        return ei * delta(k, l) * x.sz_xx() + (delta(i, k) * el + delta(i, l) * ek) * x.sx_xz() +
               ei * ek * el * (x.sz_zz() - x.sz_xx() - Real(2) * x.sx_xz());
    }
    Explicit<Real> x_;
    std::array<Real, 3> e_, reversed_;
};

template <RealScalar Real> std::vector<std::array<Real, 3>> directions() {
    std::vector<std::array<Real, 3>> result;
    for (const auto& [x, y, z] :
         {std::array{1, 0, 0}, std::array{0, -1, 0}, std::array{0, 0, 1}, std::array{0, 0, -1},
          std::array{2, -3, 6}, std::array{-1, 1, 1}, std::array{1, 0, 1000}, std::array{1, 1000, -1}}) {
        const Real norm = math::sqrt(Real(x * x + y * y + z * z));
        result.push_back({Real(Real(x) / norm), Real(Real(y) / norm), Real(Real(z) / norm)});
    }
    return result;
}

template <RealScalar Real> void two_center_integrals(const nddo::ParameterSet& set) {
    const std::array<std::array<int, 2>, 6> pairs =
        set.method == Method::pm3
            ? std::array<std::array<int, 2>, 6>{{{1, 1}, {1, 53}, {17, 6}, {14, 35}, {13, 13}, {8, 7}}}
            : std::array<std::array<int, 2>, 6>{{{1, 1}, {1, 6}, {8, 1}, {6, 7}, {8, 8}, {7, 8}}};
    const Real limit = Real(100) * epsilon<Real>();
    for (const auto& [za, zb] : pairs) {
        const bool limited = nddo::has_quadrupole_limit(set.method);
        const Element<Real> a = nddo::make_element<Real>(*set.find(za), limited);
        const Element<Real> b = nddo::make_element<Real>(*set.find(zb), limited);
        for (const char* text : {"0.7", "2.3", "9.1", "80.0"}) {
            const Real r = number<Real>(text);
            for (const std::array<Real, 3>& e : directions<Real>()) {
                const Matrix<Real> g = nddo::pair_integrals<Real>(a, b, r, e);
                const Oblique<Real> oracle(a, b, r, e);
                for (Index j = 0; j < g.columns(); ++j) {
                    for (Index i = 0; i < g.rows(); ++i) {
                        const auto [m, n] = nddo::products[static_cast<std::size_t>(i)];
                        const auto [l, k] = nddo::products[static_cast<std::size_t>(j)];
                        near<Real>(g(i, j), oracle(m, n, l, k), limit, "two-center integral",
                                   std::to_string(za) + "-" + std::to_string(zb) + " R " + text + " (" +
                                       std::to_string(i) + "|" + std::to_string(j) + ")");
                    }
                }
            }
        }
    }
}

// ---- Matrices --------------------------------------------------------------------------------

// Formamide, a geometry of this test: every kind of pair of H, C, N and O.
template <RealScalar Real> Geometry<Real> formamide() {
    Geometry<Real> g;
    for (const auto& [symbol, x, y, z] :
         {std::array<const char*, 4>{"C", "0.0", "0.1", "0.2"}, {"O", "1.05", "0.62", "0.31"},
          {"N", "-1.18", "0.71", "-0.12"}, {"H", "-0.05", "-0.98", "0.33"},
          {"H", "-1.27", "1.66", "0.21"}, {"H", "-2.01", "0.23", "0.05"}}) {
        g.symbols.emplace_back(symbol);
        g.positions.push_back({number<Real>(x), number<Real>(y), number<Real>(z)});
    }
    return g;
}

// (mu nu|lambda kappa) on one atom as an isotropic tensor (NDO-EQ-102), not by cases.
template <RealScalar Real> Real tensor(const Element<Real>& e, Index m, Index n, Index l, Index k) {
    const auto p = [](Index i) { return i > 0; };
    const int count = (p(m) ? 1 : 0) + (p(n) ? 1 : 0) + (p(l) ? 1 : 0) + (p(k) ? 1 : 0);
    const auto delta = [](Index i, Index j) -> Real { return Real(i == j ? 1 : 0); };
    if (count == 0) { return e.g_ss; }
    if (count == 2) {
        if (p(m) == p(n)) { return p(m) ? Real(delta(m, n) * e.g_sp) : Real(delta(l, k) * e.g_sp); }
        return p(l) == p(k) ? Real(0) : Real(delta(std::max(m, n), std::max(l, k)) * e.h_sp);
    }
    if (count != 4) { return Real(0); }
    return delta(m, n) * delta(l, k) * e.g_p2 +
           (delta(m, l) * delta(n, k) + delta(m, k) * delta(n, l)) * (e.g_pp - e.g_p2) / Real(2);
}

// h, and the two-electron parts against the contraction of the whole array by the scf module.
template <RealScalar Real> void matrices(const nddo::ParameterSet& set) {
    const nddo::Hamiltonian<Real> h = nddo::make_hamiltonian(molecule(formamide<Real>()), set);
    const Index k = h.functions();
    check(k == 15, "number of functions");
    const Real bohr = method_bohr<Real>();
    std::vector<std::array<Index, 2>> owner; // atom and function on it
    for (std::size_t a = 0; a < h.sites().size(); ++a) {
        for (Index m = 0; m < nddo::function_count(h.element(a)); ++m) {
            owner.push_back({static_cast<Index>(a), m});
        }
    }
    const auto atom = [&](Index i) { return static_cast<std::size_t>(owner[static_cast<std::size_t>(i)][0]); };
    const auto local = [&](Index i) { return owner[static_cast<std::size_t>(i)][1]; };
    std::vector<std::vector<std::optional<Oblique<Real>>>> integrals(h.sites().size());
    std::vector<std::vector<std::array<Real, 3>>> center(h.sites().size());
    for (std::size_t a = 0; a < h.sites().size(); ++a) {
        for (std::size_t b = 0; b < h.sites().size(); ++b) {
            std::array<Real, 3> e;
            Real square(0);
            for (std::size_t x = 0; x < 3; ++x) {
                e[x] = (h.sites()[b].position[x] - h.sites()[a].position[x]) / bohr;
                square += e[x] * e[x];
            }
            center[a].push_back(e);
            if (a == b) {
                integrals[a].emplace_back();
                continue;
            }
            const Real r = math::sqrt(square);
            for (Real& x : e) { x /= r; }
            integrals[a].emplace_back(Oblique<Real>(h.element(a), h.element(b), r, e));
        }
    }
    // NDO-EQ-001.
    std::vector<Real> eri(static_cast<std::size_t>(k * k * k * k), Real(0));
    const auto at = [k](Index i, Index j, Index l, Index m) -> std::size_t {
        return static_cast<std::size_t>(i + k * (j + k * (l + k * m)));
    };
    for (Index i = 0; i < k; ++i) {
        for (Index j = 0; j <= i; ++j) {
            for (Index l = 0; l < k; ++l) {
                for (Index m = 0; m <= l; ++m) {
                    if (atom(i) != atom(j) || atom(l) != atom(m) || atom(i) > atom(l)) { continue; }
                    const Real value =
                        atom(i) == atom(l)
                            ? tensor(h.element(atom(i)), local(i), local(j), local(l), local(m))
                            : (*integrals[atom(i)][atom(l)])(local(i), local(j), local(l), local(m));
                    for (const auto& [x, y, z, w] :
                         {std::array{i, j, l, m}, std::array{j, i, l, m}, std::array{i, j, m, l},
                          std::array{j, i, m, l}}) {
                        eri[at(x, y, z, w)] = value;
                        eri[at(z, w, x, y)] = value;
                    }
                }
            }
        }
    }
    const Real limit = Real(100) * epsilon<Real>() * Real(18); // 18 electrons
    // NDO-EQ-003 and NDO-EQ-004.
    for (Index i = 0; i < k; ++i) {
        for (Index j = 0; j < k; ++j) {
            const Element<Real>&a = h.element(atom(i)), &b = h.element(atom(j));
            const auto si = static_cast<std::size_t>(local(i) > 0 ? 1 : 0), sj = static_cast<std::size_t>(local(j) > 0 ? 1 : 0);
            Real expected(0);
            if (atom(i) == atom(j)) {
                expected = i == j ? a.u[si] : Real(0);
                for (std::size_t c = 0; c < h.sites().size(); ++c) {
                    if (c != atom(i)) {
                        expected -= Real(h.element(c).core_charge) *
                                    (*integrals[c][atom(i)])(0, 0, local(i), local(j));
                    }
                }
            } else {
                const std::array<Real, 3> origin{Real(0), Real(0), Real(0)};
                const Matrix<Real> s = integrals::slater_overlap<Real>(
                    {a.n[si], static_cast<int>(si), a.zeta[si]}, origin,
                    {b.n[sj], static_cast<int>(sj), b.zeta[sj]}, center[atom(i)][atom(j)]);
                expected = s(si == 0 ? 0 : local(i) - 1, sj == 0 ? 0 : local(j) - 1) *
                           (a.beta[si] + b.beta[sj]) / Real(2);
            }
            near<Real>(h.one_electron()(i, j), expected, limit, "one-electron matrix",
                       std::to_string(i) + "," + std::to_string(j));
            check(h.one_electron()(i, j) == h.one_electron()(j, i), "h is symmetric");
        }
    }
    // Two different symmetric densities that are no projectors.
    Matrix<Real> alpha(k, k), beta(k, k);
    for (Index j = 0; j < k; ++j) {
        for (Index i = j; i < k; ++i) {
            const int mixed = static_cast<int>((7 * i * i + 11 * j + 3 * i * j) % 13);
            alpha(i, j) = alpha(j, i) = Real(mixed - 6) / Real(i == j ? 20 : 60) + Real(i == j ? 1 : 0) / Real(2);
            beta(i, j) = beta(j, i) = Real((mixed * 5) % 11 - 5) / Real(50);
        }
    }
    const Matrix<Real> zero(k, k);
    Matrix<Real> unit(k, k);
    for (Index i = 0; i < k; ++i) { unit(i, i) = Real(1); }
    const scf::ScfProblem<Real> problem{unit, h.one_electron(), zero, eri, {k, k, k, k}, 0, 0, Real(0)};
    const scf::SpinFock<Real> whole = scf::spin_fock<Real>(problem, scf::Method::uhf, alpha, beta, true);
    const scf::TwoElectronPart<Real> g = h.two_electron(alpha, beta);
    for (Index j = 0; j < k; ++j) {
        for (Index i = 0; i < k; ++i) {
            const std::string what = std::to_string(i) + "," + std::to_string(j);
            near<Real>(Real(h.one_electron()(i, j) + g.alpha(i, j)), whole.alpha(i, j), limit, "Fock matrix", what);
            near<Real>(Real(h.one_electron()(i, j) + g.beta(i, j)), whole.beta(i, j), limit, "Fock matrix", what);
            check(g.alpha(i, j) == g.alpha(j, i) && g.beta(i, j) == g.beta(j, i), "G is symmetric");
        }
    }
}

// MND-EQ-001 and MND-EQ-002 for a pair, entered a second time in eV (finds slips only, as the
// verification document says), and their forms at 1 angstrom.
template <RealScalar Real> void core_terms(const nddo::ParameterSet& set) {
    const bool limited = nddo::has_quadrupole_limit(set.method);
    for (const auto& [za, zb] : {std::array{7, 1}, std::array{1, 8}, std::array{6, 1}, std::array{7, 8}}) {
        const nddo::ElementParameters &pa = *set.find(za), &pb = *set.find(zb);
        const Element<Real> a = nddo::make_element<Real>(pa, limited), b = nddo::make_element<Real>(pb, limited);
        for (const char* text : {"0.6", "1.0", "1.9"}) {
            const Real r = number<Real>(text), g = number<Real>("0.37"); // any G, in hartree
            Real factor(1);
            factor += math::exp(Real(-number<Real>(pa.alpha) * r)) * (za == 7 && zb == 1 ? r : Real(1));
            factor += math::exp(Real(-number<Real>(pb.alpha) * r)) * (zb == 8 && za == 1 ? r : Real(1));
            Real energy = g * method_hartree<Real>() * factor;
            for (const nddo::ElementParameters* p : {&pa, &pb}) {
                for (const nddo::GaussianTerm& t : p->gaussians) {
                    const Real x = r - number<Real>(t.c);
                    energy += number<Real>(t.a) / r * math::exp(Real(-number<Real>(t.b) * x * x));
                }
            }
            energy *= Real(pa.core_charge * pb.core_charge);
            near<Real>(Real(nddo::core_core_energy(a, b, r, g) * method_hartree<Real>()), energy,
                       Real(Real(100) * epsilon<Real>() * math::abs(energy)), "core term",
                       std::to_string(za) + "-" + std::to_string(zb) + " " + text);
        }
    }
}

// ---- Steps with lowered levels ---------------------------------------------------------------

template <RealScalar Real> Matrix<Real> projector(const Matrix<Real>& c) {
    Matrix<Real> p(c.rows(), c.rows());
    for (Index j = 0; j < c.rows(); ++j) {
        for (Index i = 0; i < c.rows(); ++i) {
            for (Index o = 0; o < c.columns(); ++o) { p(i, j) += c(i, o) * c(j, o); }
        }
    }
    for (Index j = 0; j < c.rows(); ++j) {
        for (Index i = j; i < c.rows(); ++i) { p(j, i) = p(i, j); }
    }
    return p;
}
template <RealScalar Real> Real trace(const Matrix<Real>& a, const Matrix<Real>& b) {
    Real sum(0);
    for (Index j = 0; j < a.columns(); ++j) {
        for (Index i = 0; i < a.rows(); ++i) { sum += a(i, j) * b(i, j); }
    }
    return sum;
}

// Check the distance range without cancellation by the electronic energy: two PM3 protons.
template <RealScalar Real> void distance_range(const nddo::ParameterSet& set) {
    const auto core = [&](const Real& r) {
        const Geometry<Real> pair{{"H", "H"}, {{Real(0), Real(0), Real(0)}, {r, Real(0), Real(0)}}};
        return nddo::make_hamiltonian(molecule(pair, 2), set).core_repulsion();
    };
    const Real small = math::sqrt(scalar_traits<Real>::smallest_normal());
    const Real large = math::sqrt(scalar_traits<Real>::largest());
    const auto out_of_range = [&](const Real& r, const std::string& name) {
        refused(ErrorKind::invalid_input, "system.geometry", name, [&] {
            try {
                static_cast<void>(core(r));
            } catch (const Error& error) {
                check(std::string_view(error.what()).find("atoms 1 and 2") != std::string_view::npos,
                      name + ": message names both atoms");
                throw;
            }
        });
    };
    out_of_range(Real(small / Real(4)), "subnormal squared distance");
    out_of_range(Real(Real(3) * large / Real(4)), "squared distance overflows in method bohr");
    const Real relative = Real(100) * epsilon<Real>();
    const Real far = large / Real(8), near_distance = Real(4) * small;
    // NDO-EQ-011 and MND-EQ-001: Coulomb tail at large R, Gaussian 1/R term at small R.
    const Real expected = method_bohr<Real>() / far;
    near<Real>(core(far), expected, Real(relative * expected), "proton repulsion", "large distance");
    const Real farther = Real(10) * near_distance;
    const Real scaled = core(farther) * farther;
    near<Real>(Real(core(near_distance) * near_distance), scaled, Real(relative * math::abs(scaled)),
               "proton repulsion times distance", "small distance");
}

// The bound SCF-EQ-151 for every step, for two shifts, and the fall of the energy with the large one.
template <RealScalar Real> void lowered_levels(const nddo::ParameterSet& set, nddo::Reference reference) {
    const bool restricted = reference == nddo::Reference::rhf;
    const auto h = nddo::make_hamiltonian(molecule(formamide<Real>(), 0, restricted ? 1 : 3), set);
    const std::array<Index, 2> counts = restricted ? std::array<Index, 2>{9, 9} : std::array<Index, 2>{10, 8};
    const auto projectors = [&](const nddo::Occupied<Real>& orbitals) {
        // Both spins enter the bound, even when RHF has only one orbital block.
        return std::array<Matrix<Real>, 2>{projector(orbitals.columns.front()), projector(orbitals.columns.back())};
    };
    const Real rounding = energy_limit(h);
    const auto energy = [&h](const std::array<Matrix<Real>, 2>& p) -> Real {
        const scf::TwoElectronPart<Real> g = h.two_electron(p[0], p[1]);
        Real sum(0);
        for (std::size_t s = 0; s < 2; ++s) {
            sum += trace(p[s], h.one_electron()) + trace(p[s], s == 0 ? g.alpha : g.beta) / Real(2);
        }
        return sum;
    };
    for (const int shift : {0, 2}) { // hartree
        nddo::Occupied<Real> now = nddo::atoms_start(h, reference, counts);
        check(now.columns.size() == (restricted ? 1U : 2U), "SCF-EQ-151 spin blocks");
        for (Index step = 1; step <= 4; ++step) {
            const auto before = projectors(now);
            now = nddo::shifted_steps<Real>(h, std::move(now), Real(shift), Real(0), step);
            check(now.steps == step, "one step at a time");
            const auto after = projectors(now);
            std::array<Matrix<Real>, 2> change{after[0].clone(), after[1].clone()};
            for (std::size_t s = 0; s < 2; ++s) {
                for (Index j = 0; j < h.functions(); ++j) {
                    for (Index i = 0; i < h.functions(); ++i) { change[s](i, j) -= before[s](i, j); }
                }
            }
            const scf::TwoElectronPart<Real> g = h.two_electron(change[0], change[1]);
            const Real quadratic = trace(g.alpha, change[0]) + trace(g.beta, change[1]);
            const Real norm = trace(change[0], change[0]) + trace(change[1], change[1]);
            const Real bound = (quadratic - Real(shift) * norm) / Real(2);
            const Real fall = energy(after) - energy(before);
            check(fall <= bound + rounding, "SCF-EQ-151, shift " + std::to_string(shift) + ": " +
                                                format_decimal(fall) + ", bound " + format_decimal(bound));
            if (shift == 2) { check(fall <= rounding, "the energy falls with a large shift"); }
        }
    }
}

} // namespace

int main(int argc, char** argv) {
    if (argc != 2) { return 2; }
    establish_numerical_context();
    const std::string data = argv[1];
    parameter_files(data);
    for_each_real_type([&]<RealScalar Real>(std::type_identity<Real>) {
        printed_table<Real>(data);
#if defined(MAHOQC_ENABLE_MPFR)
        additive_terms<Real, MultiPrecision>();
#else
        additive_terms<Real, Binary64>();
#endif
        separations<Real>();
        for (const Method method : methods) {
            const nddo::ParameterSet set = nddo::read_parameter_set(data, method);
            free_atoms<Real>(set);
            two_center_integrals<Real>(set);
            matrices<Real>(set);
            core_terms<Real>(set);
            lowered_levels<Real>(set, nddo::Reference::uhf);
            lowered_levels<Real>(set, nddo::Reference::rhf);
#if defined(MAHOQC_ENABLE_MPFR)
            if constexpr (!std::is_same_v<Real, MultiPrecision>)
#endif
            {
                if (method == Method::pm3) { distance_range<Real>(set); }
            }
        }
    });
    return finish();
}
