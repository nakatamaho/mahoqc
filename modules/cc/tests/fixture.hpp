#ifndef MAHOQC_CC_TESTS_FIXTURE_HPP
#define MAHOQC_CC_TESTS_FIXTURE_HPP

// The cases of tests/data/cc-fixture.txt, whose format is described in
// tools/reference/cc-oracle.py, and their embedding into one AO space: the direct
// sum of the orbitals of both spins, docs/design/cc.md, "Test design for part B".

#include "model.hpp"

#include "mahoqc/cc/reference.hpp"

#include <charconv>
#include <complex>
#include <fstream>
#include <map>
#include <sstream>
#include <type_traits>

namespace mahoqc::cc::test {

using Real64 = std::type_identity_t<Binary64>;
using Number = std::complex<Real64>;

struct Case {
    std::string name;
    bool complex = false;
    struct Space {
        Index n = 0, occupied = 0, frozen = 0;
        OrbitalCounts active() const { return {occupied - frozen, n - occupied}; }
    };
    std::array<Space, 2> spaces;
    Real64 nuclear = 0, reference = 0;
    Number energy; // E_CCSD, reference included
    // Spins (0 alpha, 1 beta) and orbitals; elements that are absent are zero.
    using Elements = std::map<std::vector<Index>, Number>;
    Elements h, eri, t1, t2, fock, omega1, omega2;
    // Numerators of the triples, i < j < k and a < b < c of one spin or i < j and
    // a < b of the first spin: the spins of (i, j, k), then the six orbitals.
    Elements w, u;
    // Decimal numbers of <T2|V|T3>, <T1|V|T3>, <T2|F_ov|T3> and of the real part of
    // their sum: `doubles`, `singles`, `fock`, `total`; one part or two.
    std::map<std::string, std::vector<std::string>> triples;
};

inline Real64 number(const std::string& word) {
    Real64 x = 0;
    const char* const end = word.data() + word.size();
    const auto [stop, status] = std::from_chars(word.data(), end, x);
    check(status == std::errc() && stop == end, "fixture: not a number: " + word);
    return x;
}

inline std::vector<Case> read_fixture(const std::string& path) {
    std::ifstream file(path);
    check(file.good(), "fixture: cannot read " + path);
    std::vector<Case> cases;
    std::string line;
    Index records = 0;
    bool open = false;
    while (std::getline(file, line)) {
        std::istringstream words(line);
        std::vector<std::string> w;
        for (std::string word; words >> word;) {
            w.push_back(word);
        }
        if (w.empty() || w[0].starts_with('#')) {
            continue;
        }
        const std::string kind = w[0];
        if (kind == "case") {
            check(!open && w.size() == 3 && (w[2] == "real" || w[2] == "complex"), "fixture: case");
            cases.push_back({});
            cases.back().name = w[1];
            cases.back().complex = w[2] == "complex";
            open = true;
            records = 1;
            continue;
        }
        check(open, "fixture: a record outside a case: " + line);
        Case& c = cases.back();
        if (kind == "end") {
            check(w.size() == 3 && w[1] == c.name && w[2] == std::to_string(records),
                  "fixture: end of " + c.name);
            open = false;
            continue;
        }
        ++records;
        const std::size_t parts = c.complex ? 2 : 1;
        const auto value = [&](std::size_t at) -> Number {
            check(w.size() == at + parts, "fixture: length of " + line);
            return Number(number(w[at]), c.complex ? number(w[at + 1]) : Real64(0));
        };
        const auto spin = [&](std::size_t at) {
            check(w.at(at) == "alpha" || w[at] == "beta", "fixture: spin in " + line);
            return Index{w[at] == "beta"};
        };
        const auto elements = [&](Case::Elements& to, std::size_t labels, std::size_t indices) {
            std::vector<Index> key;
            for (std::size_t i = 1; i <= labels; ++i) {
                key.push_back(spin(i));
            }
            for (std::size_t i = labels + 1; i <= labels + indices; ++i) {
                key.push_back(std::stoll(w.at(i)));
            }
            check(to.emplace(key, value(1 + labels + indices)).second, "fixture: twice: " + line);
        };
        if (kind == "space") {
            check(w.size() == 5, "fixture: space");
            c.spaces[static_cast<std::size_t>(spin(1))] = {std::stoll(w[2]), std::stoll(w[3]),
                                                           std::stoll(w[4])};
        } else if (kind == "nuclear") {
            c.nuclear = number(w.at(1));
        } else if (kind == "reference") {
            c.reference = number(w.at(1));
        } else if (kind == "energy") {
            c.energy = value(1);
        } else if (kind == "h") {
            elements(c.h, 1, 2);
        } else if (kind == "eri") {
            elements(c.eri, 2, 4);
        } else if (kind == "t1") {
            elements(c.t1, 1, 2);
        } else if (kind == "t2") {
            elements(c.t2, 2, 4);
        } else if (kind == "fock") {
            elements(c.fock, 1, 2);
        } else if (kind == "omega1") {
            elements(c.omega1, 1, 2);
        } else if (kind == "omega2") {
            elements(c.omega2, 2, 4);
        } else if (kind == "w" || kind == "u") {
            const std::size_t labels = w.size() - 7 - parts;
            check(labels == 1 || labels == 2, "fixture: length of " + line);
            std::vector<Index> key{spin(1), spin(1), spin(labels)};
            for (std::size_t i = labels + 1; i <= labels + 6; ++i) {
                key.push_back(std::stoll(w[i]));
            }
            check((kind == "w" ? c.w : c.u).emplace(key, value(labels + 7)).second,
                  "fixture: twice: " + line);
        } else if (kind == "numeric" && w.size() > 3 && w[1] == "triples") {
            check(c.triples.emplace(w[2], std::vector(w.begin() + 3, w.end())).second,
                  "fixture: twice: " + line);
        } else {
            check(kind == "seed" || kind == "provenance" || kind == "note" || kind == "numeric",
                  "fixture: unknown record " + kind);
        }
    }
    check(!open, "fixture: no end");
    return cases;
}

template <typename Scalar> Scalar to(const Number& x) {
    using Real = typename scalar_traits<Scalar>::real_type;
    if constexpr (scalar_traits<Scalar>::is_complex) {
        return {math::convert<Real>(x.real()), math::convert<Real>(x.imag())};
    } else {
        check(x.imag() == 0, "a complex number in a real case");
        return math::convert<Real>(x.real());
    }
}

inline Spin spin_of(Index s) { return s == 0 ? alpha : beta; }

// The orbitals 0 to n - 1 of a spin are the AO functions first, first + 1, ...
template <typename Scalar> struct Embedding {
    using Real = typename scalar_traits<Scalar>::real_type;
    Index n;
    std::array<Index, 2> first;
    linalg::Matrix<Scalar> h;
    linalg::Tensor4<Scalar> w;

    explicit Embedding(const Case& c)
        : n(c.spaces[0].n + c.spaces[1].n), first{0, c.spaces[0].n}, h(n, n), w(n, n, n, n) {
        const auto at = [this](Index s, Index p) -> Index {
            return first[static_cast<std::size_t>(s)] + p;
        };
        for (const auto& [k, x] : c.h) {
            h(at(k[0], k[1]), at(k[0], k[2])) = to<Scalar>(x);
        }
        for (const auto& [k, x] : c.eri) {
            const Index p = at(k[0], k[2]), q = at(k[0], k[3]);
            const Index r = at(k[1], k[4]), s = at(k[1], k[5]);
            w(p, q, r, s) = w(r, s, p, q) = to<Scalar>(x);
        }
    }
    std::span<const Scalar> eri() const { return {w.data(), static_cast<std::size_t>(w.size())}; }

    // The columns `from` to `from + count - 1` of a spin.
    linalg::Matrix<Scalar> columns(std::size_t s, Index from, Index count) const {
        linalg::Matrix<Scalar> m(n, count);
        for (Index p = 0; p < count; ++p) {
            m(first[s] + from + p, p) = Scalar(1);
        }
        return m;
    }
};

// C(nu, k) C*(mu, k) summed over the columns, added to d(nu, mu).
template <typename Scalar>
void add_density(const linalg::Matrix<Scalar>& c, linalg::Matrix<Scalar>& d) {
    for (Index mu = 0; mu < c.rows(); ++mu) {
        for (Index nu = 0; nu < c.rows(); ++nu) {
            for (Index k = 0; k < c.columns(); ++k) {
                d(nu, mu) += c(nu, k) * conjugate<Scalar>(c(mu, k));
            }
        }
    }
}

// L^dagger F R.
template <typename Scalar>
linalg::Matrix<Scalar> transformed(const linalg::Matrix<Scalar>& left,
                                   const linalg::Matrix<Scalar>& f,
                                   const linalg::Matrix<Scalar>& right) {
    linalg::Matrix<Scalar> half(f.rows(), right.columns()), out(left.columns(), right.columns());
    for (Index q = 0; q < right.columns(); ++q) {
        for (Index nu = 0; nu < f.columns(); ++nu) {
            for (Index mu = 0; mu < f.rows(); ++mu) {
                half(mu, q) += f(mu, nu) * right(nu, q);
            }
        }
        for (Index p = 0; p < left.columns(); ++p) {
            for (Index mu = 0; mu < f.rows(); ++mu) {
                out(p, q) += conjugate<Scalar>(left(mu, p)) * half(mu, q);
            }
        }
    }
    return out;
}

template <typename Scalar>
linalg::Matrix<Scalar> joined(const linalg::Matrix<Scalar>& a, const linalg::Matrix<Scalar>& b) {
    linalg::Matrix<Scalar> m(a.rows(), a.columns() + b.columns());
    for (Index i = 0; i < a.rows(); ++i) {
        for (Index p = 0; p < m.columns(); ++p) {
            m(i, p) = p < a.columns() ? a(i, p) : b(i, p - a.columns());
        }
    }
    return m;
}

// Fills f and the reference energy of CC-EQ-001 from the orbitals and the frozen
// densities; the reference energy as half the trace of (h + F) D over the spins.
template <typename Scalar>
void complete(ReferenceSpace<Scalar>& space, const linalg::Matrix<Scalar>& h,
              const ContractionBackend<Scalar>& backend,
              const typename scalar_traits<Scalar>::real_type& nuclear) {
    using Real = typename scalar_traits<Scalar>::real_type;
    std::array<linalg::Matrix<Scalar>, 2> d{space.spins[0].frozen_density.clone(),
                                            space.spins[1].frozen_density.clone()};
    add_density(space.spins[0].occupied, d[0]);
    add_density(space.spins[1].occupied, d[1]);
    const auto ao = fock_of<Scalar>(backend, d[0], d[1]);
    Scalar twice(0);
    for (std::size_t s = 0; s < 2; ++s) {
        auto& c = space.spins[s];
        const auto all = joined(c.occupied, c.virtuals);
        c.fock = transformed(all, ao[s], all);
        c.energies = linalg::Vector<Real>(all.columns());
        for (Index p = 0; p < all.columns(); ++p) {
            if constexpr (scalar_traits<Scalar>::is_complex) {
                c.energies(p) = c.fock(p, p).real();
            } else {
                c.energies(p) = c.fock(p, p);
            }
        }
        for (Index mu = 0; mu < h.rows(); ++mu) {
            for (Index nu = 0; nu < h.rows(); ++nu) {
                const Scalar sum = h(mu, nu) + ao[s](mu, nu);
                twice += sum * d[s](nu, mu);
            }
        }
    }
    if constexpr (scalar_traits<Scalar>::is_complex) {
        space.reference_energy = nuclear + twice.real() / Real(2);
    } else {
        space.reference_energy = nuclear + twice / Real(2);
    }
}

// The records t1, t2 or omega1, omega2 as amplitudes of the active orbitals.
template <typename Scalar>
Amplitudes<Scalar> amplitudes_of(const Case& c, const Case::Elements& singles,
                                 const Case::Elements& doubles) {
    Amplitudes<Scalar> t(c.spaces[0].active(), c.spaces[1].active());
    const auto hole_of = [&](Index s, Index i) -> Index {
        return i - c.spaces[static_cast<std::size_t>(s)].frozen;
    };
    const auto particle_of = [&](Index s, Index a) -> Index {
        return a - c.spaces[static_cast<std::size_t>(s)].occupied;
    };
    for (const auto& [k, x] : singles) {
        t.singles(spin_of(k[0]))(particle_of(k[0], k[2]), hole_of(k[0], k[1])) = to<Scalar>(x);
    }
    for (const auto& [k, x] : doubles) {
        const Index i = hole_of(k[0], k[2]), j = hole_of(k[1], k[3]);
        const Index a = particle_of(k[0], k[4]), b = particle_of(k[1], k[5]);
        auto& block = t.doubles(spin_of(k[0]), spin_of(k[1]));
        block(a, b, i, j) = to<Scalar>(x);
        if (k[0] == k[1]) {
            block(b, a, j, i) = to<Scalar>(x);
            block(b, a, i, j) = block(a, b, j, i) = to<Scalar>(-x);
        }
    }
    return t;
}

// Every element, in one order; action(what, x, y).
template <typename Scalar, typename Action>
void compare(const Amplitudes<Scalar>& a, const Amplitudes<Scalar>& b, Action&& action) {
    for (const Spin s : {alpha, beta}) {
        const auto &x = a.singles(s), &y = b.singles(s);
        check(x.rows() == y.rows() && x.columns() == y.columns(), "shape of the singles");
        for (Index i = 0; i < x.columns(); ++i) {
            for (Index p = 0; p < x.rows(); ++p) {
                action("omega1", x(p, i), y(p, i));
            }
        }
    }
    for (const auto& [s, u] :
         {std::pair{alpha, alpha}, std::pair{beta, beta}, std::pair{alpha, beta}}) {
        const auto &x = a.doubles(s, u), &y = b.doubles(s, u);
        check(x.size() == y.size(), "shape of the doubles");
        for (Index at = 0; at < x.size(); ++at) {
            action(s != u       ? "omega2 alpha beta"
                   : s == alpha ? "omega2 alpha alpha"
                                : "omega2 beta beta",
                   x.data()[at], y.data()[at]);
        }
    }
}
template <typename Scalar>
void identical(const Amplitudes<Scalar>& a, const Amplitudes<Scalar>& b, const std::string& what) {
    compare(a, b, [&](const char* block, const Scalar& x, const Scalar& y) {
        check(x == y, what + ": " + block);
    });
}

} // namespace mahoqc::cc::test

#endif
