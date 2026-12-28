#ifndef MAHOQC_SCF_GRADIENT_TESTS_CONTRACTION_MODEL_HPP
#define MAHOQC_SCF_GRADIENT_TESTS_CONTRACTION_MODEL_HPP

// The molecules and models of data/correlated-gradient.json, whose format is documented in
// tools/reference/mp2_gradient_contraction.py, joined with their records in the files of
// response_gradient. Every number is rounded once.

#include "contraction_budget.hpp"

#include "mahoqc/io/input.hpp"

#include <map>
#include <memory>

namespace mahoqc::scf_gradient::test {
using io::JsonValue;
using response_gradient::test::integer;
using response_gradient::test::member;
using response_gradient::test::number;
using response_gradient::test::triangle;
namespace response = response_gradient;

inline constexpr std::array<const char*, 11> element_symbols{"",  "H", "He", "Li", "Be", "B",
                                                             "C", "N", "O",  "F",  "Ne"};

// One list [x, y, z] for each nucleus.
template <RealScalar R> Matrix<R> term(const JsonValue& list) {
    return response_gradient::test::columns<R>(list, 3);
}
inline Table scale(const JsonValue& list) {
    const Matrix<Binary64> m = term<Binary64>(list);
    return table<Binary64>(m);
}

template <RealScalar R> struct FixtureMolecule {
    Index k;
    std::vector<Index> sizes, nuclei, first;
    system::Molecule<R> molecule;
    // For x, y, z: the derivative of (p|O|q) for the place of p.
    std::array<Matrix<R>, 3> overlap, kinetic, attraction;
    std::vector<std::array<Matrix<R>, 3>> centers;
    // For x, y, z and each of four places, over all ordered quartets.
    std::array<std::array<std::vector<R>, 4>, 3> repulsion;
    Matrix<R> nuclear;
    Table nuclear_scale;

    FixtureMolecule(const JsonValue& m, const R& unit)
        : k(integer(member(m, "functions"))),
          sizes(response_gradient::test::integers(member(m, "shells"))),
          nuclei(response_gradient::test::integers(member(m, "shell_nuclei"))), molecule(make(m)),
          nuclear(term<R>(member(m, "nuclear"))), nuclear_scale(scale(member(m, "nuclear_scale"))) {
        Index next = 0;
        for (const Index s : sizes) {
            first.push_back(next);
            next += s;
        }
        check(next == k, "fixture: functions of the shells");
        const auto value = [&](const JsonValue& x) -> R {
            return math::from_integer<R>(integer(x)) * unit;
        };
        const auto direction = [&](const char* key, std::size_t d) -> const auto& {
            return member(m, key).elements().at(d).elements();
        };
        const Index atoms = std::ssize(molecule.nuclei());
        centers.resize(at(atoms));
        for (std::size_t d = 0; d < 3; ++d) {
            for (auto* o : {&overlap[d], &kinetic[d], &attraction[d]})
                *o = Matrix<R>(k, k);
            std::size_t below = 0;
            for (Index p = 0; p < k; ++p)
                for (Index q = 0; q < p; ++q, ++below) {
                    overlap[d](p, q) = value(direction("overlap", d).at(below));
                    overlap[d](q, p) = -overlap[d](p, q);
                    kinetic[d](p, q) = value(direction("kinetic_energy", d).at(below));
                    kinetic[d](q, p) = -kinetic[d](p, q);
                }
            for (Index p = 0; p < k; ++p)
                for (Index q = 0; q < k; ++q)
                    attraction[d](p, q) =
                        value(direction("attraction", d).at(at(p)).elements().at(at(q)));
            Matrix<R> last(k, k);
            for (Index q = 0; q < k; ++q)
                for (Index p = 0; p < k; ++p)
                    last(p, q) = -(attraction[d](p, q) + attraction[d](q, p));
            for (std::size_t c = 0; c + 1 < at(atoms); ++c) {
                const auto& list =
                    member(m, "attraction_centers").elements().at(c).elements().at(d).elements();
                Matrix<R> x(k, k);
                std::size_t lower = 0;
                for (Index p = 0; p < k; ++p)
                    for (Index q = 0; q <= p; ++q)
                        x(p, q) = x(q, p) = value(list.at(lower++));
                for (Index q = 0; q < k; ++q)
                    for (Index p = 0; p < k; ++p)
                        last(p, q) -= x(p, q);
                centers[c][d] = std::move(x);
            }
            centers.back()[d] = std::move(last);

            for (auto& place : repulsion[d])
                place.resize(at(k * k * k * k));
            std::size_t entry = 0;
            const auto& list = direction("repulsion", d);
            for (Index p = 0; p < k; ++p)
                for (Index q = 0; q <= p; ++q)
                    for (Index r = 0; r <= p; ++r)
                        for (Index s = 0; s <= r; ++s) {
                            if (r * (r + 1) / 2 + s > p * (p + 1) / 2 + q)
                                continue;
                            std::array<R, 4> x{value(list.at(entry)), value(list.at(entry + 1)),
                                               value(list.at(entry + 2)), R(0)};
                            entry += 3;
                            x[3] = -(x[0] + x[1] + x[2]);
                            spread(d, {p, q, r, s}, x);
                        }
            check(entry == list.size() && below == direction("overlap", d).size(),
                  "fixture: number of derivative integrals");
        }
    }
    FixtureMolecule(const FixtureMolecule&) = delete;
    FixtureMolecule& operator=(const FixtureMolecule&) = delete;

    // The blocks of the shells before any addition over places; borrows this object.
    detail::BlockSource<R> source() const {
        detail::BlockSource<R> out;
        out.sizes = sizes;
        out.nuclei = nuclei;
        out.one_electron = [this](Index i, Index j) {
            integrals::OneElectronDerivativeBlock<R> block;
            for (auto [to, from] :
                 {std::pair{&block.overlap, &overlap}, std::pair{&block.kinetic_energy, &kinetic},
                  std::pair{&block.nuclear_attraction, &attraction}})
                for (const bool bra : {true, false})
                    for (std::size_t d = 0; d < 3; ++d)
                        pairs(i, j, [&](Index p, Index q) {
                            to->push_back(bra ? (*from)[d](p, q) : (*from)[d](q, p));
                        });
            return block;
        };
        out.attraction_center = [this](Index i, Index j, Index c) {
            std::vector<R> block;
            for (std::size_t d = 0; d < 3; ++d)
                pairs(i, j, [&](Index p, Index q) { block.push_back(centers[at(c)][d](p, q)); });
            return block;
        };
        out.repulsion = [this](Index i, Index j, Index l, Index o) {
            std::vector<R> block;
            for (std::size_t place = 0; place < 4; ++place)
                for (std::size_t d = 0; d < 3; ++d)
                    pairs(l, o, [&](Index r, Index s) {
                        pairs(i, j, [&](Index p, Index q) {
                            block.push_back(repulsion[d][place][at(p + k * (q + k * (r + k * s)))]);
                        });
                    });
            return block;
        };
        return out;
    }

  private:
    // Functions of two shells, the first index fastest.
    template <class Visit> void pairs(Index i, Index j, Visit&& visit) const {
        for (Index q = first[at(j)]; q < first[at(j)] + sizes[at(j)]; ++q)
            for (Index p = first[at(i)]; p < first[at(i)] + sizes[at(i)]; ++p)
                visit(p, q);
    }
    void spread(std::size_t d, const std::array<Index, 4>& f, const std::array<R, 4>& x) {
        for (int turn = 0; turn < 8; ++turn) {
            std::array<std::size_t, 4> places{0, 1, 2, 3}; // of the first integral
            if (turn & 1)
                std::swap(places[0], places[1]);
            if (turn & 2)
                std::swap(places[2], places[3]);
            if (turn & 4)
                places = {places[2], places[3], places[0], places[1]};
            const Index e =
                f[places[0]] + k * (f[places[1]] + k * (f[places[2]] + k * f[places[3]]));
            for (std::size_t to = 0; to < 4; ++to)
                repulsion[d][to][at(e)] = x[places[to]];
        }
    }
    static system::Molecule<R> make(const JsonValue& m) {
        io::SystemInput<R> input;
        input.geometry.unit = io::LengthUnit::bohr;
        Index charges = 0;
        const auto& list = member(m, "charges").elements();
        for (std::size_t a = 0; a < list.size(); ++a) {
            io::Atom<R> atom;
            const Index z = integer(list[a]);
            charges += z;
            atom.element = element_symbols.at(at(z));
            const auto x =
                response_gradient::test::numbers<R>(member(m, "positions").elements().at(a));
            atom.position = {x.at(0), x.at(1), x.at(2)};
            input.geometry.atoms.push_back(atom);
        }
        input.multiplicity = 1 + charges % 2; // nothing here depends on the electrons of it
        return system::make_molecule(input);
    }
};

// The files with their molecules.
template <RealScalar R> class Library {
  public:
    Library(const JsonValue& gradient, const JsonValue& closed, const JsonValue& open)
        : gradient_(gradient), sources_{{"response.json", &closed}, {"rohf-response.json", &open}} {
        const R unit = number<R>(member(gradient, "unit").string_value());
        for (const auto& m : member(gradient, "molecules").elements())
            molecules_.emplace(member(m, "name").string_value(),
                               std::make_unique<FixtureMolecule<R>>(m, unit));
    }
    const std::vector<JsonValue>& models() const { return member(gradient_, "models").elements(); }
    const JsonValue& model(std::string_view name) const {
        return response_gradient::test::named(gradient_, name);
    }
    const FixtureMolecule<R>& molecule(const JsonValue& m) const {
        return *molecules_.at(member(m, "molecule").string_value());
    }
    const JsonValue& source(const JsonValue& m) const {
        return response_gradient::test::named(*sources_.at(member(m, "source").string_value()),
                                              member(m, "name").string_value());
    }

  private:
    const JsonValue& gradient_;
    std::map<std::string, const JsonValue*> sources_;
    std::map<std::string, std::unique_ptr<FixtureMolecule<R>>> molecules_;
};

// A reference of posthf with the numbers of an input of the response.
template <RealScalar R>
posthf::SpinReference<R> reference_of(const response_gradient::test::Input<R>& x) {
    posthf::SpinReference<R> ref;
    ref.method = x.method;
    ref.spin_summed = x.spin_summed;
    for (const auto& s : x.spins) {
        posthf::SpinOrbitals<R> set;
        set.rotation = s.rotation.clone();
        set.coefficients = s.c.clone();
        set.energies = s.levels.clone();
        set.labels = s.labels;
        set.fock = s.fock.clone();
        set.density = s.density.clone();
        set.fock_ao = s.fock_ao.clone();
        set.occupied = s.occupied;
        set.frozen = s.frozen;
        set.active = s.active;
        ref.spins.push_back(std::move(set));
    }
    if (x.method == scf::Method::rohf)
        ref.common = {x.common.c.clone(), x.common.labels, x.common.closed, x.common.open,
                      x.common.virtuals};
    ref.measured.gap = x.gap;
    ref.measured.orbital_gradient = x.orbital_gradient;
    return ref;
}

// A block of zeros of the extents that `reference` asks for, and whatever `set` writes there.
template <RealScalar R>
posthf::Mp2Densities<R> empty_amplitudes(const posthf::SpinReference<R>& reference,
                                         posthf::KeptAmplitudes kept) {
    posthf::Mp2Densities<R> out;
    out.spin_summed = reference.spin_summed;
    out.kept = kept;
    const auto add = [&](const auto& s, const auto& t) {
        const auto holes = [&](const auto& x) -> Index {
            return kept == posthf::KeptAmplitudes::occupied ? x.occupied : std::ssize(x.active);
        };
        posthf::AmplitudeBlock<R> block;
        block.extents = {holes(s), s.coefficients.columns() - s.occupied, holes(t),
                         t.coefficients.columns() - t.occupied};
        block.values =
            Vector<R>(block.extents[0] * block.extents[1] * block.extents[2] * block.extents[3]);
        out.amplitudes.push_back(std::move(block));
    };
    for (const auto& s : reference.spins)
        add(s, s);
    if (!reference.spin_summed)
        add(reference.spins[0], reference.spins[1]);
    return out;
}
// The amplitudes of the file, [i, j, a, b, x] with the columns of the own spin.
template <RealScalar R>
posthf::Mp2Densities<R> amplitudes_of(const JsonValue& model,
                                      const posthf::SpinReference<R>& reference,
                                      posthf::KeptAmplitudes kept) {
    posthf::Mp2Densities<R> out = empty_amplitudes(reference, kept);
    const auto fill = [&](const char* key, std::size_t number_of, std::size_t first,
                          std::size_t second) -> void {
        const auto &s = reference.spins[first], &t = reference.spins[second];
        posthf::AmplitudeBlock<R>& block = out.amplitudes[number_of];
        const auto hole = [&](const auto& set, Index i) -> Index {
            const auto place = std::ranges::lower_bound(set.active, i);
            check(place != set.active.end() && *place == i, "fixture: a hole that is not active");
            return kept == posthf::KeptAmplitudes::occupied ? i : place - set.active.begin();
        };
        const auto put = [&](Index i, Index a, Index j, Index b, const R& x) {
            block.values(i + block.extents[0] *
                                 (a + block.extents[1] * (j + block.extents[2] * b))) = x;
        };
        for (const auto& entry : member(member(model, "amplitudes"), key).elements()) {
            const auto& e = entry.elements();
            const Index i = hole(s, integer(e.at(0))), j = hole(t, integer(e.at(1))),
                        a = integer(e.at(2)) - s.occupied, b = integer(e.at(3)) - t.occupied;
            const R x = number<R>(e.at(4).string_value());
            put(i, a, j, b, x);
            if (first == second && !reference.spin_summed) { // listed for i < j, a < b
                put(j, a, i, b, R(-x));
                put(i, b, j, a, R(-x));
                put(j, b, i, a, x);
            }
        }
    };
    if (reference.spin_summed) {
        fill("alpha_beta", 0, 0, 0);
        return out;
    }
    fill("alpha_alpha", 0, 0, 0);
    fill("beta_beta", 1, 1, 1);
    fill("alpha_beta", 2, 0, 1);
    return out;
}

} // namespace mahoqc::scf_gradient::test

#endif
