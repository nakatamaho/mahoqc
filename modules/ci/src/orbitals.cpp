#include "mahoqc/ci/orbitals.hpp"
#include "generators.hpp"

#include <tuple>
#include <type_traits>

namespace mahoqc::ci {
namespace {
using detail::consistent;
using linalg::Matrix;
using enum linalg::Transpose;

std::size_t slot(Index i) { return static_cast<std::size_t>(i); }

struct Window {
    Index first, end;
    const char* lower_key;
};

// CI-EQ-001. Work with exclusive ends in class order, before any gathering.
Window window(const OrbitalSelection& request, Index closed, Index occupied, Index n) {
    if (request.model == Model::casci) {
        if (request.frozen_core)
            throw Error(ErrorKind::invalid_input, "CASCI does not take frozen_core",
                        "ci.frozen_core");
        const Index electrons = closed + occupied;
        const Index active = request.active_electrons.value_or(-1);
        if (active < occupied - closed || active > electrons || (electrons - active) % 2 != 0)
            throw Error(ErrorKind::invalid_input, "CASCI requires an integral closed inactive set",
                        "ci.active_electrons");
        const Index first = (electrons - active) / 2;
        const Index count = request.active_orbitals.value_or(-1);
        if (count < occupied - first || count > n - first)
            throw Error(ErrorKind::invalid_input, "CASCI orbital count outside available range",
                        "ci.active_orbitals");
        return {first, first + count, "ci.active_electrons"};
    }
    if (request.active_electrons || request.active_orbitals)
        throw Error(ErrorKind::invalid_input, "Active counts require CASCI",
                    request.active_electrons ? "ci.active_electrons" : "ci.active_orbitals");
    const Index first = request.frozen_core.value_or(0);
    if (first < 0 || first > closed)
        throw Error(ErrorKind::invalid_input, "Only closed orbitals may be frozen",
                    "ci.frozen_core");
    return {first, n, "ci.frozen_core"};
}

template <RealScalar R>
void levels(const scf::ScfResult<R>& s, const ReferenceSymmetry<R>* sym, OrbitalPartition<R>& out) {
    const Index n = s.coefficients.columns();
    const auto occupation = [&](Index i) {
        return i < s.n_beta    ? OrbitalClass::closed
               : i < s.n_alpha ? OrbitalClass::open
                               : OrbitalClass::virtual_orbital;
    };
    const auto& labels = s.labels[0];
    std::vector<bool> seen(slot(n));
    for (Index i = 0; i < n;) {
        Index d = 1;
        scf::OrbitalLabel source{0, i, 0};
        if (sym) {
            source = labels[slot(i)];
            consistent(source.species < sym->adapted.blocks.size());
            const auto& block = sym->adapted.blocks[source.species];
            d = block.dimension;
            consistent(d > 0 && d <= n - i && block.offset >= 0 && block.offset < n &&
                       source.copy >= 0 && source.copy < block.copies &&
                       source.copy < n - block.offset);
            const std::size_t id = slot(block.offset + source.copy);
            consistent(!seen[id]);
            seen[id] = true;
            for (Index j = 0; j < d; ++j) {
                const scf::OrbitalLabel& row = labels[slot(i + j)];
                consistent(row.species == source.species && row.copy == source.copy &&
                           row.row == j && occupation(i + j) == occupation(i) &&
                           s.orbital_energies(i + j) == s.orbital_energies(i));
            }
        }
        out.levels.push_back({i,
                              source,
                              symmetry::FiniteSpecies{0},
                              occupation(i),
                              s.orbital_energies(i),
                              Matrix<R>(d, d),
                              {},
                              {}});
        if (sym)
            out.levels.back().descriptor = sym->adapted.blocks[source.species].descriptor;
        i += d;
    }
    auto key = [](const auto& l) {
        return std::tie(l.occupation, l.energy, l.source.species, l.source.copy, l.original);
    };
    std::sort(out.levels.begin(), out.levels.end(),
              [&](const auto& a, const auto& b) { return key(a) < key(b); });
}

template <RealScalar R> void cut(const OrbitalPartition<R>& out, Index at, const char* key) {
    Index start = 0;
    const OrbitalLevel<R>* previous = nullptr;
    for (const auto& level : out.levels) {
        if (start == at) {
            consistent(previous && previous->occupation == level.occupation);
            const R gap = level.energy - previous->energy;
            detail::finite(gap, "orbital cut gap");
            if (gap <= out.gap)
                throw Error(ErrorKind::invalid_input,
                            "Orbital cut gap=" + format_decimal(gap) + " must exceed " +
                                format_decimal(out.gap),
                            key);
            return;
        }
        start += level.rotation.columns();
        if (start > at)
            throw Error(ErrorKind::invalid_input, "Orbital cut splits a symmetry level", key);
        previous = &level;
    }
    consistent(false);
}

// DET-EQ-005. A sign species has a single, one-dimensional member. Its
// matrices are indexed by operation, unlike its class-ordered characters.
template <RealScalar R>
void catalogue(const symmetry::PointGroup<R>& parent, const symmetry::SpeciesSet<R>& set,
               OrbitalPartition<R>& out) {
    const auto& h = out.blocking;
    consistent(h.generators.size() <= 3 &&
               set.species.size() == (std::size_t{1} << h.generators.size()));
    for (Index g : h.generators) {
        if (parent.continuous) {
            out.parent_generators.push_back(g);
        } else {
            const auto& op = h.operations[slot(g)];
            const auto match = std::find_if(
                parent.operations.begin(), parent.operations.end(), [&](const auto& x) {
                    return x.matrix == op.matrix && x.permutation == op.permutation;
                });
            consistent(match != parent.operations.end());
            out.parent_generators.push_back(match - parent.operations.begin());
        }
    }
    std::vector<bool> used(set.species.size());
    for (const auto& species : set.species) {
        consistent(species.dimension == 1 && species.members.size() == 1);
        LabelCode code = 0;
        for (std::size_t j = 0; j < h.generators.size(); ++j) {
            const auto& sign = species.members.front().matrices[slot(h.generators[j])];
            if (sign.real < 0)
                code |= LabelCode{1} << j;
        }
        consistent(!used[code]);
        used[code] = true;
        out.catalogue.push_back({species.label, code});
    }
}

// Restrict one complete parent copy to H. The adapted AO columns are
// S-orthonormal; each Y^T Y is a projector in the source row space.
template <RealScalar R>
void restrict_level(OrbitalLevel<R>& level, const symmetry::Adaptation<R>& h,
                    const std::vector<BlockingLabel>& labels, const Matrix<R>& sc, const R& gate) {
    const Index d = level.rotation.columns();
    const auto columns = sc.block(0, level.original, sc.rows(), d);
    Index count = 0;
    for (std::size_t t = 0; t < labels.size(); ++t) {
        const auto& b = h.blocks[t];
        if (!b.copies)
            continue;
        Matrix<R> y(b.copies, d), gram(d, d);
        const auto basis = h.coefficients.block(0, b.offset, sc.rows(), b.copies);
        linalg::multiply(transpose, none, R(1), basis, columns, R(0), y);
        linalg::multiply(transpose, none, R(1), y, y, R(0), gram);
        linalg::Vector<R> values(d);
        linalg::symmetric_eigen(gram.view(), values.view());
        for (Index j = 0; j < d; ++j) {
            detail::finite(values(j), "level projector eigenvalue");
            if (math::abs(values(j)) <= gate)
                continue;
            if (math::abs<R>(values(j) - 1) > gate)
                throw Error(ErrorKind::numerical_failure,
                            "ci: level " + std::to_string(level.original) +
                                " projector eigenvalue=" + format_decimal(values(j)) +
                                " gate=" + format_decimal(gate));
            if (count < d) {
                Index pivot = 0;
                for (Index i = 1; i < d; ++i)
                    if (math::abs(gram(i, j)) > math::abs(gram(pivot, j)))
                        pivot = i;
                for (Index i = 0; i < d; ++i)
                    level.rotation(i, count) = gram(pivot, j) < 0 ? -gram(i, j) : gram(i, j);
                level.labels.push_back(labels[t].code);
            }
            ++count;
        }
    }
    if (count != d)
        throw Error(ErrorKind::numerical_failure,
                    "ci: level " + std::to_string(level.original) + " projector multiplicity=" +
                        std::to_string(count) + " expected " + std::to_string(d));
}

template <RealScalar R>
void readapt(const ReferenceSymmetry<R>& sym, const Matrix<R>& c, OrbitalPartition<R>& out) {
    out.blocking = symmetry::aufbau_subgroup(sym.group);
    const auto set = symmetry::decompose(out.blocking);
    catalogue(sym.group, set, out);
    const auto h = symmetry::adapt(out.blocking, set, sym.basis, sym.overlap, sym.adapted.frame,
                                   symmetry::FrameMode::fixed);
    consistent(h.blocks.size() == out.catalogue.size());
    Matrix<R> sc(c.rows(), c.columns());
    linalg::multiply(none, none, R(1), sym.overlap, c, R(0), sc);
    const R gate = detail::allowance<R>(2 * c.columns());
    for (auto& level : out.levels)
        restrict_level(level, h, out.catalogue, sc, gate);
}
} // namespace

template <RealScalar R>
OrbitalPartition<R>
partition_orbitals(const scf::ScfProblem<R>& p, const scf::ScfOptions<R>& options,
                   const scf::ScfResult<R>& s, const OrbitalSelection& selection,
                   const ReferenceSymmetry<R>* sym) {
    OrbitalPartition<R> out;
    out.model = selection.model;
    detail::check_reference(p, options, s, sym, out);
    const auto& c = s.coefficients;
    const auto [first, end, key] = window(selection, p.n_beta, p.n_alpha, c.columns());
    levels(s, sym, out);
    if (first > 0 && first < p.n_beta)
        cut(out, first, key);
    if (end > p.n_alpha && end < c.columns())
        cut(out, end, "ci.active_orbitals");
    if (sym) {
        readapt(*sym, c, out);
    } else {
        out.blocking.name = "C1";
        out.catalogue.push_back({"R1.1", 0});
        for (auto& level : out.levels) {
            level.rotation(0, 0) = 1;
            level.labels.push_back(0);
        }
    }
    out.active_electrons = p.n_alpha + p.n_beta - 2 * first;
    out.secondary = c.columns() - end;
    out.inactive = Matrix<R>(c.rows(), first);
    out.active = Matrix<R>(c.rows(), end - first);
    Index start = 0;
    for (auto& level : out.levels) {
        if (start == end)
            break;
        const Index d = level.rotation.columns();
        const bool frozen = start < first;
        if (frozen) {
            for (Index j = 0; j < d; ++j)
                out.inactive_ids.push_back(level.original + j);
        } else {
            level.active_column = start - first;
        }
        linalg::MatrixView<R> target = frozen ? out.inactive.block(0, start, c.rows(), d)
                                              : out.active.block(0, start - first, c.rows(), d);
        linalg::multiply(none, none, R(1), c.block(0, level.original, c.rows(), d), level.rotation,
                         R(0), target);
        start += d;
    }
    if (sym && sym->group.continuous)
        out.angular = detail::generators(*sym, out);
    return out;
}

template <RealScalar R> ActiveOrbitals OrbitalPartition<R>::active_orbitals() const {
    ActiveOrbitals result;
    for (const auto& label : catalogue)
        result.label_order.push_back(label.code);
    result.classes.resize(slot(active.columns()));
    result.labels.resize(slot(active.columns()));
    const bool truncated = model == Model::cis || model == Model::cisd;
    for (const auto& level : levels) {
        if (!level.active_column)
            continue;
        const std::size_t first = slot(*level.active_column);
        consistent(first <= result.labels.size() &&
                   level.labels.size() <= result.labels.size() - first);
        for (std::size_t j = 0; j < level.labels.size(); ++j) {
            result.classes[first + j] = truncated ? level.occupation : OrbitalClass::active;
            result.labels[first + j] = level.labels[j];
        }
    }
    return result;
}

#define MAHOQC_CI_PARTITION(R)                                                                     \
    template struct OrbitalPartition<R>;                                                           \
    template OrbitalPartition<R> partition_orbitals<R>(                                            \
        const scf::ScfProblem<R>&, const scf::ScfOptions<R>&, const scf::ScfResult<R>&,            \
        const OrbitalSelection&, const ReferenceSymmetry<R>*)
MAHOQC_CI_PARTITION(std::type_identity_t<Binary32>);
MAHOQC_CI_PARTITION(std::type_identity_t<Binary64>);
#if defined(MAHOQC_ENABLE_BINARY128)
MAHOQC_CI_PARTITION(std::type_identity_t<Binary128>);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
MAHOQC_CI_PARTITION(std::type_identity_t<MultiPrecision>);
#endif
#undef MAHOQC_CI_PARTITION
} // namespace mahoqc::ci
