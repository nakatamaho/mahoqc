// The response of RHF and UHF for a density correction with elements between occupied and virtual
// orbitals, as coupled cluster hands it over, against a dense solution of RSP-EQ-028 to RSP-EQ-030;
// RSP-EQ-127 and RSP-EQ-129. Models of the fixture of M10 with a block added. Plan:
// docs/verification/cc-gradients.md, "Part D"; budgets: mp2-gradients.md, "Budgets of part B".
#include "comparison.hpp"
#include "model.hpp"

#include "mahoqc/core/numerical_context.hpp"

#include <iostream>

namespace {
using namespace mahoqc;
using namespace mahoqc::response_gradient;
using namespace mahoqc::response_gradient::test;

// Without a pattern and exact in every type.
template <RealScalar R> void add_block(Model<R>& m) {
    Index turn = 0;
    for (SpinData<R>& s : m.spins)
        for (const Index i : s.active)
            for (Index a = s.occupied; a < m.n; ++a, ++turn)
                s.correction(a, i) = s.correction(i, a) =
                    R(static_cast<int>((5 * turn + 3) % 11) - 4) / R(16);
}

// z and D of a run, and the limits of both.
template <RealScalar R> struct Solved {
    ResponseOrbitals<R> orbitals;
    CorrelationDensities<R> densities;
    scf::ScfProblem<R> problem;
    RelaxedDensities<R> x;
    Equation<R> equation;
    Dense<Guard<R>> dense;
    Vector<R> z;
    ScaleSet own, factor;
    R sigma, dz;

    Solved(const Model<R>& m, const R& inverse_norm)
        : orbitals(m.orbitals()), densities(m.densities()), problem(m.problem()), x(m.run()),
          equation(orbitals, densities, problem, m.options.compensated),
          dense(orbitals, densities, problem), z(solution(orbitals, x)) {
        Index next = 0;
        for (std::size_t s = 0; s < m.spins.size(); ++s)
            for (Index i = 0; i < m.spins[s].occupied; ++i)
                for (Index a = m.spins[s].occupied; a < m.n; ++a)
                    z(next++) -= m.spins[s].correction(a, i);
        const Propagation budget(orbitals, densities, problem, math::convert<Binary64>(m.condition),
                                 epsilon64<R>());
        check(budget.gap() && budget.usable(), m.name + ": no scales");
        std::vector<Binary64> narrow;
        for (Index i = 0; i < z.size(); ++i)
            narrow.push_back(math::convert<Binary64>(z(i)));
        own = budget.scales(narrow);
        factor = budget.factors(narrow);
        const R e = scalar_traits<R>::epsilon();
        // z is read from D, with the rounding of one sum and one difference.
        R block(0);
        for (const auto& s : m.spins)
            for (Index q = 0; q < m.n; ++q)
                for (Index p = 0; p < m.n; ++p)
                    block = math::max(block, R(math::abs(s.correction(p, q))));
        const R read = R(2) * e * (block + x.response.largest_multiplier);
        sigma = residual(dense, equation.right_hand_side(), z);
        dz = inverse_norm *
                 (sigma + e * (R(convert<R>(largest(own.right_hand_side))) +
                               convert<R>(own.matrix_norm) * x.response.largest_multiplier)) +
             read;
    }
    Matrix<R> limit(const Table& a, const Table& b) const {
        return Budget<R>(own, factor).matrix(a, b, dz);
    }
};

template <RealScalar R> class Block {
  public:
    void model(const JsonValue& json) {
        Model<R> m(json), plain(json);
        const std::string& name = m.name;
        if (m.method == scf::Method::rohf ||
            member(member(json, "scales"), "wider").is_null()) // nothing to solve
            return;
        add_block(m);
        if (std::ranges::all_of(m.spins, [&](const auto& s) -> bool {
                return s.active.empty() || s.occupied == m.n;
            }))
            return; // no active orbital has an element there
        const R norm = number<R>(member(member(json, "response"), "inverse_norm").string_value());
        for (const bool compensated : {false, true}) {
            m.options.compensated = compensated;
            const Solved<R> s(m, norm);
            against_dense(m, s, name);
            asymmetric(m, s, name);
            if (m.stationary && m.exact)
                without_block(plain, s, norm, name);
        }
        ++count_;
    }
    void finish(std::size_t parts) {
        shares_.print("block");
        check(parts == 1 ? count_ >= 20 && moved_ > 0 : count_ > 0,
              "models of the response with a block");
        std::cout << count_ << " models\n";
    }

  private:
    void against_dense(const Model<R>& m, const Solved<R>& s, const std::string& name) {
        using G = Guard<R>;
        const R e = scalar_traits<R>::epsilon();
        const Vector<R>& y = s.equation.right_hand_side();
        const Index size = y.size();
        check(s.dense.size == size, name + ": unknowns");
        for (std::size_t set = 0; set < m.spins.size(); ++set) {
            std::size_t next = 0;
            for (const Index f : m.spins[set].frozen)
                for (const Index i : m.spins[set].active) {
                    std::size_t before = 0;
                    for (std::size_t t = 0; t < set; ++t)
                        before += m.spins[t].frozen.size() * m.spins[t].active.size();
                    const R wanted = convert<R>(s.dense.fixed[set](f, i).rounded());
                    check(s.x.relaxed[set](f, i) == s.x.relaxed[set](i, f),
                          name + ": D_mi is not symmetric");
                    shares_.at_most("D_mi", R(s.x.relaxed[set](f, i) - wanted),
                                    R(e * convert<R>(s.own.core_multipliers[before + next++])),
                                    name);
                }
        }
        if (size == 0)
            return;
        const auto inverse = s.dense.inverse();
        std::vector<Twofold<G>> z(at(size));
        for (Index r = 0; r < size; ++r) {
            shares_.at_most("y", R(y(r) - convert<R>(s.dense.y[at(r)].rounded())),
                            R(e * convert<R>(s.own.right_hand_side[at(r)])), name);
            for (Index c = 0; c < size; ++c)
                z[at(r)] += inverse(r, c) * s.dense.y[at(c)];
        }
        R correction(0);
        std::vector<Matrix<R>> d;
        Index next = 0;
        for (std::size_t set = 0; set < m.spins.size(); ++set) {
            const SpinData<R>& spin = m.spins[set];
            Matrix<R> one(m.n, m.n);
            for (Index q = 0; q < m.n; ++q)
                for (Index p = 0; p < m.n; ++p)
                    one(p, q) = convert<R>(s.dense.fixed[set](p, q).rounded());
            for (Index i = 0; i < spin.occupied; ++i)
                for (Index a = spin.occupied; a < m.n; ++a, ++next) {
                    const R wanted = convert<R>(z[at(next)].rounded());
                    shares_.at_most("z", R(s.z(next) - wanted), s.dz, name);
                    correction += R(2) * wanted * spin.fock(a, i);
                    one(a, i) = one(i, a) = spin.correction(a, i) + wanted; // added
                }
            shares_.matrices("D", s.x.relaxed_ao[set],
                             sums(spin.c, sums(one, posthf::test::transposed(spin.c))),
                             s.limit(s.own.relaxed[set], s.factor.relaxed[set]), R(1), name);
        }
        // z alone, without the block.
        shares_.at_most(
            "E_rc-E_raw", R(s.x.energy_correction - correction),
            Budget<R>(s.own, s.factor).element(s.own.correction, s.factor.correction, s.dz), name);
        moved_ += correction != R(0);
    }

    // RSP-EQ-129 between the spaces for every model; inside them MPG-EQ-005 is needed, which the
    // added block keeps at a stationary determinant only.
    void asymmetric(const Model<R>& m, const Solved<R>& s, const std::string& name) {
        const Index size = s.z.size();
        Vector<R> rest(size);
        s.equation.apply(s.z, rest);
        for (Index i = 0; i < size; ++i)
            rest(i) = s.equation.right_hand_side()(i) - rest(i);
        std::vector<Matrix<R>> whole;
        const auto again = s.equation.relax(s.z, rest, m.n < m.k, &whole);
        const R spins(m.spin_summed ? 2 : 1);
        Index next = 0;
        R most(0);
        for (std::size_t set = 0; set < whole.size(); ++set) {
            const SpinData<R>& spin = m.spins[set];
            const Index o = spin.occupied, v = m.n - o;
            const Matrix<R> limit = s.limit(s.own.asymmetry[set], s.factor.asymmetry[set]);
            for (Index i = 0; i < o; ++i)
                for (Index a = o; a < m.n; ++a)
                    shares_.at_most(
                        "X-X^T",
                        R(whole[set](a, i) - whole[set](i, a) -
                          R(2) * (spins * spin.fock(a, i) - rest(next + a - o + v * i))),
                        R(limit(a, i) + limit(i, a)), name);
            next += o * v;
            for (Index q = 0; q < m.n; ++q)
                for (Index p = 0; p < m.n; ++p)
                    most = math::max(most, limit(p, q));
        }
        if (m.stationary)
            shares_.at_most("defect", again.measured.asymmetry_defect, R(R(2) * most), name);
    }

    // RSP-EQ-127: at a stationary determinant D does not depend on the block, but z does.
    void without_block(Model<R>& plain, const Solved<R>& s, const R& norm,
                       const std::string& name) {
        const Solved<R> other(plain, norm);
        check(!other.dense.mixed && s.dense.mixed, name + ": the block of the model");
        for (std::size_t set = 0; set < s.x.relaxed.size(); ++set) {
            Matrix<R> limit = s.limit(s.own.relaxed[set], s.factor.relaxed[set]);
            add(limit, other.limit(other.own.relaxed[set], other.factor.relaxed[set]));
            shares_.matrices("without the block", s.x.relaxed_ao[set], other.x.relaxed_ao[set],
                             limit, R(1), name);
        }
        Matrix<R> limit = s.limit(s.own.energy_weighted, s.factor.energy_weighted);
        add(limit, other.limit(other.own.energy_weighted, other.factor.energy_weighted));
        shares_.matrices("without the block", s.x.energy_weighted, other.x.energy_weighted, limit,
                         R(1), name + ": Omega");
        R apart(0);
        for (Index i = 0; i < s.z.size(); ++i)
            apart = math::max(apart, R(math::abs(R(s.z(i) - other.z(i)))));
        check(s.z.size() == 0 || apart > R(1) / R(32), name + ": the same multipliers");
    }

    posthf::test::Shares<R> shares_;
    int count_ = 0, moved_ = 0;
};

// One of `parts` parts of the models, for the time of one test.
template <RealScalar R> void run(const JsonValue& file, std::size_t part, std::size_t parts) {
    Block<R> block;
    const auto& models = member(file, "models").elements();
    for (std::size_t i = part; i < models.size(); i += parts)
        block.model(models[i]);
    block.finish(parts);
}
} // namespace

// Usage: test_response_block FIXTURE binary32|binary64|binary128|mpfr [PART PARTS]
int main(int argc, char** argv) {
    try {
        check(argc == 3 || argc == 5, "wrong arguments");
        const std::size_t part = argc == 5 ? std::stoul(argv[3]) : 0,
                          parts = argc == 5 ? std::stoul(argv[4]) : 1;
        check(part < parts, "wrong arguments");
        establish_numerical_context({.mpfr_precision_bits = 256});
        const std::string_view type = argv[2];
        const JsonValue file = io::read_json_file(argv[1]);
        if (type == "binary32")
            run<Binary32>(file, part, parts);
        else if (type == "binary64")
            run<Binary64>(file, part, parts);
#if defined(MAHOQC_ENABLE_BINARY128)
        else if (type == "binary128")
            run<Binary128>(file, part, parts);
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        else if (type == "mpfr")
            run<MultiPrecision>(file, part, parts);
#endif
        else
            check(false, "wrong arguments");
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
