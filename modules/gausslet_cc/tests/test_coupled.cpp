#include "mahoqc/gausslet_cc/outside.hpp"
#include "mahoqc/scf/scf.hpp"
#include "space_probe.hpp"

#include <type_traits>

// Probe of coupled cluster with gausslets (G6, part A): the commands of the probe of gausslet_mp2
// for references and spaces, and those here for the space that is present there. It writes numbers
// of production only. tools/symbolic/cc_gausslet.py owns every expected value.

namespace {
using namespace mahoqc;
using namespace mahoqc::gausslet_cc;
using namespace mahoqc::gausslet_mp2::testing;

// No view on what ends with the statement.
template <class A, class B, class C, class D>
concept Views = std::is_constructible_v<WholeResidual<Binary64, Binary64>, A, B, C, D>;
using R = const Reference<Binary64, Binary64>;
using X = const VirtualSpace<Binary64, Binary64>;
using T = const cc::Amplitudes<Binary64>;
using I = const std::vector<linalg::Matrix<Binary64>>;
static_assert(Views<R&, X&, T&, I&> && !Views<R, X&, T&, I&> && !Views<R&, X, T&, I&> &&
              !Views<R&, X&, T, I&> && !Views<R&, X&, T&, I>);

template <RealScalar Real, RealScalar Work> class CoupledProbe final : public Probe<Real, Work> {
    using Base = Probe<Real, Work>;
    using Matrix = linalg::Matrix<Real>;
    using Vector = linalg::Vector<Real>;
    using Base::factors_;
    using Base::reference;
    using Base::space_;

    // Of the determinant; only the total energies of `cc` contain it.
    static Real determinant() { return Real(-3); }

    ActiveRequest<Real> request(bool triples) const {
        ActiveRequest<Real> result{triples, {}};
        result.solver.memory_limit = Index(1) << 34;
        result.solver.residual = cc::default_residual<Real>(reference().occupied() + space_.size());
        return result;
    }
    Index size() const { return reference().occupied() + space_.size(); }
    ActiveHamiltonian<Real> packed() const {
        return gausslet_mp2::active_hamiltonian(reference(), space_);
    }

    void put_solution() const {
        const auto& t = solution_->ccsd.amplitudes;
        std::cout << ' ' << space_.size() << ' ' << reference().occupied();
        put(t.singles(cc::Spin::alpha));
        const Index n = reference().occupied();
        for (Index j = 0; j < n; ++j)
            for (Index i = 0; i < n; ++i) {
                const auto x = gausslet_cc::detail::doubles(t, i, j);
                for (Index b = 0; b < x.columns(); ++b)
                    put(x.column(b));
            }
        for (const Matrix& x : solution_->inside)
            put(x);
    }

    void solve(const std::string& name) {
        const bool triples = count(0, 1) == 1;
        residual_.reset();
        solution_ = solve_active<Real, Work>(reference(), space_, packed(), determinant(),
                                             request(triples));
        std::cout << name;
        const auto& energy = solution_->ccsd.energy;
        for (const Real& x :
             {energy.singles, energy.same_spin, energy.opposite_spin, solution_->correlation(),
              solution_->t1_diagnostic,
              solution_->triples ? solution_->triples->correction : Real(0),
              solution_->ccsd.history.back().residual, request(false).solver.residual})
            put(x);
        std::cout << ' ' << solution_->ccsd.history.size() << ' ' << solution_->triples.has_value();
        put_solution();
    }

    // Other amplitudes: singles, then the doubles of the pairs i <= j, column by column.
    void replace() {
        residual_.reset();
        const Index n = reference().occupied(), m = space_.size();
        auto& t = solution_->ccsd.amplitudes;
        for (Index i = 0; i < n; ++i)
            for (Index a = 0; a < m; ++a)
                t.singles(cc::Spin::alpha)(a, i) = number<Real>();
        for (Index j = 0; j < n; ++j)
            for (Index i = 0; i <= j; ++i)
                for (Index b = 0; b < m; ++b)
                    for (Index a = 0; a < m; ++a) {
                        const Real x = number<Real>();
                        t.pair(cc::Spin::alpha, cc::Spin::beta, i, j)(a, b) = x;
                        t.pair(cc::Spin::alpha, cc::Spin::beta, j, i)(b, a) = x;
                    }
        const ActiveTensor<Real> arrays = unpacked(packed(), size());
        solution_->inside =
            inside_part(active_reference(reference(), space_, arrays, determinant()), arrays, t);
        put_solution();
    }

    WholeResidual<Real, Work>& residual() {
        if (!residual_)
            residual_.emplace(reference(), space_, solution_->ccsd.amplitudes, solution_->inside);
        return *residual_;
    }
    gausslet_mp2::PairImages<Real> images(const Vector& z, const Real& theta) override {
        return coupled_ ? this->step().step_of(z.view(), residual()) : Base::images(z, theta);
    }

    static void put_singles(const SinglesEnergy<Real>& x) {
        put(x.energy);
        put(x.error);
        for (const auto& i : x.orbitals) {
            std::cout << ' ' << i.iterations;
            put(i.residual);
            put(i.residual_limit);
        }
    }
    static void put_ratio(const StepRatio<Real>& x) {
        for (const Real& v : {x.theta, x.theta_second, x.value, x.deviation, x.lowering,
                              x.lowering_second, x.inside.value, x.inside.limit})
            put(v);
        for (const auto* list : {&x.lengths, &x.samples}) {
            std::cout << ' ' << list->size();
            for (const auto& s : *list) {
                Base::put_sample(s.coupled);
                Base::put_sample(s.second);
            }
        }
    }

    // CCSD on the orbitals that `scf` finds in the space of the active functions.
    void put_second_way() const {
        const Index n = reference().occupied();
        const ActiveTensor<Real> arrays = unpacked(packed(), size());
        const Index m = arrays.size();
        Matrix unit(m, m), zero(m, m);
        for (Index p = 0; p < m; ++p)
            unit(p, p) = Real(1);
        const scf::ScfProblem<Real> problem{unit.view(),
                                            arrays.one_body.view(),
                                            std::as_const(zero).view(),
                                            std::span<const Real>(arrays.two_body),
                                            {m, m, m, m},
                                            n,
                                            n,
                                            Real(0)};
        const auto options = scf::default_options<Real>();
        scf::ScfGuess<Real> guess{Matrix(m, n)};
        for (Index a = 0; a < n; ++a)
            guess.occupied(a, a) = Real(1);
        const auto solved = scf::solve<Real>(problem, options, guess);
        const auto small = cc::make_reference<Real>(problem, options, solved,
                                                    cc::Formulation::closed_shell, 0, {});
        const cc::AoBackend<Real> backend(small.one_body.view(), arrays.two_body);
        const auto x = cc::solve_with_triples<Real>(small, {}, backend, request(true).solver);
        for (const Real& v : {x.ccsd.energy.same_spin, x.ccsd.energy.opposite_spin,
                              x.ccsd.energy.total(), x.triples.correction})
            put(v);
    }

    void put_check() const {
        const std::string how = word();
        ActiveHamiltonian<Real> given = packed();
        const Index m = given.size();
        if (how == "sign") { // of one function, in h, which must not be zero by symmetry
            Index p = 0;
            Real most(0);
            for (Index b = 0; b < m; ++b)
                for (Index a = 0; a < b; ++a)
                    if (math::abs(given.one_body(a, b)) > most) {
                        most = math::abs(given.one_body(a, b));
                        p = b;
                    }
            for (Index q = 0; q < m; ++q)
                if (q != p)
                    given.one_body(p, q) = given.one_body(q, p) = -given.one_body(p, q);
        } else if (how == "order")
            std::swap(given.two_body.front(), given.two_body.back());
        else if (how == "last")
            given.two_body.back() *= 2;
        else if (how == "first") { // of the active functions alone
            const Index o = reference().occupied(), pair = gausslet_mp2::pair_position(o, o);
            given.two_body[static_cast<std::size_t>(gausslet_mp2::pair_position(pair, pair))] *= 2;
        }
        check_integrals(reference(), space_, given);
    }

    // Arrays of a wrong shape, refused before anything of their size is read or allocated.
    void put_wrong() {
        const std::string how = word();
        ActiveHamiltonian<Real> given = packed();
        const Index m = size();
        if (how == "tensor") {
            ActiveTensor<Real> arrays = unpacked(std::move(given), m);
            arrays.two_body.pop_back();
            active_reference(reference(), space_, arrays, determinant());
        } else if (how == "columns") {
            Matrix h(m, m - 1);
            for (Index q = 0; q < h.columns(); ++q)
                for (Index p = 0; p < m; ++p)
                    h(p, q) = given.one_body(p, q);
            given.one_body = std::move(h);
            if (count(0, 1) == 1)
                check_integrals(reference(), space_, given);
        } else if (how == "short") {
            given.two_body.pop_back();
        } else if (how == "huge") { // m^4 is no Index
            given.one_body = Matrix(100000, 1);
            unpacked(std::move(given), 100000);
        } else if (how == "larger") { // the integrals of a larger space
            const Index more = count(), pairs = gausslet_mp2::pair_position(0, more);
            given = {Matrix(more, more), std::vector<Real>(static_cast<std::size_t>(
                                             gausslet_mp2::pair_position(0, pairs)))};
            const Index begin = begin_peak();
            try {
                solve_active<Real, Work>(reference(), space_, std::move(given), determinant(),
                                         request(false));
            } catch (const Error& e) {
                std::cout << "cc-wrong error " << to_string(e.kind()) << ' ' << e.what() << ' '
                          << peak_since(begin).value_or(-1);
            }
            return;
        }
        solve_active<Real, Work>(reference(), space_, std::move(given), determinant(),
                                 request(false));
    }

    // Another order or other signs of the active functions.
    void change_space() {
        const std::string how = word();
        const Index a = count(), b = count();
        Matrix x = space_.vectors.clone();
        for (Index k = 0; k < x.rows(); ++k) {
            if (how == "swap")
                std::swap(x(k, a), x(k, b));
            else
                x(k, a) = -x(k, a);
        }
        VirtualSpace<Real, Work> other = given_space(reference(), std::move(x));
        if (how == "sign") {
            residual_.reset();
            this->remainder_.reset();
            space_ = std::move(other);
        }
    }

    // The solution of the first singles, changed in one place after the iteration.
    void put_inconsistent() {
        gausslet_cc::detail::SinglesSolver<Real, Work> solver(reference());
        Matrix right = residual().singles().clone(), d;
        const Real norm = gausslet_scf::detail::norm<Real>(right.view());
        for (Index i = 0; i < right.rows(); ++i)
            right(i, 0) /= norm;
        const Real& level = reference().levels()(0);
        const auto x = solver.solve(right, level, most_singles_iterations, d);
        solver.verified(right, level, x.iterations, d);
        for (Index i = 0; i < right.rows(); ++i)
            d(i, 0) += space_.vectors(i, 0) / 100;
        solver.verified(right, level, x.iterations, d);
    }

    void put_memory() {
        const Index vectors = count();
        residual_.reset();
        this->remainder_.reset();
        solution_.reset();
        ActiveHamiltonian<Real> given = packed();
        const Index start = active_bytes<Real>(reference().occupied(), space_.size()).packed;
        Index begin = begin_peak();
        solution_ = solve_active<Real, Work>(reference(), space_, std::move(given), determinant(),
                                             request(true));
        const std::optional<Index> active = peak_since(begin);
        const Index planned = solution_->planned_bytes;
        begin = begin_peak();
        coupled_energy<Real, Work>(reference(), space_, *solution_,
                                   WholeSecondOrder<Real>{Real(-1), Real(0)}, {1, vectors});
        const std::optional<Index> whole = peak_since(begin);
        std::cout << ' ' << active.value_or(-1) << ' ' << planned - start << ' '
                  << whole.value_or(-1) << ' '
                  << coupled_bytes(factors_->plan(), reference().occupied(), space_.size(), vectors)
                         .total;
    }

    void command(const std::string& name) override {
        const auto seed = [] { return static_cast<std::uint64_t>(std::stoull(word())); };
        if (name.rfind("cc-", 0) != 0) {
            Base::command(name);
            return;
        }
        if (name == "cc-mode") { // the residual of `images` and `exact`
            coupled_ = count(0, 1) == 1;
            std::cout << name;
        } else if (name == "cc-solve") { // with or without triples
            solve(name);
        } else if (name == "cc-limits") { // iterations, and bytes for `cc` beside the integrals
            ActiveRequest<Real> x = request(false);
            x.solver.max_iterations = count();
            x.solver.memory_limit =
                active_bytes<Real>(reference().occupied(), space_.size()).total + count();
            solve_active<Real, Work>(reference(), space_, packed(), determinant(), x);
            std::cout << name;
        } else if (name == "cc-amplitudes") {
            std::cout << name;
            replace();
        } else if (name == "cc-matrix") { // Q^ij z for every unit vector, pair after pair
            const Index n = space_.vectors.rows(), pairs = reference().occupied();
            Matrix units(n, n);
            for (Index i = 0; i < n; ++i)
                units(i, i) = Real(1);
            gausslet_mp2::detail::project(reference(), units);
            std::vector<Matrix> images;
            for (Index p = 0; p < pairs * pairs; ++p)
                images.emplace_back(n, n);
            residual()(units, [&](Index i, Index j, Index k, const Matrix& x) -> void {
                for (Index s = 0; s < n; ++s)
                    images[static_cast<std::size_t>(i + pairs * j)](s, k) = x(s, 0);
            });
            std::cout << name;
            for (const Matrix& x : images)
                put(x);
        } else if (name == "cc-inside") { // of the first random vector for the lengths
            const auto z = this->step().random(1, gausslet_mp2::VectorSet::ratio_length, 0);
            const auto x = residual().check_inside(z.view());
            std::cout << name;
            put(x.value);
            put(x.limit);
        } else if (name == "cc-spoil") { // the inner part doubled
            for (Matrix& x : solution_->inside)
                for (Index b = 0; b < x.columns(); ++b)
                    for (Index a = 0; a < x.rows(); ++a)
                        x(a, b) *= 2;
            std::cout << name;
        } else if (name ==
                   "cc-singles") { // limit of the iterations, columns or none for the residual
            const Index most = count(), columns = count();
            Matrix right(space_.vectors.rows(), columns);
            for (Index a = 0; a < columns; ++a)
                for (Index i = 0; i < right.rows(); ++i)
                    right(i, a) = number<Real>();
            const Matrix& used = columns > 0 ? right : residual().singles();
            const auto x = singles_outside(reference(), used.view(), space_.levels(0), most);
            std::cout << name;
            put_singles(x);
            put(used);
        } else if (name == "cc-energy") { // 1 E sigma or 0, seed, vectors
            std::optional<WholeSecondOrder<Real>> whole;
            if (count(0, 1) == 1) {
                whole.emplace();
                whole->energy = number<Real>();
                whole->deviation = number<Real>();
            }
            const auto s = seed();
            const Index vectors = count(0, Index(1) << 41);
            const CoupledEnergy<Real> x =
                coupled_energy(reference(), space_, *solution_, whole, {s, vectors});
            std::cout << name << ' ' << static_cast<int>(x.outside) << ' ' << x.resolved;
            for (const Real& v :
                 {x.active, x.remainder, x.doubles, x.singles, x.correlation, x.deviation, x.left})
                put(v);
            if (x.ratio) {
                put_singles(*x.outer);
                put_ratio(*x.ratio);
            }
        } else if (name == "cc-scatter") { // vectors, results; seeds from 1
            const Index vectors = count(), results = count();
            std::cout << name;
            for (Index k = 1; k <= results; ++k) {
                const auto x = gausslet_cc::detail::step_ratio(
                    this->step(), residual(), {static_cast<std::uint64_t>(k), vectors});
                put(x.value);
                put(x.deviation);
            }
        } else if (name == "cc-wrong") {
            put_wrong();
        } else if (name == "cc-change") {
            change_space();
            std::cout << name;
        } else if (name == "cc-inconsistent") {
            put_inconsistent();
        } else if (name == "cc-infinite") { // the lowest level
            singles_outside(reference(), residual().singles().view(),
                            Real(Real(1) / Real(space_.levels(0) - space_.levels(0))));
        } else if (name == "cc-second-way") {
            std::cout << name;
            put_second_way();
        } else if (name == "cc-check") {
            put_check();
            std::cout << name;
        } else if (name == "cc-space") { // the space again from its vectors alone, in its place
            auto again = given_space(reference(), space_.vectors.clone());
            std::cout << name;
            put(again.gap);
            for (Index a = 0; a < again.size(); ++a)
                put(again.levels(a));
            put(again.image);
            for (const Matrix& g : again.integrals)
                put(g);
        } else if (name == "cc-memory") {
            std::cout << name;
            put_memory();
        } else {
            throw std::runtime_error("Unknown probe command " + name);
        }
    }

    std::optional<ActiveSolution<Real>> solution_;
    std::optional<WholeResidual<Real, Work>> residual_;
    bool coupled_ = false;
};
} // namespace

int main(int argc, char** argv) { return run_probe<CoupledProbe>(argc, argv); }
