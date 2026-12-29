// The nonseparable two-electron weight for one pair of shells, RSP-EQ-022 to RSP-EQ-024: its plan
// by hand, its limits, what it refuses, the forms of the amplitudes and numbers that are not
// finite. Values against the verifier are in
// modules/scf_gradient/tests/test_correlated_gradient.cpp. Contract: docs/design/mp2-gradients.md,
// "Memory of the contraction phase".
#include "densities.hpp"
#include "density_budget.hpp"
#include "pair_density_model.hpp"

#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/core/stored_bytes.hpp"

#include <limits>

namespace {
using namespace mahoqc;
using namespace mahoqc::posthf;
using enum ErrorKind;
using enum KeptAmplitudes;
using linalg::Matrix;
using linalg::Vector;
using posthf::detail::SpinCounts;
using namespace mahoqc::posthf::test;

constexpr Index unlimited = std::numeric_limits<Index>::max();

template <class F>
void reject_with(F&& f, std::string_view text, ErrorKind kind, std::string_view location = "") {
    try {
        f();
    } catch (const Error& e) {
        check(e.kind() == kind && e.location() == location &&
                  std::string_view(e.what()).find(text) != std::string_view::npos,
              "wanted: " + std::string(text) + "; found: " + e.what());
        return;
    }
    check(false, "not refused: " + std::string(text));
}

// RSP-EQ-022 and RSP-EQ-023 for one element, by plain sums over the active doubles.
template <RealScalar R> class Plain {
  public:
    Plain(const SpinReference<R>& ref, const Mp2Densities<R>& t) : ref_(ref), t_(t) {
        const Index k = ref.spins.front().coefficients.rows();
        for (const SpinOrbitals<R>& s : ref.spins) {
            // C_mi C_na + C_ni C_ma at [i + O (a + V (m + K n))].
            std::vector<R> pairs;
            for (Index n = 0; n < k; ++n)
                for (Index m = 0; m < k; ++m)
                    for (Index a = s.occupied; a < s.coefficients.columns(); ++a)
                        for (const Index i : s.active)
                            pairs.push_back(s.coefficients(m, i) * s.coefficients(n, a) +
                                            s.coefficients(n, i) * s.coefficients(m, a));
            pairs_.push_back(std::move(pairs));
        }
    }
    // The element, and the sum of the magnitudes of its products.
    std::array<R, 2> operator()(const std::array<Index, 4>& f) const {
        R sum(0), size(0);
        const std::size_t sets = ref_.spins.size();
        const Index k = ref_.spins.front().coefficients.rows();
        for (std::size_t s = 0; s < sets; ++s)
            for (std::size_t u = 0; u < sets; ++u) {
                const SpinOrbitals<R>&x = ref_.spins[s], &y = ref_.spins[u];
                const AmplitudeBlock<R>& b = t_.amplitudes[s == u ? s : 2];
                const Index o = std::ssize(x.active), v = x.coefficients.columns() - x.occupied,
                            p = std::ssize(y.active), w = y.coefficients.columns() - y.occupied;
                for (Index c = 0; c < w; ++c)
                    for (Index j = 0; j < p; ++j)
                        for (Index a = 0; a < v; ++a)
                            for (Index i = 0; i < o; ++i) {
                                R value = s <= u ? b(i, a, j, c) : b(j, c, i, a);
                                if (sets == 1)
                                    value = R(2) * value - b(i, c, j, a);
                                const Index left = i + o * (a + v * (f[0] + k * f[1])),
                                            right = j + p * (c + w * (f[2] + k * f[3]));
                                const R term = value * pairs_[s][static_cast<std::size_t>(left)] *
                                               pairs_[u][static_cast<std::size_t>(right)];
                                sum += term;
                                size += math::abs(term);
                            }
            }
        const R factor = R(1) / R(sets == 1 ? 2 : 4);
        return {R(factor * sum), R(factor * size)};
    }

  private:
    const SpinReference<R>& ref_;
    const Mp2Densities<R>& t_;
    std::vector<std::vector<R>> pairs_;
};

template <RealScalar R> void plans() {
    const Index slot = stored_bytes<R>();
    for (const Shape& shape : shapes())
        for (const KeptAmplitudes over : {active, occupied}) {
            const std::string what = shape.name + (over == occupied ? ", padded" : "");
            const auto shells = ranges(shape.shells);
            const SpinReference<R> ref = reference<R>(shape);
            const Elements want = by_hand(shape, over);
            const PairDensityPlan plan = plan_pair_density(ref, over, shells);
            check(plan.amplitude_bytes == want.kept * slot &&
                      plan.peak_bytes == (want.kept + want.arrays) * slot &&
                      plan.empty == !want.doubles &&
                      plan.amplitude_bytes == plan_mp2_densities(ref, over).amplitude_bytes,
                  what + ": plan");
            const PairDensityPlan without = plan_pair_density(ref, none, shells);
            check(without.amplitude_bytes == 0 && without.peak_bytes == want.arrays * slot,
                  what + ": plan without amplitudes");
            // The least sufficient number of bytes, and one less.
            const Mp2Densities<R> t = amplitudes(ref, over);
            check(PairDensity<R>(ref, t, shells, plan.peak_bytes).empty() == !want.doubles,
                  what + ": the planned limit");
            if (plan.peak_bytes > 0)
                reject_with([&] { (void)PairDensity<R>(ref, t, shells, plan.peak_bytes - 1); },
                            "MP2 contraction phase needs at least " +
                                std::to_string(plan.peak_bytes) + " bytes",
                            invalid_input, "mp2.memory_mib");
        }
    // Beyond the range of the type.
    const std::vector<ShellRange> one{{0, 1}};
    const Index wide = Index{1} << 32;
    for (const std::vector<SpinCounts>& spins :
         {std::vector<SpinCounts>{{wide, wide, wide}},
          std::vector<SpinCounts>{{1, 1, wide}, {1, 1, wide}},
          std::vector<SpinCounts>{{unlimited, unlimited, 1}, {1, 1, 1}}})
        reject_with([&] { (void)posthf::detail::plan_pair_density(one, spins, active, slot); },
                    "out of range", unsupported);
    const std::vector<ShellRange> large{{0, wide}};
    reject_with(
        [&] {
            (void)posthf::detail::plan_pair_density(large, std::vector<SpinCounts>{{1, 1, 1}},
                                                    active, slot);
        },
        "out of range", unsupported);
}

template <RealScalar R> void values() {
    Shares<R> shares;
    const R e = scalar_traits<R>::epsilon();
    for (const Shape& shape : shapes()) {
        const SpinReference<R> ref = reference<R>(shape);
        const auto shells = ranges(shape.shells);
        const Mp2Densities<R> t = amplitudes(ref, active), padded = amplitudes(ref, occupied);
        PairDensity<R> one(ref, t, shells, unlimited), two(ref, padded, shells, unlimited);
        // Amplitudes smaller by a power of two give the same bits, smaller by this factor.
        const R factor = math::integer_power(R(2), Index(-40));
        Mp2Densities<R> small = amplitudes(ref, active);
        for (auto& b : small.amplitudes)
            for (Index x = 0; x < b.values.size(); ++x)
                b.values(x) *= factor;
        PairDensity<R> three(ref, small, shells, unlimited);
        if (one.empty()) {
            // Nobody asks for a weight that has no doubles.
            reject_with([&] { one.begin(0); }, "pair density", internal_error);
            continue;
        }
        const R unit = R(64) * whole<R>(shape.functions) * e;
        const Plain<R> plain(ref, t);
        for (Index m = 0; m < std::ssize(shells); ++m) {
            one.begin(m);
            two.begin(m);
            three.begin(m);
            const auto [first, size] = shells[static_cast<std::size_t>(m)];
            const Index upto = first + size;
            for (Index n = 0; n <= m; ++n) {
                const auto [second, width] = shells[static_cast<std::size_t>(n)];
                std::vector<R> block(static_cast<std::size_t>(size * width * upto * upto)),
                    other = block;
                one.fill(n, block);
                two.fill(n, other);
                // Frozen elements of a padded block take no part: not one bit differs.
                check(block == other, shape.name + ": active and padded amplitudes");
                three.fill(n, other);
                check(std::ranges::equal(block, other, {},
                                         [&](const R& x) -> R { return factor * x; }),
                      shape.name + ": small amplitudes");
                std::size_t next = 0;
                for (Index ka = 0; ka < upto; ++ka)
                    for (Index la = 0; la < upto; ++la)
                        for (Index nu = 0; nu < width; ++nu)
                            for (Index mu = 0; mu < size; ++mu, ++next) {
                                check(block[next] ==
                                          block[static_cast<std::size_t>(
                                              mu + size * (nu + width * (ka + upto * la)))],
                                      shape.name + ": not symmetric in the last two functions");
                                if (la > ka)
                                    continue; // the plain sum has the same terms
                                const auto [want, scale] = plain({first + mu, second + nu, la, ka});
                                shares.at_most("pair density", R(block[next] - want),
                                               R(unit * scale), shape.name);
                            }
            }
        }
    }
    shares.print("models by hand");
}

// Every block of the stream, one after the other.
template <RealScalar R> std::vector<R> stream(PairDensity<R>& pairs) {
    std::vector<R> all;
    for (Index m = 0; m < std::ssize(pairs.shells()); ++m) {
        pairs.begin(m);
        const auto [first, size] = pairs.shells()[static_cast<std::size_t>(m)];
        const Index upto = first + size;
        for (Index n = 0; n <= m; ++n) {
            const Index width = pairs.shells()[static_cast<std::size_t>(n)].size;
            std::vector<R> block(static_cast<std::size_t>(size * width * upto * upto));
            pairs.fill(n, block);
            all.insert(all.end(), block.begin(), block.end());
        }
    }
    return all;
}

// A part of the amplitudes that changes its sign under the exchange of both pairs, as the rounding
// of their transformation leaves it, takes no part: not one bit differs. It is large here and has
// numbers for which the middle of two is exact.
template <RealScalar R> void exchanged_pairs() {
    for (const Shape& shape : shapes())
        for (const KeptAmplitudes over : {active, occupied}) {
            const SpinReference<R> ref = reference<R>(shape);
            const auto shells = ranges(shape.shells);
            const Mp2Densities<R> t = amplitudes(ref, over);
            Mp2Densities<R> other = amplitudes(ref, over);
            bool differs = false;
            for (std::size_t s = 0; s < ref.spins.size(); ++s) {
                AmplitudeBlock<R>& b = other.amplitudes[s];
                const Index pairs = b.extents[0] * b.extents[1];
                for (Index q = 0; q < pairs; ++q)
                    for (Index p = 0; p < pairs; ++p) {
                        const Index odd = (p * p * 5 + p * 3) % 23 - (q * q * 5 + q * 3) % 23;
                        b.values(p + pairs * q) += whole<R>(odd) / R(64);
                        differs = differs || odd != 0;
                    }
            }
            PairDensity<R> one(ref, t, shells, unlimited), two(ref, other, shells, unlimited);
            if (one.empty())
                continue;
            check(stream(one) == stream(two) && (differs || shape.name == "closed shell, one pair"),
                  shape.name + ": the order of the two pairs");
        }
}

// The middle of two amplitudes at the ends of the range: no sum is larger than the largest number
// where the amplitudes are not, and the smallest ones are not lost.
template <RealScalar R> void ends_of_the_range() {
    using posthf::detail::middle;
    const R most = scalar_traits<R>::largest();
    check(middle(most, most) == most && middle(R(-most), most) == R(0) &&
              middle(most, R(0)) == R(most / R(2)) && middle(R(1), R(3)) == R(2),
          "the middle of two numbers");
    if (scalar_traits<R>::precision() > 113)
        return; // the range of MPFR is not reached by steps
    R least(1);
    while (R(least / R(2)) > R(0))
        least /= R(2);
    check(middle(least, least) == least && middle(least, R(R(3) * least)) == R(R(2) * least),
          "the middle of the smallest numbers");
    for (const std::size_t number : {0U, 4U}) {
        const Shape& shape = shapes().at(number);
        SpinReference<R> ref = reference<R>(shape);
        const auto shells = ranges(shape.shells);
        const Mp2Densities<R> t = amplitudes(ref, active);
        Mp2Densities<R> large = amplitudes(ref, active);
        R top(0), factor(1);
        for (const auto& b : t.amplitudes)
            for (Index x = 0; x < b.values.size(); ++x)
                top = math::max(top, R(math::abs(b.values(x))));
        if (ref.spin_summed)
            top *= R(2); // of 2 t_ij^ab - t_ij^ba each term must be a number
        while (R(R(2) * factor * top) <= most)
            factor *= R(2);
        for (auto& b : large.amplitudes)
            for (Index x = 0; x < b.values.size(); ++x)
                b.values(x) *= factor;
        const R turn = math::integer_power(R(2), Index(-8));
        for (auto& s : ref.spins)
            for (Index q = 0; q < s.coefficients.columns(); ++q)
                for (Index p = 0; p < s.coefficients.rows(); ++p)
                    s.coefficients(p, q) *= turn;
        PairDensity<R> one(ref, t, shells, unlimited), two(ref, large, shells, unlimited);
        check(std::ranges::equal(stream(one), stream(two), {},
                                 [&](const R& x) -> R { return factor * x; }),
              shape.name + ": the largest amplitudes");
    }
}

template <RealScalar R> void refusals() {
    const Shape& shape = shapes().at(4);
    const SpinReference<R> ref = reference<R>(shape);
    const auto shells = ranges(shape.shells);
    const Mp2Densities<R> t = amplitudes(ref, active);
    const auto wrong = [&](auto&& f) { reject_with(f, "Inconsistent", internal_error); };
    const auto make = [&](const Mp2Densities<R>& x, const std::vector<ShellRange>& s) {
        return [&] { (void)PairDensity<R>(ref, x, s, unlimited); };
    };
    // Shells with a gap, an overlap, a size of zero or less, too few and too many functions, and
    // numbers at the ends of their type.
    for (const std::vector<ShellRange>& s :
         std::vector<std::vector<ShellRange>>{{},
                                              {{0, 3}, {4, 1}, {4, 5}},
                                              {{0, 3}, {2, 2}, {4, 5}},
                                              {{0, 3}, {3, 0}, {3, 6}},
                                              {{0, 3}, {3, -1}, {2, 7}},
                                              {{0, 3}, {3, 1}, {4, 4}},
                                              {{0, 3}, {3, 1}, {4, 6}},
                                              {{0, unlimited}},
                                              {{0, 3}, {3, unlimited}},
                                              {{std::numeric_limits<Index>::min(), unlimited}},
                                              {{1, 9}}}) {
        wrong(make(t, s));
        wrong([&] { (void)plan_pair_density(ref, active, s); });
    }
    const auto changed = [&](auto&& change) {
        Mp2Densities<R> x = amplitudes(ref, active);
        change(x);
        wrong(make(x, shells));
    };
    changed([](auto& x) { x.kept = none; });
    changed([](auto& x) { x.kept = occupied; });
    changed([](auto& x) { x.spin_summed = true; });
    changed([](auto& x) { x.amplitudes.pop_back(); });
    changed([](auto& x) { x.amplitudes.emplace_back(); });
    for (std::size_t b = 0; b < 3; ++b) {
        changed([&](auto& x) { x.amplitudes[b].values = Vector<R>(1); });
        for (std::size_t i = 0; i < 4; ++i)
            changed([&](auto& x) { ++x.amplitudes[b].extents[i]; });
    }
    // The shape comes before the limit.
    reject_with([&] { (void)PairDensity<R>(ref, amplitudes(ref, none), shells, 0); },
                "Inconsistent", internal_error);

    PairDensity<R> pairs(ref, t, shells, unlimited);
    std::vector<R> block(static_cast<std::size_t>(3 * 3 * 3 * 3));
    wrong([&] { pairs.fill(0, block); }); // before begin
    for (const Index m : {Index{-1}, Index{3}, unlimited})
        wrong([&] { pairs.begin(m); });
    pairs.begin(0);
    pairs.fill(0, block);
    for (const Index n : {Index{-1}, Index{1}, unlimited})
        wrong([&] { pairs.fill(n, block); });
    // The next shell with a block of its own size.
    std::vector<R> next(static_cast<std::size_t>(3 * 1 * 3 * 3));
    wrong([&] { pairs.fill(1, next); });
    block.pop_back();
    wrong([&] { pairs.fill(0, block); });
}

// An amplitude that is not finite reaches the weight; nothing else is refused here.
template <RealScalar R> void not_finite() {
    for (const std::size_t number : {0U, 4U}) {
        const Shape& shape = shapes().at(number);
        const SpinReference<R> ref = reference<R>(shape);
        const auto shells = ranges(shape.shells);
        const std::size_t blocks = shape.spins.size() == 1 ? 1 : 3;
        for (std::size_t b = 0; b < blocks; ++b) {
            Mp2Densities<R> t = amplitudes(ref, active);
            const R infinity = scalar_traits<R>::largest() * R(2);
            t.amplitudes[b].values(t.amplitudes[b].extents[0]) = infinity - infinity;
            PairDensity<R> pairs(ref, t, shells, unlimited);
            const Index m = std::ssize(shells) - 1;
            pairs.begin(m);
            const Index k = shape.functions, size = shape.shells.back();
            std::vector<R> block(static_cast<std::size_t>(size * size * k * k));
            pairs.fill(m, block);
            check(std::ranges::any_of(block, [](const R& x) { return !math::is_finite(x); }),
                  shape.name + ": an amplitude that is not finite is lost");
        }
    }
}

template <RealScalar R> void run() {
    plans<R>();
    values<R>();
    exchanged_pairs<R>();
    ends_of_the_range<R>();
    refusals<R>();
    not_finite<R>();
}
} // namespace

// Usage: test_pair_density binary|256|512
int main(int argc, char** argv) {
    try {
        const std::string_view type = argc == 2 ? argv[1] : "";
        check(type == "binary" || type == "256" || type == "512", "wrong arguments");
        establish_numerical_context({.mpfr_precision_bits = type == "512" ? 512 : 256});
        if (type == "binary") {
            run<Binary32>();
            run<Binary64>();
#if defined(MAHOQC_ENABLE_BINARY128)
            run<Binary128>();
#endif
            return 0;
        }
#if defined(MAHOQC_ENABLE_MPFR)
        run<MultiPrecision>();
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
