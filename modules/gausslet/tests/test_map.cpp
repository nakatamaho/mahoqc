#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/gausslet/map.hpp"
#include "mahoqc/gausslet/transfer.hpp"

#include <iostream>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

// Probe of the coordinate map. It reads commands with exact dyadics and writes
// exact dyadics; tools/symbolic/map_gausslet.py owns every expected value.

namespace {
using namespace mahoqc;
using namespace mahoqc::gausslet;

std::string word() {
    std::string text;
    if (!(std::cin >> text))
        throw std::runtime_error("Missing probe input");
    return text;
}

template <RealScalar Real> Real number() {
    const std::string text = word();
    const Real infinity = -math::log(Real(0));
    if (text == "inf")
        return infinity;
    if (text == "nan")
        return infinity - infinity;
    if (text == "huge")
        return math::adjacent(infinity, false);
    // Ends of the range, which are too small to exchange for the mpfr type.
    const Real least = math::adjacent(Real(0), true);
    const Real floor = least / scalar_traits<Real>::epsilon();
    if (text == "least")
        return least;
    if (text == "tiny")
        return scalar_traits<Real>::smallest_normal();
    if (text == "after-tiny")
        return math::adjacent(scalar_traits<Real>::smallest_normal(), true);
    if (text == "floor")
        return floor;
    if (text == "below-floor")
        return math::adjacent(floor, false);
    const Stored<Real> x = store<Real>(parse_dyadic(text));
    if (x.error != 0)
        throw std::runtime_error("Probe input is not exact");
    return x.value;
}

template <RealScalar Real> std::vector<Real> numbers() {
    std::vector<Real> result(static_cast<std::size_t>(std::stol(word())));
    for (Real& x : result)
        x = number<Real>();
    return result;
}

template <RealScalar Real> void put(const Real& x) { std::cout << ' ' << text(exact_dyadic(x)); }

template <RealScalar Work> void put(const Decision<Work>& d) {
    std::cout << (d.placement == Placement::tie ? " tie " : " inside ") << d.floor << ' '
              << d.ceiling;
    put(d.value);
    put(d.estimate);
}

template <RealScalar Work> void put(const SiteRange<Work>& range) {
    std::cout << ' ' << range.first << ' ' << range.last;
    put(range.lower);
    put(range.upper);
}

template <RealScalar Real, RealScalar Work> class Probe {
  public:
    void run() {
        for (std::string name; std::cin >> name;) {
            // All arguments are read before the call that may refuse them.
            try {
                command(name);
            } catch (const Error& e) {
                std::cout << "error " << to_string(e.kind()) << ' ' << e.what();
            }
            std::cout << '\n';
        }
    }

  private:
    // The last map that was accepted, unless a later one was refused.
    const CoordinateMap<Real, Work>& map() const {
        if (!map_)
            throw Error(ErrorKind::invalid_input, "Probe without a map");
        return *map_;
    }

    void command(const std::string& name) {
        if (name == "map") {
            MapSpec<Real> spec{numbers<Real>(), numbers<Real>(), {}, Real(1), Real(0)};
            if (const std::vector<Real> strength = numbers<Real>(); !strength.empty())
                spec.strength = strength[0];
            spec.spacing = number<Real>();
            spec.offset = number<Real>();
            map_.reset();
            map_.emplace(std::move(spec));
            std::cout << name;
        } else if (name == "align") {
            std::vector<Real> centers = numbers<Real>(), cores = numbers<Real>();
            const Real strength = number<Real>(), spacing = number<Real>();
            map_.reset();
            const auto a = align<Work>(std::move(centers), std::move(cores), strength, spacing);
            map_.emplace(a.map);
            std::cout << name;
            put(*a.map.strength);
            put(a.map.offset);
            for (const Real& core : a.map.cores)
                put(core);
            for (const Work& distance : a.distances)
                put(distance);
            std::cout << ' ' << a.second;
            if (a.decision)
                put(*a.decision);
        } else if (name == "position") {
            const Work target = number<Work>();
            const auto x = map().position(target);
            std::cout << name;
            put(x.value);
            put(x.radius);
            put(x.unrounded);
            put(x.unrounded_radius);
        } else if (name == "forward") {
            const Work x = number<Work>();
            const auto u = map().reference(x);
            const auto k = map().density(x);
            std::cout << name;
            for (const Work& value : {u.value, u.estimate, k.value, k.first, k.second})
                put(value);
        } else if (name == "reference") {
            const Work x = number<Work>();
            const auto u = map().reference(x);
            std::cout << name;
            put(u.value);
            put(u.estimate);
        } else if (name == "density") {
            const Work x = number<Work>();
            const auto k = map().density(x);
            std::cout << name;
            put(k.value);
        } else if (name == "margin") {
            const Real margin = number<Real>();
            const SiteRange<Work> range = sites(map(), margin);
            std::cout << name;
            put(range);
        } else if (name == "box") {
            const Real lower = number<Real>(), upper = number<Real>();
            const SiteRange<Work> range = sites(map(), lower, upper);
            std::cout << name;
            put(range);
        } else if (name == "decide") {
            const Work t = number<Work>(), e = number<Work>();
            const auto decision = decide(t, e);
            std::cout << name;
            put(decision);
        } else {
            throw std::runtime_error("Unknown probe command");
        }
    }

    std::optional<CoordinateMap<Real, Work>> map_;
};
} // namespace

int main(int argc, char** argv) try {
    if (argc != 2)
        return 2;
    std::ios::sync_with_stdio(false);
    const int bits = std::stoi(argv[1]);
    establish_numerical_context({bits >= 256 ? bits : 256});
    if (bits == 24)
        Probe<Binary32, Binary64>().run();
    else if (bits == 53)
        Probe<Binary64, Binary64>().run();
#if defined(MAHOQC_ENABLE_BINARY128)
    else if (bits == 113)
        Probe<Binary128, Binary128>().run();
#endif
#if defined(MAHOQC_ENABLE_MPFR)
    else if (bits >= 256)
        Probe<MultiPrecision, MultiPrecision>().run();
#endif
    else
        return 2;
    return std::cout.flush() ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
