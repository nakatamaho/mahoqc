// M8 part C: the memory charge of the density matrices of one root against what
// is allocated (docs/design/rdm.md, "Memory"). This program replaces the global
// allocation functions, so it is a test of its own.

#include "mahoqc/ci/density.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/core/math.hpp"
#include "mahoqc/core/numerical_context.hpp"
#include "mahoqc/rdm/derived.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <new>
#include <optional>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

#if defined(MAHOQC_ENABLE_MPFR)
#include <gmp.h>
#endif

namespace {

std::size_t live = 0, most = 0;

// Every block carries its size in front.
constexpr std::size_t header = alignof(std::max_align_t);

void* take(std::size_t size) {
    auto* const start = static_cast<unsigned char*>(std::malloc(size + header));
    if (start == nullptr) {
        throw std::bad_alloc();
    }
    *reinterpret_cast<std::size_t*>(start) = size;
    live += size;
    most = std::max(most, live);
    return start + header;
}

void give(void* pointer) noexcept {
    if (pointer != nullptr) {
        auto* const start = static_cast<unsigned char*>(pointer) - header;
        live -= *reinterpret_cast<std::size_t*>(start);
        std::free(start);
    }
}

#if defined(MAHOQC_ENABLE_MPFR)
void* resize(void* pointer, std::size_t, std::size_t size) {
    void* const result = take(size);
    const std::size_t old =
        *reinterpret_cast<std::size_t*>(static_cast<unsigned char*>(pointer) - header);
    std::copy_n(static_cast<unsigned char*>(pointer), std::min(old, size),
                static_cast<unsigned char*>(result));
    give(pointer);
    return result;
}
void release(void* pointer, std::size_t) { give(pointer); }
#endif

} // namespace

void* operator new(std::size_t size) { return take(size); }
void* operator new[](std::size_t size) { return take(size); }
// std::stable_sort asks for its work space in this way.
void* operator new(std::size_t size, const std::nothrow_t&) noexcept {
    try {
        return take(size);
    } catch (const std::bad_alloc&) {
        return nullptr;
    }
}
void operator delete(void* pointer, const std::nothrow_t&) noexcept { give(pointer); }
void operator delete(void* pointer) noexcept { give(pointer); }
void operator delete[](void* pointer) noexcept { give(pointer); }
void operator delete(void* pointer, std::size_t) noexcept { give(pointer); }
void operator delete[](void* pointer, std::size_t) noexcept { give(pointer); }

namespace {

using namespace mahoqc;
using namespace mahoqc::ci;

void require(bool ok, const std::string& message) {
    if (!ok) {
        throw std::runtime_error(message);
    }
}

template <typename Action>
void refuses(ErrorKind kind, Action&& action, const std::string& what,
             std::string_view location = {}, std::string_view message = {}) {
    try {
        action();
    } catch (const Error& error) {
        require(error.kind() == kind, what + ": kind of " + error.what());
        require(location.empty() || error.location() == location, what + ": location");
        require(message.empty() || error.what() == message, what + ": message");
        return;
    }
    throw std::runtime_error(what + ": not refused");
}

// The same number in the same representation: `==` takes both signed zeros for
// equal and does not see the precision. An MPFR object holds a pointer, so its
// value, precision and sign are compared instead of its bytes.
template <RealScalar R> bool same_bits(const R& x, const R& y) {
#if defined(MAHOQC_ENABLE_MPFR)
    if constexpr (std::is_same_v<R, MultiPrecision>) {
        return x == y && mpfr_get_prec(x.get_mpfr_t()) == mpfr_get_prec(y.get_mpfr_t()) &&
               mpfr_signbit(x.get_mpfr_t()) == mpfr_signbit(y.get_mpfr_t());
    }
#endif
    return std::memcmp(&x, &y, sizeof(R)) == 0;
}

// The comparison sees a sign that `==` does not.
template <RealScalar R> void comparison_control(std::string_view type) {
    const std::string name(type);
    const R zero(0), negative = -zero, one(1), copy = one;
    require(zero == negative, name + ": signed zeros are equal numbers");
    require(!same_bits(zero, negative) && !same_bits(negative, zero),
            name + ": the comparison of bits misses the sign of zero");
    require(same_bits(zero, R(0)) && same_bits(one, copy) && !same_bits(one, zero),
            name + ": the comparison of bits");
}

struct Shape {
    std::string_view name;
    Index orbitals;
    rdm::Electrons electrons;
    Index labels; // of the catalogue; the orbitals take them in turn
    Model model = Model::fci;
};

// Which buffer decides, so that each part of the charge is compared:
//   cube        order 4 with several steps and labels
//   wide        few electrons in many orbitals: the partial trace is the largest
//   chunk       more than 1024 rows and 256 columns: both constants decide
//   one-spin    an exhausted spin; empty with order 4: matrices without a step
//   truncated   closed holes and virtual electrons make more groups
constexpr Shape shapes[]{
    {"cube", 7, {3, 3}, 4},
    {"wide", 8, {1, 1}, 1},
    {"chunk", 18, {1, 5}, 2},
    {"one-spin", 8, {4, 0}, 2},
    {"truncated", 8, {4, 4}, 4, Model::cisd},
};

template <RealScalar R> void compare(const Shape& shape, Index max_order, std::string_view type) {
    const std::string name =
        std::string(type) + ' ' + std::string(shape.name) + ' ' + std::to_string(max_order);
    ActiveOrbitals orbitals;
    const Index closed = shape.model == Model::fci ? 0 : shape.electrons.alpha;
    for (Index p = 0; p < shape.orbitals; ++p) {
        orbitals.classes.push_back(shape.model == Model::fci ? OrbitalClass::active
                                   : p < closed              ? OrbitalClass::closed
                                                             : OrbitalClass::virtual_orbital);
        orbitals.labels.push_back(static_cast<LabelCode>(p % shape.labels));
    }
    for (Index label = 0; label < shape.labels; ++label) {
        orbitals.label_order.push_back(static_cast<LabelCode>(label));
    }
    const StringSpace alpha(orbitals, shape.electrons.alpha), beta(orbitals, shape.electrons.beta);
    const Index twice = std::max(shape.electrons.alpha, shape.electrons.beta) -
                        std::min(shape.electrons.alpha, shape.electrons.beta);
    const CiSpace space(alpha, beta, shape.model, twice, 0);
    linalg::Vector<R> column(space.dimension());
    std::mt19937_64 engine(3);
    for (Index i = 0; i < column.size(); ++i) {
        const Index numerator = static_cast<Index>(engine() >> 40) - (Index{1} << 23);
        column(i) = math::from_integer<R>(numerator) / math::from_integer<R>(Index{1} << 24);
    }
    const DensityCharge charge =
        density_charge<R>(shape.orbitals, shape.electrons, shape.labels, max_order);
    require(charge.peak ==
                charge.matrices + charge.spin_sums + std::max(charge.construction, charge.derived),
            name + ": parts of the peak");

    // The MPFR kernels use a few local scalars, which the charge leaves out. Their
    // number is fixed, not their bytes, which grow with the precision. The allowance
    // is for the default 256 bits, the only precision of this test. The other types
    // have no scalar on the heap and no allowance.
    const Index fixed = scalar_traits<R>::precision() > 113 ? 256 : 0;
    const Index before = static_cast<Index>(live);
    const auto start = [&] { most = live; };
    const auto used = [&]() -> Index { return static_cast<Index>(most) - before; };
    const auto within = [&](Index measured, Index charged, const char* what) {
        std::cout << name << ' ' << what << ": " << measured << " of " << charged << '\n';
        require(measured <= charged + fixed, name + ": more than the charge of the " + what);
    };

    start();
    refuses(
        ErrorKind::invalid_input,
        [&] {
            static_cast<void>(
                reduced_densities<R>(space, column.view(), max_order, charge.peak - 1));
        },
        name + ": one byte less", "ci.memory_mib",
        "Density matrices need " + std::to_string(charge.peak) + " bytes with " +
            std::to_string(charge.peak - 1) + " remaining");
    require(used() < 8192, name + ": the refusal comes before the allocation");

    Index peak = 0;
    {
        start();
        const auto densities = reduced_densities<R>(space, column.view(), max_order, charge.peak);
        peak = used();
        const Index matrices = static_cast<Index>(live) - before;
        within(matrices, charge.matrices, "matrices");
        within(peak, charge.matrices + charge.construction, "construction");
        const Index base = matrices;
        start();
        const auto one = rdm::spin_sum_one(densities[0]);
        std::optional<linalg::Tensor4<R>> two;
        if (max_order >= 2) {
            two.emplace(rdm::spin_sum_two(densities[1]));
        }
        const Index sums = static_cast<Index>(live) - before - base;
        within(used() - base, charge.spin_sums, "spin sums");
        for (std::size_t upper = 1; upper < densities.size(); ++upper) {
            for (const auto removed :
                 {rdm::RemovedSpin::alpha, rdm::RemovedSpin::beta, rdm::RemovedSpin::summed}) {
                static_cast<void>(rdm::partial_trace(densities[upper], removed));
            }
        }
        peak = std::max(peak, used());
        within(peak, charge.peak, "peak");
        if (max_order >= 2) {
            within(used() - base - sums, charge.derived, "partial traces");
        }
        // Another sufficient limit gives the same bits.
        const auto again = reduced_densities<R>(space, column.view(), max_order,
                                                std::numeric_limits<Index>::max());
        for (std::size_t order = 0; order < densities.size(); ++order) {
            const auto first = densities[order].values(), second = again[order].values();
            require(first.size() == second.size(), name + ": sizes");
            bool same = true;
            for (Index i = 0; i < first.size(); ++i) {
                same = same && same_bits(first(i), second(i));
            }
            require(same, name + ": the limit changes the elements");
        }
    }
}

// Arguments first, then the range of Index, then the limit.
void order_of_checks() {
    // 4000 orbitals with one electron: order 1 fits into Index, order 4 does not.
    ActiveOrbitals orbitals;
    orbitals.classes.assign(4000, OrbitalClass::active);
    orbitals.labels.assign(4000, 0);
    orbitals.label_order = {0};
    const StringSpace alpha(orbitals, 1), beta(orbitals, 0);
    const CiSpace space(alpha, beta, Model::fci, 1, 0);
    linalg::Vector<Binary64> column(space.dimension()), shorter(space.dimension() - 1);
    const auto build = [&](linalg::ConstVectorView<Binary64> view, Index order, Index available) {
        return [&space, view, order, available] {
            static_cast<void>(reduced_densities<Binary64>(space, view, order, available));
        };
    };
    refuses(ErrorKind::invalid_input, build(column.view(), 1, 0), "order 1 above the limit");
    refuses(ErrorKind::unsupported, build(column.view(), 4, 0), "the range before the limit");
    refuses(ErrorKind::unsupported, build(column.view(), 4, std::numeric_limits<Index>::max()),
            "the range with every limit");
    refuses(ErrorKind::internal_error, build(shorter.view(), 4, 0), "the column before the range");
    refuses(ErrorKind::internal_error, build(column.view(), 0, 0), "order 0");
    refuses(ErrorKind::internal_error, build(column.view(), 5, 0), "order 5");
    const auto charge = [](Index n, rdm::Electrons electrons, Index labels, Index order) {
        return [=] { static_cast<void>(density_charge<Binary64>(n, electrons, labels, order)); };
    };
    const Index largest = std::numeric_limits<Index>::max();
    refuses(ErrorKind::internal_error, charge(4, {2, 2}, 0, 2), "no label");
    refuses(ErrorKind::internal_error, charge(-1, {0, 0}, 1, 2), "negative orbitals");
    refuses(ErrorKind::internal_error, charge(4, {5, 0}, 1, 2), "too many electrons");
    refuses(ErrorKind::internal_error, charge(4, {2, -1}, 1, 2), "negative electrons");
    refuses(ErrorKind::unsupported, charge(4, {2, 2}, largest, 2), "labels beyond the range");
    refuses(ErrorKind::unsupported, charge(largest, {0, 0}, 1, 1), "orbitals beyond the range");
    // Every product fits here and only a sum does not. The labels of a catalogue
    // (4 bytes each) and their positions (8 bytes each) fit separately.
    refuses(ErrorKind::unsupported, charge(4, {2, 2}, largest / 8, 1),
            "catalogue plus label positions beyond the range");
    // The matrices and the spin sums of orders 1 and 2 fit separately.
    refuses(ErrorKind::unsupported, charge(28490, {1, 1}, 1, 2),
            "matrices plus spin sums beyond the range");
}

// The binary64 payload of 7 orbitals with 3 + 3 electrons, from the tables of the
// design: packed elements, the largest chunk and the largest tile of order 4.
void known_sizes() {
    // One orbital: at order 4 the list of one tuple and the shorter list it is
    // made from are the most tuples held (2); at order 2 there are 3. The factors
    // take three times the order in Index.
    const auto held = [](Index order) -> Index {
        return rdm::partial_trace_work(1, order) - 3 * order * Index{sizeof(Index)};
    };
    require(held(4) > 0 && 3 * held(4) == 2 * held(2), "tuple lists of one orbital");
    const auto charge = density_charge<Binary64>(7, {3, 3}, 1, 4);
    // Blocks of order k have C(7, a) C(7, k - a) columns.
    const Index columns[]{7,  7,                  // order 1
                          21, 49,  21,            // order 2
                          35, 147, 147, 35,       // order 3
                          35, 245, 441, 245, 35}; // order 4
    Index elements = 0;
    for (const Index c : columns) {
        elements += c * (c + 1) / 2;
    }
    const Index tables = 4 * 7 * Index{sizeof(LabelCode)} + (1 + 2 + 3 + 4) * 7 * 8;
    require(charge.matrices ==
                8 * elements + tables + 4 * Index{sizeof(rdm::DensityMatrix<Binary64>)},
            "payload of the matrices");
    require(charge.spin_sums == 8 * (7 * 7 + 7 * 7 * 7 * 7), "payload of the spin sums");
    require(charge.derived >= 8 * (2 * 35 * 36 / 2 + 2 * 147 * 148 / 2), "payload of a trace");
    // k_alpha = 2: rows C(7,1) = 7, columns C(6,2) C(7,2) = 315, tile 256.
    require(charge.construction >= 8 * (7 * 315 + 256 * 256), "payload of a step");
}

template <RealScalar R> void run(std::string_view type) {
    for (const Shape& shape : shapes) {
        for (Index order = 1; order <= rdm::maximum_order; ++order) {
            // The large space is there for the chunks; order 4 adds only time.
            // The sizes are the same in every type, so MPFR takes two shapes.
            if ((shape.name == "chunk" && order != 2) ||
                (type == "mpfr" &&
                 !(shape.name == "cube" || (shape.name == "wide" && order < 4)))) {
                continue;
            }
            compare<R>(shape, order, type);
        }
    }
}

} // namespace

int main() {
    try {
        establish_numerical_context();
        order_of_checks();
        known_sizes();
        comparison_control<Binary32>("binary32");
        comparison_control<Binary64>("binary64");
        run<Binary32>("binary32");
        run<Binary64>("binary64");
#if defined(MAHOQC_ENABLE_BINARY128)
        comparison_control<Binary128>("binary128");
        run<Binary128>("binary128");
#endif
#if defined(MAHOQC_ENABLE_MPFR)
        mp_set_memory_functions(take, resize, release);
        comparison_control<MultiPrecision>("mpfr");
        run<MultiPrecision>("mpfr");
#endif
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
