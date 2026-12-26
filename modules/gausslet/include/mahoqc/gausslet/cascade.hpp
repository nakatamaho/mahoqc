#pragma once
#include "mahoqc/gausslet/discovery.hpp"
#include "mahoqc/gausslet/gram.hpp"

#include <string_view>

namespace mahoqc::gausslet {
#if defined(MAHOQC_ENABLE_MPFR)

// Exact branch record of one stage: class, pinned center and radius exponent.
// The caller authenticates it; no rounded bank is accepted.
struct Stage {
    FilterClass family = FilterClass::W220;
    std::vector<Dyadic> center;
    int exponent = -40;
};

struct LineSpec {
    std::vector<Stage> stages; // fine to coarse
    WidthRatio width;
};

// One unit 2^-bits per scaled observable after propagation, for centered
// moments through `order`, value, two derivatives and the Gram row sum.
struct Request {
    int bits = 0;
    int order = 0;
    Index radius_cap = 16384;
    Index sample_cap = 131072;
};

// Bounds for one polynomial weight (1+|n|)^m, in units of 2^-bits after the
// observable sensitivity. Each share is at most one quarter.
template <RealScalar Real> struct Shares {
    Real root, masks, convolutions;
    std::vector<Real> mask_stages, convolution_stages; // diagnostic: summands of the two sums
    Real residual;                                     // u of the weighted certificate
    Real root_error;                                   // of the inverse-root taps
    Real total_error;                                  // of the flattened amplitudes, not scaled
};

// Nonnegative side of one certified mask and the common radius of its taps.
template <RealScalar Real> struct MaskEvidence {
    std::vector<Real> taps;
    Real radius;
};

// Without a line `retry_bits` estimates the work precision for a fresh
// process and `reason` names the failed share. Never both.
template <RealScalar Real> struct Preparation {
    int retry_bits = 0;
    std::string_view reason;
    Sequence<Real> root;
    Amplitudes<Real> line; // the unweighted total error is all in the norm bound
    std::vector<Shares<Real>> shares;
    Real mass; // positive lower bound of the inverse-root sum
    // Diagnostics for the verification; they decide nothing here.
    std::vector<MaskEvidence<Real>> masks;
    Index samples = 0;  // of the last period
    Index cosines = 0;  // terms of all cosine sums
    Index products = 0; // of all residual and cascade convolutions
    Index exponentials = 0;
};

// Enclosures of GLT-EQ-101 for a destination with `bits` significand bits. The
// established MPFR context must have at least 64 more.
FineTable fine_table(WidthRatio width, int bits);

// GLT-EQ-002 and GLT-EQ-103 in the established MPFR context.
Preparation<MultiPrecision> prepare(const LineSpec& spec, const Request& request);
#endif
} // namespace mahoqc::gausslet
