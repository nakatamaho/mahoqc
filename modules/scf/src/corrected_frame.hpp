#ifndef MAHOQC_SCF_CORRECTED_FRAME_HPP
#define MAHOQC_SCF_CORRECTED_FRAME_HPP

// Private to the module; a header of its own so that a test can give it frames that no
// eigensolver is known to return.

#include "mahoqc/core/decimal.hpp"
#include "mahoqc/core/error.hpp"
#include "mahoqc/linalg/metric.hpp"

#include <utility>

namespace mahoqc::scf::detail {

// SCF-EQ-006: corrects X until its defect is at most half the limit, by two steps at most, and
// refuses a result above the limit.
template <class R>
linalg::Matrix<R> corrected_frame(linalg::ConstMatrixView<R> s, linalg::Matrix<R> x, const R& limit) {
    linalg::MetricFrame<R> frame = linalg::orthonormalize<R>(s, std::move(x), limit / R(2));
    if (!(frame.defect <= limit)) {
        throw Error(ErrorKind::numerical_failure,
                    "SCF overlap reduction: metric loss after the correction, defect=" +
                        format_decimal(frame.defect) + " limit=" + format_decimal(limit));
    }
    return std::move(frame.vectors);
}

} // namespace mahoqc::scf::detail

#endif
