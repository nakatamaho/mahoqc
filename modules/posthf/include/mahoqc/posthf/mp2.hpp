#ifndef MAHOQC_POSTHF_MP2_HPP
#define MAHOQC_POSTHF_MP2_HPP

#include "mahoqc/core/index.hpp"

namespace mahoqc::posthf {

// Additional rank-four storage only; both fields are zero for no work.
struct Mp2BatchPlan {
    Index batch_width{};
    Index peak_payload_bytes{};
};

} // namespace mahoqc::posthf

#endif
