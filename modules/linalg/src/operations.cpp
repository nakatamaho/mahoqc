// The non-template helpers of the operations of linalg, declared in
// operations_impl.hpp. See docs/design/linear-algebra.md, "Back ends".

#include "operations_impl.hpp"

#include "mahoqc/core/error.hpp"
#include "mahoqc/linalg/detail/checks.hpp"

#include <string>

namespace mahoqc::linalg::detail {

char transpose_option(Transpose transpose) {
    switch (transpose) {
    case Transpose::none:
        return 'N';
    case Transpose::transpose:
        return 'T';
    }
    fail("linalg: invalid Transpose value");
}

std::string dimensions_text(Index rows, Index columns) {
    return std::to_string(rows) + " by " + std::to_string(columns);
}

// Converts the status of a back-end routine into an Error.
void check_status(Index info, const char* routine) {
    if (info < 0) {
        fail(std::string("linalg: ") + routine + " reports an invalid argument " +
             std::to_string(-info));
    }
    if (info > 0) {
        throw Error(ErrorKind::numerical_failure, std::string("linalg: ") + routine +
                                                      " failed with status " +
                                                      std::to_string(info));
    }
}

} // namespace mahoqc::linalg::detail
