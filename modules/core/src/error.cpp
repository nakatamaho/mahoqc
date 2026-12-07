#include "mahoqc/core/error.hpp"

#include <utility>

namespace mahoqc {

std::string_view to_string(ErrorKind kind) noexcept {
    switch (kind) {
    case ErrorKind::invalid_input:
        return "invalid_input";
    case ErrorKind::unsupported:
        return "unsupported";
    case ErrorKind::not_converged:
        return "not_converged";
    case ErrorKind::numerical_failure:
        return "numerical_failure";
    case ErrorKind::io_failure:
        return "io_failure";
    case ErrorKind::internal_error:
        return "internal_error";
    }
    return "internal_error";
}

Error::Error(ErrorKind kind, const std::string& message)
    : std::runtime_error(message), kind_(kind) {}

Error::Error(ErrorKind kind, const std::string& message, std::string location)
    : std::runtime_error(message), kind_(kind), location_(std::move(location)) {}

} // namespace mahoqc
