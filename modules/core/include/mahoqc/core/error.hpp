#ifndef MAHOQC_CORE_ERROR_HPP
#define MAHOQC_CORE_ERROR_HPP

#include <stdexcept>
#include <string>
#include <string_view>

namespace mahoqc {

// The kinds of failure. See docs/design/runtime-model.md, "Errors".
enum class ErrorKind {
    invalid_input,
    unsupported,
    not_converged,
    numerical_failure,
    io_failure,
    internal_error,
};

// The name of an error kind as it is written to the output document.
std::string_view to_string(ErrorKind kind) noexcept;

// The only exception type MahoQC library code throws on its own account.
class Error : public std::runtime_error {
  public:
    Error(ErrorKind kind, const std::string& message);

    // `location` is the path of the offending item in the input document,
    // for example "system.charge".
    Error(ErrorKind kind, const std::string& message, std::string location);

    ErrorKind kind() const noexcept { return kind_; }

    // Empty when the error has no location in the input document.
    const std::string& location() const noexcept { return location_; }

  private:
    ErrorKind kind_;
    std::string location_;
};

} // namespace mahoqc

#endif
