#include "test_support.hpp"

#include <string>

int main() {
    using mahoqc::Error;
    using mahoqc::ErrorKind;
    return mahoqc::test::run([] {
        MAHOQC_CHECK(mahoqc::to_string(ErrorKind::invalid_input) == "invalid_input");
        MAHOQC_CHECK(mahoqc::to_string(ErrorKind::unsupported) == "unsupported");
        MAHOQC_CHECK(mahoqc::to_string(ErrorKind::not_converged) == "not_converged");
        MAHOQC_CHECK(mahoqc::to_string(ErrorKind::numerical_failure) == "numerical_failure");
        MAHOQC_CHECK(mahoqc::to_string(ErrorKind::io_failure) == "io_failure");
        MAHOQC_CHECK(mahoqc::to_string(ErrorKind::internal_error) == "internal_error");

        const Error plain(ErrorKind::io_failure, "The file could not be read");
        MAHOQC_CHECK(plain.kind() == ErrorKind::io_failure);
        MAHOQC_CHECK(std::string(plain.what()) == "The file could not be read");
        MAHOQC_CHECK(plain.location().empty());

        const Error located(ErrorKind::invalid_input, "The charge is not an integer",
                            "system.charge");
        MAHOQC_CHECK(located.kind() == ErrorKind::invalid_input);
        MAHOQC_CHECK(located.location() == "system.charge");
    });
}
