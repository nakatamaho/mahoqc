#include "test_support.hpp"

#include <thread>

int main() {
    using mahoqc::ErrorKind;
    using mahoqc::NumericalContext;
    return mahoqc::test::run([] {
        MAHOQC_CHECK(!mahoqc::numerical_context_established());
        MAHOQC_CHECK_THROWS(mahoqc::process_mpfr_precision_bits(), ErrorKind::internal_error);

        // A precision below the minimum is rejected and establishes nothing.
        MAHOQC_CHECK_THROWS(mahoqc::establish_numerical_context(NumericalContext{128}),
                            ErrorKind::invalid_input);
        MAHOQC_CHECK(!mahoqc::numerical_context_established());

        mahoqc::establish_numerical_context();
        MAHOQC_CHECK(mahoqc::numerical_context_established());
        MAHOQC_CHECK(mahoqc::process_mpfr_precision_bits() == mahoqc::default_mpfr_precision_bits);

        // The precision of the process cannot change; the same value is accepted.
        MAHOQC_CHECK_THROWS(mahoqc::establish_numerical_context(NumericalContext{512}),
                            ErrorKind::internal_error);
        mahoqc::establish_numerical_context(NumericalContext{mahoqc::default_mpfr_precision_bits});
        MAHOQC_CHECK(mahoqc::process_mpfr_precision_bits() == mahoqc::default_mpfr_precision_bits);

#if defined(MAHOQC_ENABLE_MPFR)
        MAHOQC_CHECK(mahoqc::MultiPrecision().precision() == mahoqc::default_mpfr_precision_bits);
        MAHOQC_CHECK(mpfr_get_default_rounding_mode() == MPFR_RNDN);
        MAHOQC_CHECK(mpfr_get_emin() == mahoqc::mpfr_exponent_minimum);
        MAHOQC_CHECK(mpfr_get_emax() == mahoqc::mpfr_exponent_maximum);
#endif

        // Another thread has no context until it establishes one, and then has
        // the precision of the process.
        bool established_before = true;
        bool rejected_other_precision = false;
        bool established_after = false;
        long thread_precision = 0;
        long thread_object_precision = 0;
        std::thread worker([&] {
            established_before = mahoqc::numerical_context_established();
            try {
                mahoqc::establish_numerical_context(NumericalContext{512});
            } catch (const mahoqc::Error& error) {
                rejected_other_precision = error.kind() == ErrorKind::internal_error;
            }
            mahoqc::establish_numerical_context();
            established_after = mahoqc::numerical_context_established();
            thread_precision = mahoqc::process_mpfr_precision_bits();
#if defined(MAHOQC_ENABLE_MPFR)
            thread_object_precision = mahoqc::MultiPrecision().precision();
#else
            thread_object_precision = thread_precision;
#endif
        });
        worker.join();
        MAHOQC_CHECK(!established_before);
        MAHOQC_CHECK(rejected_other_precision);
        MAHOQC_CHECK(established_after);
        MAHOQC_CHECK(thread_precision == mahoqc::default_mpfr_precision_bits);
        MAHOQC_CHECK(thread_object_precision == mahoqc::default_mpfr_precision_bits);
    });
}
