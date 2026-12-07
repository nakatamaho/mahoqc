#include "test_support.hpp"

#include <cfenv>
#include <thread>

namespace {

// Puts the calling thread into a state that differs from the numerical context
// in every item the context covers.
void disturb_numerical_state() {
    std::fesetround(FE_UPWARD);
#if defined(MAHOQC_ENABLE_MPFR)
    mpfr_set_default_prec(100);
    mpfr_set_default_rounding_mode(MPFR_RNDZ);
    mpfr_set_emin(-1000);
    mpfr_set_emax(1000);
    mpfrxx::set_default_mpc_precision_bits(64, 80);
    mpfrxx::set_default_mpc_rounding_mode(MPFR_RNDU, MPFR_RNDD);
#endif
}

// Whether the state of the calling thread is the specified numerical context
// with the default precision.
bool context_is_as_specified() {
    bool result = std::fegetround() == FE_TONEAREST;
#if defined(MAHOQC_ENABLE_MPFR)
    const long precision = mahoqc::default_mpfr_precision_bits;
    result = result && mpfr_get_default_prec() == precision;
    result = result && mpfr_get_default_rounding_mode() == MPFR_RNDN;
    result = result && mpfr_get_emin() == mahoqc::mpfr_exponent_minimum;
    result = result && mpfr_get_emax() == mahoqc::mpfr_exponent_maximum;
    result = result && mahoqc::MultiPrecision().precision() == precision;
    const mahoqc::ComplexMultiPrecision complex_value;
    result = result && complex_value.real_precision() == precision;
    result = result && complex_value.imag_precision() == precision;
    result = result && mpfrxx::default_mpc_real_rounding_mode() == MPFR_RNDN;
    result = result && mpfrxx::default_mpc_imag_rounding_mode() == MPFR_RNDN;
    // The wrapper divides with rounding to nearest.
    const mahoqc::MultiPrecision third = mahoqc::MultiPrecision(1) / mahoqc::MultiPrecision(3);
    mahoqc::MultiPrecision expected_third(1);
    mpfr_div_ui(expected_third.get_mpfr_t(), expected_third.get_mpfr_t(), 3, MPFR_RNDN);
    result = result && third == expected_third;
#endif
    return result;
}

} // namespace

int main() {
    using mahoqc::ErrorKind;
    using mahoqc::NumericalContext;
    return mahoqc::test::run([] {
        MAHOQC_CHECK(!mahoqc::numerical_context_established());
        MAHOQC_CHECK_THROWS(mahoqc::process_mpfr_precision_bits(), ErrorKind::internal_error);

        // Disturb everything the context is responsible for, so that the checks
        // below fail unless establish_numerical_context really sets it.
        disturb_numerical_state();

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

        MAHOQC_CHECK(context_is_as_specified());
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
        bool thread_context_as_specified = false;
        long thread_precision = 0;
        long thread_object_precision = 0;
        std::thread worker([&] {
            established_before = mahoqc::numerical_context_established();
            disturb_numerical_state();
            try {
                mahoqc::establish_numerical_context(NumericalContext{512});
            } catch (const mahoqc::Error& error) {
                rejected_other_precision = error.kind() == ErrorKind::internal_error;
            }
            mahoqc::establish_numerical_context();
            established_after = mahoqc::numerical_context_established();
            thread_context_as_specified = context_is_as_specified();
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
        MAHOQC_CHECK(thread_context_as_specified);
        MAHOQC_CHECK(thread_precision == mahoqc::default_mpfr_precision_bits);
        MAHOQC_CHECK(thread_object_precision == mahoqc::default_mpfr_precision_bits);
    });
}
