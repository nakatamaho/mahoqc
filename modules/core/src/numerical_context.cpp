#include "mahoqc/core/numerical_context.hpp"

#include "mahoqc/core/error.hpp"
#include "mahoqc/core/real_types.hpp"

#include <atomic>
#include <cfenv>
#include <string>

namespace mahoqc {

namespace {

// Zero until the first call of establish_numerical_context.
std::atomic<long> process_precision{0};

thread_local bool thread_established = false;

} // namespace

void establish_numerical_context(const NumericalContext& context) {
    const long requested = context.mpfr_precision_bits;
    if (requested < minimum_mpfr_precision_bits) {
        throw Error(ErrorKind::invalid_input,
                    "The precision of the mpfr scalar type must be at least " +
                        std::to_string(minimum_mpfr_precision_bits) + " bits; " +
                        std::to_string(requested) + " bits were requested");
    }
#if defined(MAHOQC_ENABLE_MPFR)
    if (requested > MPFR_PREC_MAX) {
        throw Error(ErrorKind::invalid_input, "The requested precision of the mpfr scalar type, " +
                                                  std::to_string(requested) +
                                                  " bits, exceeds the limit of the MPFR library");
    }
#endif

    long expected = 0;
    if (!process_precision.compare_exchange_strong(expected, requested) && expected != requested) {
        throw Error(ErrorKind::internal_error,
                    "The numerical context was established with " + std::to_string(expected) +
                        " bits and cannot be changed to " + std::to_string(requested) + " bits");
    }

    if (std::fesetround(FE_TONEAREST) != 0) {
        throw Error(ErrorKind::internal_error, "Rounding to nearest could not be selected");
    }

#if defined(MAHOQC_ENABLE_MPFR)
    // Let the wrapper apply its first-use policy now, so that it does not
    // overwrite the settings below later.
    mpfrxx::initialize_thread_defaults();
    mpfrxx::set_default_precision_bits(static_cast<mpfr_prec_t>(requested));
    mpfrxx::set_default_rounding_mode(MPFR_RNDN);
    mpfrxx::set_default_exponent_range(static_cast<mpfr_exp_t>(mpfr_exponent_minimum),
                                       static_cast<mpfr_exp_t>(mpfr_exponent_maximum));
    // The complex type has defaults of its own, which the wrapper would read
    // from the environment at its first use. Apply that first-use policy now
    // and then replace whatever it installed.
    mpfrxx::initialize_mpc_defaults_for_current_thread();
    mpfrxx::set_default_mpc_precision_bits(static_cast<mpfr_prec_t>(requested));
    mpfrxx::set_default_mpc_rounding_mode(MPFR_RNDN);

    if (mpfr_get_default_prec() != static_cast<mpfr_prec_t>(requested) ||
        mpfr_get_default_rounding_mode() != MPFR_RNDN || mpfr_get_emin() != mpfr_exponent_minimum ||
        mpfr_get_emax() != mpfr_exponent_maximum ||
        mpfrxx::default_mpc_real_precision_bits() != static_cast<mpfr_prec_t>(requested) ||
        mpfrxx::default_mpc_imag_precision_bits() != static_cast<mpfr_prec_t>(requested) ||
        mpfrxx::default_mpc_real_rounding_mode() != MPFR_RNDN ||
        mpfrxx::default_mpc_imag_rounding_mode() != MPFR_RNDN) {
        throw Error(ErrorKind::internal_error,
                    "The MPFR library did not accept the numerical context");
    }
#endif

    thread_established = true;
}

bool numerical_context_established() noexcept { return thread_established; }

long process_mpfr_precision_bits() {
    if (!thread_established) {
        throw Error(ErrorKind::internal_error,
                    "The calling thread has not established the numerical context");
    }
    return process_precision.load();
}

} // namespace mahoqc
