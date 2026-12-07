#ifndef MAHOQC_LINALG_BACKEND_CONTROL_HPP
#define MAHOQC_LINALG_BACKEND_CONTROL_HPP

// Process-wide settings and identification of the BLAS and LAPACK library. See
// docs/design/linear-algebra.md, "Back-end threads and identity", and
// docs/design/runtime-model.md, "Threads".
//
// The settings are global to the process. An executable makes them from its
// main thread before any operation of linalg runs. The MPLAPACK back ends, for
// binary128 and mpfr, are serial and have no setting.

#include "mahoqc/core/index.hpp"

#include <string>

namespace mahoqc::linalg {

// Sets the number of threads the BLAS and LAPACK library may use.
//
// `count` below 1 throws an Error of kind invalid_input. When the library
// provides openblas_set_num_threads, which the build detects at configure
// time, it is called with `count`; a count above the range of int throws an
// Error of kind invalid_input. The library may use fewer threads than
// requested; backend_threads() reports the number in effect.
//
// Without that function, a count of 1 is accepted when the build declares the
// library serial (CMake option MAHOQC_BLAS_SERIAL); any other request throws an
// Error of kind unsupported that names the missing control.
void set_backend_threads(Index count);

// The number of threads the BLAS and LAPACK library uses: the value of
// openblas_get_num_threads when the library provides it, and 1 for a library
// declared serial. Otherwise throws an Error of kind unsupported.
Index backend_threads();

// A description of the BLAS and LAPACK library for the output: the file names
// of the libraries found at configure time, without their directories, and,
// when the library provides openblas_get_config, the configuration string it
// returns.
std::string backend_description();

} // namespace mahoqc::linalg

#endif
