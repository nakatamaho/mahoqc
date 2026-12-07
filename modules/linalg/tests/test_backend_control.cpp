// Tests of the back-end settings of linalg: the thread count and the
// description of the library. See backend_control.hpp and
// docs/design/linear-algebra.md, "Back-end threads and identity".
//
// CTest runs this program with OPENBLAS_NUM_THREADS=1 and, in the
// hostile-environment variant, with OPENBLAS_NUM_THREADS=8. In the latter the
// library starts with more than one thread on a machine with more than one
// processor, and set_backend_threads(1) must override the environment.

#include "test_support.hpp"

#include "mahoqc/linalg/backend_control.hpp"
#include "mahoqc/linalg/matrix.hpp"
#include "mahoqc/linalg/operations.hpp"
#include "mahoqc/linalg/vector.hpp"

#include <cstdlib>
#include <string>
#include <string_view>
#include <thread>

#if defined(__linux__)
#include <dirent.h>
#endif

namespace {

using mahoqc::ErrorKind;
using mahoqc::Index;
using mahoqc::linalg::backend_description;
using mahoqc::linalg::backend_threads;
using mahoqc::linalg::Matrix;
using mahoqc::linalg::multiply;
using mahoqc::linalg::set_backend_threads;
using mahoqc::linalg::symmetric_eigen;
using mahoqc::linalg::Transpose;
using mahoqc::linalg::Vector;
namespace math = mahoqc::math;

#if defined(__linux__)
// The number of threads of the process: the entries of /proc/self/task.
// Returns -1 when the directory cannot be read.
Index thread_count() {
    DIR* directory = opendir("/proc/self/task");
    if (directory == nullptr) {
        return -1;
    }
    Index count = 0;
    while (const dirent* entry = readdir(directory)) {
        if (entry->d_name[0] != '.') {
            ++count;
        }
    }
    closedir(directory);
    return count;
}
#endif

// A product and an eigendecomposition large enough for a threaded library to
// divide among threads.
template <typename Real> void exercise_back_end() {
    const Index order = 256;
    Matrix<Real> left(order, order);
    Matrix<Real> right(order, order);
    for (Index index = 0; index < order; ++index) {
        left(index, index) = Real(1);
        right(index, index) = Real(2);
    }
    Matrix<Real> result(order, order);
    multiply(Transpose::none, Transpose::none, Real(1), left, right, Real(0), result);
    MAHOQC_CHECK(result(order - 1, order - 1) == Real(2) && result(0, order - 1) == Real(0));

    Matrix<Real> matrix(64, 64);
    for (Index index = 0; index < 64; ++index) {
        matrix(index, index) = math::from_integer<Real>(index);
    }
    Vector<Real> eigenvalues(64);
    symmetric_eigen(matrix, eigenvalues);
    MAHOQC_CHECK(eigenvalues(0) == Real(0) && eigenvalues(63) == math::from_integer<Real>(63));
}

void test_invalid_counts() {
    MAHOQC_CHECK_THROWS(set_backend_threads(0), ErrorKind::invalid_input);
    MAHOQC_CHECK_THROWS(set_backend_threads(-1), ErrorKind::invalid_input);
}

void test_one_thread() {
    const Index initial = backend_threads();
    const char* environment = std::getenv("OPENBLAS_NUM_THREADS");
    const bool hostile = environment != nullptr && std::string_view(environment) == "8";
    if (hostile && std::thread::hardware_concurrency() > 1) {
        // The environment took effect, so the check below shows that the
        // setting overrides it.
        MAHOQC_CHECK(initial > 1);
    }

    set_backend_threads(1);
    MAHOQC_CHECK(backend_threads() == 1);

#if defined(__linux__)
    // No thread is created by the operations. A threaded library may have
    // created its threads when it was loaded; they are counted in `before`.
    const Index before = thread_count();
    MAHOQC_CHECK(before >= 1);
    exercise_back_end<mahoqc::Binary32>();
    exercise_back_end<mahoqc::Binary64>();
    const Index after = thread_count();
    MAHOQC_CHECK(after <= before);
#else
    exercise_back_end<mahoqc::Binary64>();
#endif
    MAHOQC_CHECK(backend_threads() == 1);

    // Two threads may be granted or limited to one by the library; the
    // setting is then restored.
    set_backend_threads(2);
    const Index two = backend_threads();
    MAHOQC_CHECK(two >= 1 && two <= 2);
    set_backend_threads(1);
    MAHOQC_CHECK(backend_threads() == 1);
}

void test_description() {
    const std::string description = backend_description();
    const std::string prefix = "BLAS and LAPACK: ";
    MAHOQC_CHECK(description.rfind(prefix, 0) == 0);
    MAHOQC_CHECK(description.size() > prefix.size());
    // The library names carry no directory.
    const std::string libraries = description.substr(0, description.find(';'));
    MAHOQC_CHECK(libraries.find('/') == std::string::npos);
    std::cerr << description << "\n";
}

} // namespace

int main() {
    return mahoqc::test::run(
        [] {
            test_invalid_counts();
            test_one_thread();
            test_description();
        },
        false);
}
