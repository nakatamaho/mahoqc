# The linalg module: dense containers and views, and the dispatch of operations
# to BLAS, LAPACK, and MPLAPACK. See docs/design/linear-algebra.md.

# BLAS and LAPACK with 64-bit integers (ILP64) for binary32 and binary64. The
# vendor can be chosen with BLA_VENDOR; any library found must be ILP64.
set(BLA_SIZEOF_INTEGER 8)
find_package(LAPACK REQUIRED)

option(MAHOQC_BLAS_SERIAL
       "Declare that the BLAS and LAPACK library runs in the calling thread only. Needed when the library provides no openblas_set_num_threads"
       OFF)

# An ILP64 library can export the same symbol names as an LP64 one, so the width
# is verified by running a probe linked exactly as the module is, through
# LAPACK::LAPACK. The probe prints "ILP64" and nothing else on standard output
# when every check passes; a reference xerbla ends the program with status 0
# after a rejected argument, so the output is required as well as the status.
try_run(
    mahoqc_lapack_ilp64_run_result mahoqc_lapack_ilp64_compile_result
    SOURCES ${PROJECT_SOURCE_DIR}/cmake/check_lapack_ilp64.cpp
    LINK_LIBRARIES LAPACK::LAPACK
    NO_CACHE
    COMPILE_OUTPUT_VARIABLE mahoqc_lapack_ilp64_compile_output
    RUN_OUTPUT_STDOUT_VARIABLE mahoqc_lapack_ilp64_run_stdout
    RUN_OUTPUT_STDERR_VARIABLE mahoqc_lapack_ilp64_run_stderr
)
if(NOT mahoqc_lapack_ilp64_compile_result)
    message(FATAL_ERROR "The ILP64 probe could not be built against ${LAPACK_LIBRARIES}:\n"
                        "${mahoqc_lapack_ilp64_compile_output}")
endif()
string(STRIP "${mahoqc_lapack_ilp64_run_stdout}" mahoqc_lapack_ilp64_verdict)
if(NOT mahoqc_lapack_ilp64_run_result STREQUAL "0" OR NOT mahoqc_lapack_ilp64_verdict STREQUAL "ILP64")
    message(FATAL_ERROR "BLAS and LAPACK must use 64-bit integers (ILP64). The library "
                        "${LAPACK_LIBRARIES} failed the probe (exit status "
                        "${mahoqc_lapack_ilp64_run_result}).\n"
                        "Standard output:\n${mahoqc_lapack_ilp64_run_stdout}\n"
                        "Standard error:\n${mahoqc_lapack_ilp64_run_stderr}")
endif()
message(STATUS "BLAS and LAPACK (ILP64): ${LAPACK_LIBRARIES}")

# Thread control and identification. Each check links a small program through
# LAPACK::LAPACK; the results are not cached, so a change of library is seen.
try_compile(
    mahoqc_linalg_openblas_threads
    SOURCE_FROM_CONTENT check_openblas_threads.cpp
    [[
extern "C" void openblas_set_num_threads(int num_threads);
extern "C" int openblas_get_num_threads(void);
int main() {
    openblas_set_num_threads(1);
    return openblas_get_num_threads() == 1 ? 0 : 1;
}
]]
    LINK_LIBRARIES LAPACK::LAPACK
    NO_CACHE
)
try_compile(
    mahoqc_linalg_openblas_config
    SOURCE_FROM_CONTENT check_openblas_config.cpp
    [[
extern "C" char* openblas_get_config(void);
int main() { return openblas_get_config() == nullptr ? 1 : 0; }
]]
    LINK_LIBRARIES LAPACK::LAPACK
    NO_CACHE
)
if(mahoqc_linalg_openblas_threads)
    set(MAHOQC_LINALG_OPENBLAS_THREADS 1)
    message(STATUS "BLAS and LAPACK thread control: openblas_set_num_threads")
elseif(MAHOQC_BLAS_SERIAL)
    set(MAHOQC_LINALG_OPENBLAS_THREADS 0)
    message(STATUS "BLAS and LAPACK thread control: none; the library is declared serial")
else()
    set(MAHOQC_LINALG_OPENBLAS_THREADS 0)
    message(WARNING "The BLAS and LAPACK library provides no openblas_set_num_threads and is "
                    "not declared serial (MAHOQC_BLAS_SERIAL). linalg::set_backend_threads "
                    "throws an Error of kind unsupported in this build.")
endif()
if(mahoqc_linalg_openblas_config)
    set(MAHOQC_LINALG_OPENBLAS_CONFIG 1)
else()
    set(MAHOQC_LINALG_OPENBLAS_CONFIG 0)
endif()
if(MAHOQC_BLAS_SERIAL)
    set(MAHOQC_LINALG_BLAS_SERIAL 1)
else()
    set(MAHOQC_LINALG_BLAS_SERIAL 0)
endif()

# The library file names without directories, so that no path of the build
# machine reaches the output. Linker options such as -lm are not library files
# and are left out.
set(mahoqc_linalg_library_files "")
foreach(mahoqc_linalg_library IN LISTS LAPACK_LIBRARIES)
    if(NOT mahoqc_linalg_library MATCHES "^-")
        get_filename_component(mahoqc_linalg_library_file "${mahoqc_linalg_library}" NAME)
        list(APPEND mahoqc_linalg_library_files "${mahoqc_linalg_library_file}")
    endif()
endforeach()
list(JOIN mahoqc_linalg_library_files ", " MAHOQC_LINALG_LIBRARY_FILES)
string(REPLACE "\\" "\\\\" MAHOQC_LINALG_LIBRARY_FILES "${MAHOQC_LINALG_LIBRARY_FILES}")
string(REPLACE "\"" "\\\"" MAHOQC_LINALG_LIBRARY_FILES "${MAHOQC_LINALG_LIBRARY_FILES}")
configure_file(src/backend_configuration.hpp.in
               ${CMAKE_CURRENT_BINARY_DIR}/generated/backend_configuration.hpp @ONLY)

set(mahoqc_linalg_sources
    src/backend_blas.cpp
    src/backend_control.cpp
    src/davidson.cpp
    src/metric.cpp
    src/operations.cpp
    src/operations_instances.cpp
    src/symmetric_solver.cpp
    src/thin_svd.cpp
)
if(MAHOQC_ENABLE_BINARY128)
    find_package(mplapack REQUIRED COMPONENTS binary128)
    list(APPEND mahoqc_linalg_sources src/backend_mplapack_binary128.cpp)
endif()
if(MAHOQC_ENABLE_MPFR)
    # mplapack::mplapack_mpfr is linked through mahoqc_scalar_types.
    list(APPEND mahoqc_linalg_sources src/backend_mplapack_mpfr.cpp)
endif()

add_library(mahoqc_linalg ${mahoqc_linalg_sources})
add_library(mahoqc::linalg ALIAS mahoqc_linalg)

target_include_directories(mahoqc_linalg PUBLIC ${CMAKE_CURRENT_SOURCE_DIR}/include
                                         PRIVATE ${CMAKE_CURRENT_BINARY_DIR}/generated)
target_compile_features(mahoqc_linalg PUBLIC cxx_std_20)
target_link_libraries(mahoqc_linalg PUBLIC mahoqc::core PRIVATE LAPACK::LAPACK mahoqc_warnings)
if(MAHOQC_ENABLE_BINARY128)
    target_link_libraries(mahoqc_linalg PRIVATE mplapack::mplapack_binary128)
endif()

add_subdirectory(tests)
