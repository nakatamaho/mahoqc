# io interop fixture

Documents written by the `io` module itself, read by
[`../../../test_regression_tools.py`](../../../test_regression_tools.py) to check
that the regression tools read real `io` output exactly: one directory per
scalar type (`binary32`, `binary64`, `binary128`, `mpfr-256`), each holding the
input document and XYZ file the generator wrote, the output document `io`
produced from them, the side-car files in `files/`, and `oracle.txt`, the exact
value of every array element in MPFR's hexadecimal form.

The generator is [`generate.cpp`](generate.cpp). It needs a build with binary128
and mpfr enabled. The committed files were produced from the `build/pi-full`
build tree (configured with `-DMAHOQC_ENABLE_BINARY128=ON -DMAHOQC_ENABLE_MPFR=ON`
and the MPLAPACK options of the project) with these commands, run from the
repository root:

```bash
B=build/pi-full
c++ -DGMPXX_MKII_DEFAULT_CONTEXT_MODE=GMPXX_MKII_DEFAULT_CONTEXT_EXTERNAL_PROVIDER \
    -DMAHOQC_ENABLE_BINARY128 -DMAHOQC_ENABLE_MPFR -DMAHOQC_SANITIZERS \
    -DMPFR_WANT_FLOAT128 -DMPLAPACK_BUILD_WITH_MPFR \
    -Imodules/io/include -Imodules/core/include \
    -isystem <mplapack install>/include/mplapack \
    -std=c++20 -ffp-contract=off -fsanitize=address,undefined -fno-sanitize-recover=all \
    -o /tmp/generate tests/fixtures/regression-tools/io/generate.cpp \
    $B/modules/io/libmahoqc_io.a $B/modules/core/libmahoqc_core.a -lmpc -lmpfr -lgmp
F=tests/fixtures/regression-tools/io
for t in binary32 binary64 binary128; do /tmp/generate $F/$t $t; done
/tmp/generate $F/mpfr-256 mpfr
```

The sanitizer options match those the `build/pi-full` libraries were compiled
with. The output documents record the source revision, compiler, libraries, and
processor of the generating build; the tests do not depend on those values.
Regenerate the fixture when the output format of `io` changes.
