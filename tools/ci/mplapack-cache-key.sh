#!/usr/bin/env bash
# Prints the cache key for the MPLAPACK installation that
# tools/ci/build-mplapack.sh builds on this machine. The key covers every input
# of that build outside the downloaded archives:
#
#   - the operating system release and the machine architecture;
#   - the C and C++ compilers (CC and CXX, by default gcc and g++, as in
#     build-mplapack.sh), by their version output;
#   - the CMake version;
#   - the installed versions of the Debian packages libgmp-dev, libmpfr-dev, and
#     libmpc-dev, whose headers are compiled into the static libraries;
#   - the contents of build-mplapack.sh, which holds every build setting and the
#     SHA-256 values of the archives, and of this script.
#
# The description of these inputs is written to standard error; the key, a
# readable prefix followed by the SHA-256 value of the description, to standard
# output. CI computes the key in every job that uses the installation and
# requires it to equal the key of the job that built or found it.
#
# Usage:
#   tools/ci/mplapack-cache-key.sh

set -euo pipefail

fail() {
    echo "mplapack-cache-key.sh: error: $*" >&2
    exit 1
}

[[ $# -eq 0 ]] || { echo "Usage: $0" >&2; exit 2; }

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
cc="${CC:-gcc}"
cxx="${CXX:-g++}"

# Prints the first line of a command's output.
first_line() {
    local output
    output="$("$@")" || fail "$* failed"
    printf '%s\n' "${output%%$'\n'*}"
}

# Prints the version of an installed Debian package.
package_version() {
    local status
    status="$(dpkg-query -W -f '${db:Status-Status}' "$1" 2> /dev/null)" \
        || fail "the package $1 is not known to dpkg"
    [[ "${status}" == "installed" ]] || fail "the package $1 is not installed"
    dpkg-query -W -f '${Version}' "$1"
}

file_sha256() {
    sha256sum -- "$1" | cut -d ' ' -f 1
}

[[ -r /etc/os-release ]] || fail "/etc/os-release is missing"
# shellcheck source=/dev/null
os_id="$(. /etc/os-release && echo "${ID}")"
# shellcheck source=/dev/null
os_version="$(. /etc/os-release && echo "${VERSION_ID}")"
architecture="$(uname -m)"
cxx_version="$("${cxx}" -dumpfullversion)" || fail "${cxx} -dumpfullversion failed"

# Each value is assigned on its own, so that a failure stops the script.
c_compiler="$(first_line "${cc}" --version)"
cxx_compiler="$(first_line "${cxx}" --version)"
cmake_version="$(first_line cmake --version)"
gmp_version="$(package_version libgmp-dev)"
mpfr_version="$(package_version libmpfr-dev)"
mpc_version="$(package_version libmpc-dev)"
build_script_sha256="$(file_sha256 "${script_dir}/build-mplapack.sh")"
key_script_sha256="$(file_sha256 "${script_dir}/mplapack-cache-key.sh")"

description="os=${os_id} ${os_version}
architecture=${architecture}
c_compiler=${c_compiler}
cxx_compiler=${cxx_compiler}
cmake=${cmake_version}
libgmp-dev=${gmp_version}
libmpfr-dev=${mpfr_version}
libmpc-dev=${mpc_version}
build-mplapack.sh=${build_script_sha256}
mplapack-cache-key.sh=${key_script_sha256}"

echo "${description}" >&2
digest="$(printf '%s\n' "${description}" | sha256sum | cut -d ' ' -f 1)"
echo "mplapack-${os_id}-${os_version}-${architecture}-cxx-${cxx_version}-${digest}"
