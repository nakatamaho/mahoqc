#!/usr/bin/env bash
set -euo pipefail

repository_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"

required_files=(
    AGENTS.md
    LICENSE
    README.md
    ROADMAP.md
    CONTRIBUTING.md
    SOURCE_INDEPENDENCE.md
    CMakeLists.txt
    CMakePresets.json
    .gitattributes
    .gitignore
    .editorconfig
    .clang-format
    docs/README.md
    docs/notes/README.md
    docs/derivations/README.md
    docs/formulation/README.md
    docs/formulation/notation.md
    docs/design/README.md
    docs/design/architecture.md
    docs/design/code-naming.md
    docs/verification/README.md
    docs/references/README.md
    docs/references/bibliography.md
    docs/provenance/README.md
    docs/provenance/derivation-map.md
    docs/provenance/equation-id-prefixes.md
    docs/provenance/equation-id-registry.tsv
    docs/provenance/contribution-record-template.md
    modules/README.md
    apps/README.md
    regressions/README.md
    regressions/M000000/README.md
    samples/README.md
    samples/M000000/README.md
    tests/README.md
    tools/check-repository-policy.sh
    tools/check-equation-ids.py
    tools/check-doc-links.py
    tools/check-markdown-math.py
    tools/check-manual.py
    docs/manual/README.md
    .github/PULL_REQUEST_TEMPLATE.md
    .github/workflows/ci.yml
)

echo "Checking required repository policy files"
for relative_path in "${required_files[@]}"; do
    if [[ ! -f "${repository_root}/${relative_path}" ]]; then
        echo "Missing required file: ${relative_path}" >&2
        exit 1
    fi
done

if ! git -C "${repository_root}" check-ignore -q --no-index local/.policy-check-sentinel; then
    echo "The /local/ directory is not ignored by Git" >&2
    exit 1
fi
echo "The /local/ directory is ignored"

tracked_local="$(git -C "${repository_root}" ls-files -- 'local/**')"
if [[ -n "${tracked_local}" ]]; then
    echo "Tracked files exist under /local/:" >&2
    printf '%s\n' "${tracked_local}" >&2
    exit 1
fi
echo "No tracked files exist under /local/"

tracked_reference_documents="$(git -C "${repository_root}" ls-files | awk 'tolower($0) ~ /\.(pdf|epub|djvu)$/ { print }')"
if [[ -n "${tracked_reference_documents}" ]]; then
    echo "Reference-document files are tracked and require redistribution-rights review:" >&2
    printf '%s\n' "${tracked_reference_documents}" >&2
    exit 1
fi
echo "No tracked .pdf, .epub, or .djvu files found"

# The files hashed by a basis-set provenance record must not have their line
# ends changed by Git: the data files, the reference files, and the license
# file of every basis-set data directory carry the attribute -text
# (.gitattributes; docs/design/basis.md, "Data directory").
hashed_files=()
for directory in modules/basis/data/bse tests/fixtures/basis-data/valid; do
    for path in "${repository_root}/${directory}"/*.json "${repository_root}/${directory}/BSE-LICENSE.txt"; do
        [[ -e "${path}" ]] || continue
        name="$(basename -- "${path}")"
        case "${name}" in
            index.json | *.provenance.json) continue ;;
        esac
        hashed_files+=("${directory}/${name}")
    done
done
for relative_path in "${hashed_files[@]}"; do
    attribute="$(git -C "${repository_root}" check-attr text -- "${relative_path}")"
    if [[ "${attribute}" != "${relative_path}: text: unset" ]]; then
        echo "The hashed basis-set file ${relative_path} must be marked -text in .gitattributes: ${attribute}" >&2
        exit 1
    fi
done
echo "The ${#hashed_files[@]} hashed basis-set files are marked -text"

python3 "${repository_root}/tools/check-equation-ids.py"
python3 "${repository_root}/tools/check-doc-links.py"
python3 "${repository_root}/tools/check-markdown-math.py"
python3 "${repository_root}/tools/check-manual.py"

echo "Repository policy checks passed"
