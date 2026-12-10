#!/usr/bin/env python3
"""Import one basis set from the Basis Set Exchange into the MahoQC data directory.

docs/design/basis.md, "Import procedure" and "Network rules". Run with
`python3 -I`; the tool uses the Python standard library only.

    python3 -I tools/import-basis-set.py --name <name> --version <n> --imported-by <who>
        [--data-dir <dir>] [--offline] [--proxy-from-environment]
    python3 -I tools/import-basis-set.py --name <name> --version <n> --imported-by <who>
        --from-file <data.json> --references-from-file <references.json> --obtained <text>
        [--data-dir <dir>] [--offline] [--proxy-from-environment]
    python3 -I tools/import-basis-set.py --license --revision <commit> --imported-by <who>
        [--data-dir <dir>] [--proxy-from-environment]

The steps of the procedure: the tool refuses a basis-set import while
BSE-LICENSE.txt is missing (step 1); forms the MahoQC name and stem and
refuses a name or stem already in the index (step 2); retrieves the data file
and the reference file from the programming interface of the Basis Set
Exchange, or copies them with --from-file (step 3); checks them, independently
of the C++ reader, before anything is written, and prints the normalization
sum of GBS-EQ-007 of every shell as a diagnostic (step 4); verifies each DOI
against its Crossref record (step 5); moves the files into the data
directory, writes the provenance record, and inserts the index entry (step
6); and runs tools/check-basis-data.py on the directory (step 7). Steps 8 and
9 (source fidelity and the commit) are the importer's.

The tool refuses to run when this file differs from the commit of the
repository it runs from, so that retrieval.tool_revision identifies it.

Everything downloaded is data: it is decoded as UTF-8 and parsed by json.loads
only, never imported, evaluated, or executed. Requests pass the URL policy,
use a verifying TLS context, follow no redirect, and have a timeout and a
size limit. File names come only from the stem of the validated --name and
from the fixed names index.json and BSE-LICENSE.txt.

At the end the tool prints a summary of the references: the DOIs that were
not verified (recorded without doi) and the entries without a DOI. The
publication of the Basis Set Exchange is recorded with the DOI verification
date stated by its entry in docs/references/bibliography.md.

The functions url_policy, NoRedirectHandler, the request-path builders,
tls_context, make_opener, read_limited, parse_json, crossref_agrees,
publications_of, and bse_publication are tested without the network by
tests/test_import_basis_set.py; tools/check-basis-data.py uses url_policy and
the name rules.

Exit status: 0 imported, 1 refused or failed (nothing written), 2 usage error.
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import os
import re
import shutil
import ssl
import subprocess
import sys
import tempfile
import urllib.error
import urllib.parse
import urllib.request
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path

TOOL = Path(__file__).resolve()
REPOSITORY = TOOL.parent.parent
TOOL_RELATIVE = "tools/import-basis-set.py"
DEFAULT_DATA_DIRECTORY = REPOSITORY / "modules" / "basis" / "data" / "bse"

BSE_HOST = "www.basissetexchange.org"
CROSSREF_HOST = "api.crossref.org"
GITHUB_RAW_HOST = "raw.githubusercontent.com"
LICENSE_PATH = re.compile(r"/MolSSI-BSE/basis_set_exchange/([0-9a-f]{40})/LICENSE")
COMMIT = re.compile(r"[0-9a-f]{40}")

TIMEOUT_SECONDS = 60
# The limits of docs/design/basis.md: 64 MiB for the data and reference
# files (as at run time), 1 MiB for LICENSE and a Crossref record.
DATA_LIMIT = 1 << 26
SMALL_LIMIT = 1 << 20
# The limits of the run-time reader for the index and a provenance record.
INDEX_LIMIT = 1 << 20
RECORD_LIMIT = 1 << 20
USER_AGENT = "mahoqc-import-basis-set"
MAX_ANGULAR_MOMENTUM = 6
FUNCTION_TYPES = ("gto", "gto_spherical", "gto_cartesian")
SCHEMA_VERSION = "0.1"
# The schema files consulted for the format (docs/design/basis.md, "Source
# and format").
SPECIFICATION_REVISION = "4adaf1372c7101620ca1a9f3130be9ae97fb8f30"
SPECIFICATION = "schema and format documentation of the Basis Set Exchange"
LICENSE_FILE = "BSE-LICENSE.txt"
INDEX_FILE = "index.json"
# The terms that apply to the data (owner decision 5 of 2026-12-09,
# docs/design/basis.md, "What the owner must confirm").
TERMS_STATEMENT = ("The Basis Set Exchange states the BSD 3-Clause license for its project and code and no "
                   "separate terms for its data; the data file and the reference file are redistributed "
                   "unchanged under the terms of BSE-LICENSE.txt, which is stored and installed with them")
TERMS_SOURCE = ("LICENSE of the repository MolSSI-BSE/basis_set_exchange, stored as BSE-LICENSE.txt; terms "
                "confirmed by the owner, decision 5 of 2026-12-09 (docs/design/basis.md, \"What the owner "
                "must confirm\")")
# The publication of the Basis Set Exchange, from docs/references/bibliography.md#pritchard-2019.
# Its doi_verified_on is the date on which the bibliography entry states that
# the DOI was verified, read by bse_publication(), not the date of the import.
BSE_PUBLICATION = {
    "key": "pritchard2019",
    "role": "basis_set_exchange",
    "citation": ("Pritchard, B. P., Altarawy, D., Didier, B., Gibson, T. D., Windus, T. L., New Basis Set "
                 "Exchange: An Open, Up-to-Date Resource for the Molecular Sciences Community, J. Chem. Inf. "
                 "Model. 59 4814-4820 (2019)."),
    "doi": "10.1021/acs.jcim.9b00725",
}
BIBLIOGRAPHY = REPOSITORY / "docs" / "references" / "bibliography.md"
BSE_BIBLIOGRAPHY_ANCHOR = '<a id="pritchard-2019"></a>'
DECIMAL_TEXT = re.compile(r"-?(0|[1-9][0-9]*)(\.[0-9]+)?([eE][+-]?[0-9]+)?")
# A normalization sum further than this from 1 is reported for the importer's
# attention (a diagnostic, not a check; owner decision Q8 of 2026-12-10).
ATTENTION = Fraction(1, 1000)


class ImportFailure(Exception):
    """A refusal or failure; the import stops and nothing is written."""


# ---------------------------------------------------------------------------
# Network rules
# ---------------------------------------------------------------------------

def url_policy(url: str) -> None:
    """Raises ImportFailure unless `url` is one the tool may request.

    Accepted exactly: scheme https; no user information; no port, or 443; the
    host, in lower case, www.basissetexchange.org with a path beginning with
    /api/basis/ or /api/references/, api.crossref.org with a path beginning
    with /works/, or raw.githubusercontent.com with the path
    /MolSSI-BSE/basis_set_exchange/<40 lower-case hexadecimal digits>/LICENSE;
    no fragment. Host names are compared exactly.
    """
    try:
        parts = urllib.parse.urlsplit(url)
        port = parts.port
    except ValueError as error:
        raise ImportFailure(f"URL refused ({error}): {url}") from None
    if parts.scheme != "https":
        raise ImportFailure(f"URL refused (scheme is not https): {url}")
    if "@" in parts.netloc or parts.username is not None or parts.password is not None:
        raise ImportFailure(f"URL refused (user information): {url}")
    if port is not None and port != 443:
        raise ImportFailure(f"URL refused (port {port}): {url}")
    if parts.fragment or url.endswith("#"):
        raise ImportFailure(f"URL refused (fragment): {url}")
    host = (parts.hostname or "").lower()
    # The host as written, without the port, must be the host name itself.
    written_host = parts.netloc.rsplit(":", 1)[0] if port is not None else parts.netloc
    if written_host.lower() != host:
        raise ImportFailure(f"URL refused (host): {url}")
    path = parts.path
    if host == BSE_HOST:
        allowed = path.startswith("/api/basis/") or path.startswith("/api/references/")
    elif host == CROSSREF_HOST:
        allowed = path.startswith("/works/")
    elif host == GITHUB_RAW_HOST:
        allowed = LICENSE_PATH.fullmatch(path) is not None and not parts.query
    else:
        raise ImportFailure(f"URL refused (host {host!r} is not allowed): {url}")
    if not allowed:
        raise ImportFailure(f"URL refused (path {path!r} is not allowed for {host}): {url}")


def check_version(version: str) -> str:
    """A decimal integer without sign or leading zeros."""
    if not re.fullmatch(r"0|[1-9][0-9]*", version):
        raise ImportFailure(f"the version {version!r} is not a decimal integer without sign or leading zeros")
    return version


def basis_url(name: str, version: str) -> str:
    return (f"https://{BSE_HOST}/api/basis/{urllib.parse.quote(name, safe='')}/format/json/"
            f"?version={check_version(version)}")


def references_url(name: str, version: str) -> str:
    return (f"https://{BSE_HOST}/api/references/{urllib.parse.quote(name, safe='')}/format/json/"
            f"?version={check_version(version)}")


def crossref_url(doi: str) -> str:
    return f"https://{CROSSREF_HOST}/works/{urllib.parse.quote(doi, safe='')}"


def license_url(commit: str) -> str:
    if not COMMIT.fullmatch(commit):
        raise ImportFailure(f"the commit {commit!r} is not 40 lower-case hexadecimal digits")
    return f"https://{GITHUB_RAW_HOST}/MolSSI-BSE/basis_set_exchange/{commit}/LICENSE"


class NoRedirectHandler(urllib.request.HTTPRedirectHandler):
    """Turns every redirect into a failure that reports the status and the target."""

    def redirect_request(self, req, fp, code, msg, headers, newurl):  # noqa: D401 - urllib signature
        raise ImportFailure(f"the server answered {req.full_url} with a redirect, status {code}, to {newurl}; "
                            f"no redirect is followed")


def tls_context() -> ssl.SSLContext:
    """The default context, which verifies the certificate and the host name."""
    return ssl.create_default_context()


def proxy_of(environ: dict[str, str]) -> str | None:
    return environ.get("https_proxy") or environ.get("HTTPS_PROXY") or None


def make_opener(proxy_from_environment: bool, environ: dict[str, str] | None = None):
    """The opener: no redirects, verifying TLS, and the proxy rule.

    By default the proxy variables of the environment are ignored (an empty
    proxy handler). With proxy_from_environment, https_proxy or HTTPS_PROXY is
    used for an HTTPS tunnel. Returns (opener, proxy or None).
    """
    environ = dict(os.environ) if environ is None else environ
    proxy = proxy_of(environ) if proxy_from_environment else None
    proxies = {"https": proxy} if proxy else {}
    opener = urllib.request.build_opener(urllib.request.ProxyHandler(proxies), NoRedirectHandler(),
                                         urllib.request.HTTPSHandler(context=tls_context()))
    return opener, proxy


def read_limited(response, limit: int, url: str) -> bytes:
    """The body of a response, refused above `limit` bytes."""
    length = response.headers.get("Content-Length") if getattr(response, "headers", None) else None
    if length is not None:
        try:
            declared = int(length)
        except ValueError:
            raise ImportFailure(f"{url}: Content-Length {length!r} is not an integer") from None
        if declared > limit:
            raise ImportFailure(f"{url}: Content-Length {declared} is above the limit of {limit} bytes")
    data = response.read(limit + 1)
    if len(data) > limit:
        raise ImportFailure(f"{url}: the response is larger than the limit of {limit} bytes")
    return data


def fetch(opener, url: str, limit: int) -> bytes:
    """Requests `url` under the network rules and returns the body."""
    url_policy(url)
    request = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Accept": "application/json"})
    try:
        with opener.open(request, timeout=TIMEOUT_SECONDS) as response:
            if response.geturl() != url:
                raise ImportFailure(f"the response came from {response.geturl()}, not from {url}")
            status = getattr(response, "status", 200)
            if status != 200:
                raise ImportFailure(f"{url}: status {status}")
            return read_limited(response, limit, url)
    except urllib.error.HTTPError as error:
        raise ImportFailure(f"{url}: HTTP status {error.code}") from None
    except urllib.error.URLError as error:
        raise ImportFailure(f"{url}: {error.reason}") from None
    except OSError as error:
        raise ImportFailure(f"{url}: {error}") from None


def _unique_pairs(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ImportFailure(f"the key {key!r} occurs twice in an object")
        result[key] = value
    return result


def _no_constant(name):
    raise ImportFailure(f"{name} is not allowed")


def parse_json(data: bytes, what: str):
    """Strict UTF-8 JSON: no repeated key, no NaN or infinity."""
    try:
        text = data.decode("utf-8", errors="strict")
    except UnicodeDecodeError as error:
        raise ImportFailure(f"{what} is not valid UTF-8: {error}") from None
    if text.startswith("\ufeff"):
        raise ImportFailure(f"{what} begins with a byte order mark")
    try:
        return json.loads(text, object_pairs_hook=_unique_pairs, parse_constant=_no_constant)
    except ImportFailure as error:
        raise ImportFailure(f"{what}: {error}") from None
    except ValueError as error:
        raise ImportFailure(f"{what} is not JSON: {error}") from None


# ---------------------------------------------------------------------------
# Names
# ---------------------------------------------------------------------------

def is_plain_file_name(name: str) -> bool:
    """docs/design/side-car-format.md, "Names and location"."""
    return bool(re.fullmatch(r"[A-Za-z0-9_\-][A-Za-z0-9_.\-]*", name))


def mahoqc_name(bse_name: str) -> str:
    """The Basis Set Exchange name in lower case in ASCII."""
    return "".join(chr(ord(c) + 32) if "A" <= c <= "Z" else c for c in bse_name)


def stem_of(name: str) -> str:
    """docs/design/basis.md, "Names and files": * -> _st, + -> _pl."""
    stem = name.replace("*", "_st").replace("+", "_pl")
    if not re.fullmatch(r"[a-z0-9_.\-]+", stem) or not is_plain_file_name(stem):
        raise ImportFailure(f"the name {name!r} cannot be mapped to a file name; only lower-case letters, "
                            f"digits, '-', '_', '.', '*', and '+' are accepted")
    return stem


# ---------------------------------------------------------------------------
# Verification of the files (step 4)
# ---------------------------------------------------------------------------

def is_zero(text: str) -> bool:
    return all(c in "-+.0" for c in re.split("[eE]", text)[0])


def normalization_sum(l: int, exponents: list[str], coefficients: list[str]) -> Decimal:
    """The sum of GBS-EQ-007, sum_g sum_g' D_g D_g' rho^(l + 3/2).

    rho^2 = 4 xi_g xi_g' / (xi_g + xi_g')^2 and the coefficient products are
    exact rationals of the decimal text; the square roots that give
    rho^(l + 3/2) = (rho^2)^((2l + 3)/4) are taken with the decimal module at
    60 significant digits, and the sum is formed at that precision.
    """
    xs = [Fraction(Decimal(t)) for t in exponents]
    ds = [Fraction(Decimal(t)) for t in coefficients]
    with localcontext() as context:
        context.prec = 60
        total = Decimal(0)
        for g in range(len(xs)):
            for h in range(len(xs)):
                if ds[g] == 0 or ds[h] == 0:
                    continue
                rho_squared = 4 * xs[g] * xs[h] / (xs[g] + xs[h]) ** 2
                r2 = Decimal(rho_squared.numerator) / Decimal(rho_squared.denominator)
                rho = r2.sqrt()
                power = rho ** (l + 1) * rho.sqrt()
                product = ds[g] * ds[h]
                total += Decimal(product.numerator) / Decimal(product.denominator) * power
        return +total


def verify_data(data, name: str, version: str,
                normalization_sums: bool = True) -> tuple[list[str], list[tuple[str, int, Decimal]]]:
    """Step 4 for the data file. Returns the reference keys cited and, unless
    normalization_sums is false, the normalization sum of every shell.

    Raises ImportFailure listing every element with a violation.
    """
    if not isinstance(data, dict):
        raise ImportFailure("the data file is not a JSON object")
    schema = data.get("molssi_bse_schema")
    if not isinstance(schema, dict) or schema.get("schema_type") != "complete":
        raise ImportFailure("the data file is not of schema type \"complete\"")
    if schema.get("schema_version") != SCHEMA_VERSION:
        raise ImportFailure(f"the data file follows schema version {schema.get('schema_version')!r}, "
                            f"not {SCHEMA_VERSION!r}")
    if not isinstance(data.get("name"), str) or mahoqc_name(data["name"]) != mahoqc_name(name):
        raise ImportFailure(f"the data file names {data.get('name')!r}, not {name!r}")
    if data.get("version") != version:
        raise ImportFailure(f"the data file has version {data.get('version')!r}, not {version!r}")
    if data.get("role") != "orbital":
        raise ImportFailure(f"the role of the data file is {data.get('role')!r}, not \"orbital\"")
    for member in ("revision_date", "revision_description"):
        if not isinstance(data.get(member), str):
            raise ImportFailure(f"the data file has no string member {member!r}")
    elements = data.get("elements")
    if not isinstance(elements, dict) or not elements:
        raise ImportFailure("the data file has no elements")
    problems: dict[str, list[str]] = {}
    keys: list[str] = []
    sums: list[tuple[str, int, Decimal]] = []
    for key, element in elements.items():
        where = f"elements.{key}"
        bad = problems.setdefault(key, [])
        if not re.fullmatch(r"[1-9][0-9]*", key) or not 1 <= int(key) <= 118:
            bad.append(f"{where}: the key is not an atomic number")
            continue
        if not isinstance(element, dict):
            bad.append(f"{where} is not an object")
            continue
        for reference in element.get("references", []) or []:
            if isinstance(reference, dict):
                for cited in reference.get("reference_keys", []) or []:
                    if isinstance(cited, str) and cited not in keys:
                        keys.append(cited)
        entries = element.get("electron_shells", [])
        if not isinstance(entries, list):
            bad.append(f"{where}.electron_shells is not a list")
            continue
        for index, entry in enumerate(entries):
            at = f"{where}.electron_shells[{index}]"
            if not isinstance(entry, dict):
                bad.append(f"{at} is not an object")
                continue
            momenta = entry.get("angular_momentum")
            exponents = entry.get("exponents")
            columns = entry.get("coefficients")
            if not (isinstance(momenta, list) and momenta
                    and all(type(l) is int and l >= 0 for l in momenta)):
                bad.append(f"{at}: angular_momentum is not a nonempty list of nonnegative integers")
                continue
            if not (isinstance(exponents, list) and exponents
                    and all(isinstance(t, str) and DECIMAL_TEXT.fullmatch(t) for t in exponents)):
                bad.append(f"{at}: exponents is not a nonempty list of decimal strings")
                continue
            if not (isinstance(columns, list) and columns and all(
                    isinstance(c, list) and len(c) == len(exponents)
                    and all(isinstance(t, str) and DECIMAL_TEXT.fullmatch(t) for t in c) for c in columns)):
                bad.append(f"{at}: coefficients is not a nonempty list of columns of {len(exponents)} decimal strings")
                continue
            if len(momenta) >= 2 and len(columns) != len(momenta):
                bad.append(f"{at}: {len(momenta)} angular momenta and {len(columns)} columns")
                continue
            if entry.get("function_type") not in FUNCTION_TYPES:
                bad.append(f"{at}: function type {entry.get('function_type')!r} is not one of {', '.join(FUNCTION_TYPES)}")
            if not all(not t.startswith("-") and not is_zero(t) for t in exponents):
                bad.append(f"{at}: an exponent is not positive")
            for column_index, column in enumerate(columns):
                if all(is_zero(t) for t in column):
                    bad.append(f"{at}: coefficient column {column_index} is zero")
            if any(l > MAX_ANGULAR_MOMENTUM for l in momenta):
                bad.append(f"{at}: angular momentum above {MAX_ANGULAR_MOMENTUM}")
            if bad or not normalization_sums:
                continue
            for column_index, column in enumerate(columns):
                l = momenta[0] if len(momenta) == 1 else momenta[column_index]
                kept = [(e, d) for e, d in zip(exponents, column) if not is_zero(d)]
                sums.append((f"{at}, column {column_index}", l,
                             normalization_sum(l, [e for e, _ in kept], [d for _, d in kept])))
    failing = {key: messages for key, messages in problems.items() if messages}
    if failing:
        lines = [message for messages in failing.values() for message in messages]
        raise ImportFailure("the data file has violations for the elements " + ", ".join(failing) + ":\n  "
                            + "\n  ".join(lines))
    return keys, sums


def reference_entries(references) -> list[tuple[str, dict, list[str], list[str]]]:
    """Every reference of the reference file: (key, entry, elements, descriptions), in order of first appearance."""
    if not isinstance(references, list):
        raise ImportFailure("the reference file is not a JSON array")
    found: dict[str, tuple[dict, set[str], list[str]]] = {}
    order: list[str] = []
    for group in references:
        if not isinstance(group, dict) or not isinstance(group.get("reference_info"), list) \
                or not isinstance(group.get("elements"), list):
            raise ImportFailure("a group of the reference file has no reference_info or elements list")
        elements = [e for e in group["elements"] if isinstance(e, str)]
        for info in group["reference_info"]:
            if not isinstance(info, dict) or not isinstance(info.get("reference_data"), list):
                raise ImportFailure("a reference_info of the reference file has no reference_data list")
            description = info.get("reference_description")
            for item in info["reference_data"]:
                if not (isinstance(item, list) and len(item) == 2 and isinstance(item[0], str)
                        and isinstance(item[1], dict)):
                    raise ImportFailure("a reference_data item is not a pair of a key and an entry")
                key, entry = item
                if key not in found:
                    found[key] = (entry, set(), [])
                    order.append(key)
                found[key][1].update(elements)
                if isinstance(description, str) and description not in found[key][2]:
                    found[key][2].append(description)
    return [(key, found[key][0], sorted(found[key][1], key=int), found[key][2]) for key in order]


def citation(entry: dict) -> str:
    """docs/design/basis.md, "Citation text"; nothing is added that the entry does not hold."""
    parts = []
    authors = entry.get("authors")
    if isinstance(authors, list) and authors:
        parts.append(", ".join(str(a) for a in authors))
    if isinstance(entry.get("title"), str) and entry["title"]:
        parts.append(entry["title"])
    source = " ".join(str(entry[m]) for m in ("journal", "volume", "pages") if isinstance(entry.get(m), str) and entry[m])
    if source:
        parts.append(source)
    text = ", ".join(parts)
    if isinstance(entry.get("year"), str) and entry["year"]:
        text += (" " if text else "") + f"({entry['year']})"
    text += "."
    if isinstance(entry.get("note"), str) and entry["note"]:
        text += " " + entry["note"]
    return text


def simplified(text: str) -> str:
    """The letters and digits of a title, case ignored, after markup tags
    such as <scp> or <sup> of a Crossref title are removed."""
    return "".join(c for c in re.sub(r"<[^<>]*>", "", text).lower() if c.isalnum())


def crossref_agrees(entry: dict, record) -> tuple[bool, str]:
    """Compares DOI, title, year (print issue), volume, and first page with a Crossref record.

    Clarified in implementation (M2 part C): the DOI of the record must equal
    the DOI of the entry, letter case ignored (DOIs are case-insensitive);
    markup tags of the Crossref title are removed before the letters and
    digits are compared; and for a record without a page range the article
    number is compared with the first page (docs/design/basis.md, "Import
    procedure", step 5).
    """
    message = record.get("message") if isinstance(record, dict) else None
    if not isinstance(message, dict):
        return False, "the Crossref record has no message"
    requested = str(entry.get("doi") or "")
    answered = message.get("DOI")
    if not isinstance(answered, str) or answered.lower() != requested.lower():
        return False, f"DOI {answered!r} of the record, not {requested!r}"
    titles = message.get("title") or []
    title = titles[0] if titles else ""
    year = None
    for member in ("published-print", "issued"):
        parts = (message.get(member) or {}).get("date-parts") or []
        if parts and parts[0] and parts[0][0] is not None:
            year = str(parts[0][0])
            break
    page = str(message.get("page") or message.get("article-number") or "").split("-")[0]
    first = str(entry.get("pages") or "").split("-")[0]
    differences = []
    if simplified(title) != simplified(str(entry.get("title", ""))):
        differences.append(f"title {title!r}")
    if year != str(entry.get("year")):
        differences.append(f"year {year}")
    if str(message.get("volume")) != str(entry.get("volume")):
        differences.append(f"volume {message.get('volume')}")
    if page != first:
        differences.append(f"first page {page}")
    return (not differences), ", ".join(differences)


# ---------------------------------------------------------------------------
# Repository and files
# ---------------------------------------------------------------------------

def tool_revision(repository: Path = REPOSITORY) -> str:
    """The commit of the repository; refused when this file differs from it."""
    def git(*arguments: str) -> subprocess.CompletedProcess:
        return subprocess.run(["git", "-C", str(repository), *arguments], capture_output=True, text=True)
    head = git("rev-parse", "HEAD")
    if head.returncode != 0 or not COMMIT.fullmatch(head.stdout.strip()):
        raise ImportFailure(f"{repository} is not a Git repository with a commit")
    if git("cat-file", "-e", f"HEAD:{TOOL_RELATIVE}").returncode != 0:
        raise ImportFailure(f"{TOOL_RELATIVE} is not part of the commit {head.stdout.strip()}")
    status = git("status", "--porcelain", "--", TOOL_RELATIVE)
    if status.returncode != 0 or status.stdout.strip():
        raise ImportFailure(f"{TOOL_RELATIVE} differs from the commit {head.stdout.strip()}; commit it first, "
                            f"so that the revision identifies the tool")
    return head.stdout.strip()


def bse_publication(bibliography: Path = BIBLIOGRAPHY) -> dict:
    """The publication of the Basis Set Exchange with the verification date of
    its DOI as stated by its bibliography entry (docs/references/bibliography.md,
    pritchard-2019, the line "- DOI: ... (verified with the Crossref record,
    <date>)")."""
    try:
        text = bibliography.read_text(encoding="utf-8")
    except OSError as error:
        raise ImportFailure(f"cannot read the bibliography {bibliography}: {error}") from None
    start = text.find(BSE_BIBLIOGRAPHY_ANCHOR)
    if start < 0:
        raise ImportFailure(f"{bibliography} has no entry {BSE_BIBLIOGRAPHY_ANCHOR}")
    end = text.find("<a id=", start + len(BSE_BIBLIOGRAPHY_ANCHOR))
    entry = text[start: end if end >= 0 else len(text)]
    doi = re.escape(BSE_PUBLICATION["doi"])
    match = re.search(r"^- DOI: \[`" + doi + r"`\]\([^)]*\) \(verified with the Crossref record, "
                      r"([0-9]{4}-[0-9]{2}-[0-9]{2})\)", entry, re.MULTILINE)
    if match is None:
        raise ImportFailure(f"the entry pritchard-2019 of {bibliography} does not state the DOI "
                            f"{BSE_PUBLICATION['doi']} with its verification date")
    try:
        datetime.date.fromisoformat(match.group(1))
    except ValueError:
        raise ImportFailure(f"the verification date {match.group(1)!r} of pritchard-2019 is not a date") from None
    return dict(BSE_PUBLICATION, doi_verified_on=match.group(1))


def publications_of(entries, opener, offline: bool, today: str) -> tuple[list[dict], list[str], list[str]]:
    """Step 5: the publications of the record, after the publication of the
    Basis Set Exchange, and two lists for the importer: the DOIs that were not
    verified and the entries without a DOI.

    A DOI is recorded, with doi_verified_on, only when its Crossref record
    agrees (crossref_agrees). Clarified in implementation (M2 part C;
    docs/design/basis.md, "Import procedure", pending the owner's
    confirmation): a Crossref query that fails, including one answered with a
    redirect (an alias DOI), leaves the DOI unverified, recorded without doi;
    no redirect is followed, and the import continues.
    """
    publications = [bse_publication()]
    unverified, without_doi = [], []
    for key, entry, elements, descriptions in entries:
        publication = {"key": key, "role": "basis_set", "elements": elements,
                       "description": "; ".join(descriptions), "citation": citation(entry)}
        doi = entry.get("doi")
        if isinstance(doi, str) and doi:
            if offline:
                unverified.append(f"{key}: DOI {doi} (--offline)")
            else:
                try:
                    record = parse_json(fetch(opener, crossref_url(doi), SMALL_LIMIT),
                                        f"the Crossref record of {doi}")
                    agrees, differences = crossref_agrees(entry, record)
                except ImportFailure as error:
                    agrees, differences = False, f"the query failed: {error}"
                if agrees:
                    publication["doi"] = doi
                    publication["doi_verified_on"] = today
                    print(f"DOI {doi} of {key}: verified against Crossref")
                else:
                    unverified.append(f"{key}: DOI {doi} ({differences})")
                    print(f"DOI {doi} of {key}: not verified, recorded without DOI ({differences})")
        else:
            without_doi.append(f"{key} (citation kept as given)")
        publications.append(publication)
    return publications, unverified, without_doi


def print_summary(unverified: list[str], without_doi: list[str]) -> None:
    """The summary at the end of an import, so that an unverified DOI is not missed."""
    print("summary of the references:")
    print(f"  DOIs not verified, recorded without doi: {len(unverified)}")
    for item in unverified:
        print(f"    {item}")
    print(f"  entries without a DOI: {len(without_doi)}")
    for item in without_doi:
        print(f"    {item}")


def sha256_of(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def dump(document) -> bytes:
    """Two spaces of indentation, one member or element per line, UTF-8."""
    return (json.dumps(document, indent=2, ensure_ascii=False) + "\n").encode("utf-8")


def read_index(directory: Path) -> dict:
    path = directory / INDEX_FILE
    if not path.is_file():
        raise ImportFailure(f"{path} does not exist")
    index = parse_json(path.read_bytes(), str(path))
    if not isinstance(index, dict) or not all(isinstance(v, str) for v in index.values()):
        raise ImportFailure(f"{path} is not an object of file names")
    return index


def build_record(name: str, file: str, data_bytes: bytes, references_bytes: bytes, data: dict,
                 publications: list[dict], retrieval: dict, references_retrieval_url, license_sha256: str,
                 imported_by: str, today: str) -> dict:
    elements = sorted(data["elements"], key=int)
    ecp = [key for key in elements if isinstance(data["elements"][key], dict)
           and ("ecp_potentials" in data["elements"][key] or "ecp_electrons" in data["elements"][key])]
    return {
        "schema": {"name": "mahoqc-basis-provenance", "version": 2},
        "name": name,
        "file": file,
        "sha256": sha256_of(data_bytes),
        "bse": {
            "name": data["name"],
            "version": data["version"],
            "revision_date": data["revision_date"],
            "revision_description": data["revision_description"],
            "role": data["role"],
            "elements": elements,
            "ecp_elements": ecp,
        },
        "retrieval": retrieval,
        "references": {
            "file": file[: -len(".json")] + ".references.json",
            "sha256": sha256_of(references_bytes),
            "url": references_retrieval_url,
        },
        "format": {
            "schema_type": data["molssi_bse_schema"]["schema_type"],
            "schema_version": data["molssi_bse_schema"]["schema_version"],
            "specification": SPECIFICATION,
            "specification_revision": SPECIFICATION_REVISION,
        },
        "publications": publications,
        "terms": {
            "license_file": LICENSE_FILE,
            "license_sha256": license_sha256,
            "statement": TERMS_STATEMENT,
            "source": TERMS_SOURCE,
            "checked": today,
            "checked_by": imported_by,
        },
    }


def import_basis_set(options, opener, today: str) -> int:
    directory = Path(options.data_dir)
    name = mahoqc_name(options.name)
    version = check_version(options.version)
    revision = tool_revision()
    # Step 1: the license must be stored first.
    license_path = directory / LICENSE_FILE
    if not license_path.is_file():
        raise ImportFailure(f"{license_path} is missing; store it first with --license")
    license_sha256 = sha256_of(license_path.read_bytes())
    # Step 2: name and stem.
    stem = stem_of(name)
    index = read_index(directory)
    if name in index:
        raise ImportFailure(f"{name!r} is already in the index; remove it first to import it again")
    file = f"{stem}.json"
    if file in index.values() or any((directory / f"{stem}{suffix}").exists()
                                     for suffix in (".json", ".references.json", ".provenance.json")):
        raise ImportFailure(f"the stem {stem!r} is already used")
    # Step 3: retrieve or copy, into a new empty temporary directory.
    if options.from_file:
        data_bytes = Path(options.from_file).read_bytes()
        references_bytes = Path(options.references_from_file).read_bytes()
        for path, data in ((options.from_file, data_bytes), (options.references_from_file, references_bytes)):
            if len(data) > DATA_LIMIT:
                raise ImportFailure(f"{path} is larger than the limit of {DATA_LIMIT} bytes")
        retrieval = {"method": "file", "url": None, "obtained": options.obtained}
        references_retrieval_url = None
    else:
        if options.offline:
            raise ImportFailure("--offline needs --from-file")
        data_url = basis_url(options.name, version)
        refs_url = references_url(options.name, version)
        data_bytes = fetch(opener, data_url, DATA_LIMIT)
        references_bytes = fetch(opener, refs_url, DATA_LIMIT)
        retrieval = {"method": "bse_api", "url": data_url, "obtained": None}
        references_retrieval_url = refs_url
    retrieval.update({"date": today, "by": options.imported_by, "tool": TOOL_RELATIVE, "tool_revision": revision})
    staging = Path(tempfile.mkdtemp(prefix="mahoqc-import-"))
    try:
        (staging / file).write_bytes(data_bytes)
        (staging / f"{stem}.references.json").write_bytes(references_bytes)
        # Step 4: verify.
        data = parse_json(data_bytes, "the data file")
        references = parse_json(references_bytes, "the reference file")
        cited, sums = verify_data(data, name, version)
        entries = reference_entries(references)
        missing = [key for key in cited if key not in [k for k, _, _, _ in entries]]
        if missing:
            raise ImportFailure("the reference file lacks the keys " + ", ".join(missing))
        print(f"normalization sums of GBS-EQ-007 ({len(sums)} shells; diagnostic, not a check):")
        attention = 0
        for where, l, value in sums:
            far = abs(Fraction(value) - 1) > ATTENTION
            attention += far
            print(f"  {where} (l = {l}): {value:.12f}" + ("  <- far from 1" if far else ""))
        if sums:
            values = [v for _, _, v in sums]
            print(f"normalization sums: smallest {min(values):.12f}, largest {max(values):.12f}; "
                  f"{attention} further than {float(ATTENTION)} from 1")
        # Step 5: publications.
        publications, unverified, without_doi = publications_of(entries, opener, options.offline, today)
        # Step 6: write.
        record = build_record(name, file, data_bytes, references_bytes, data, publications, retrieval,
                              references_retrieval_url, license_sha256, options.imported_by, today)
        record_bytes = dump(record)
        index[name] = file
        index_bytes = dump({key: index[key] for key in sorted(index, key=lambda k: k.encode("utf-8"))})
        if len(record_bytes) > RECORD_LIMIT or len(index_bytes) > INDEX_LIMIT:
            raise ImportFailure("the provenance record or the index would exceed its size limit")
        (staging / f"{stem}.provenance.json").write_bytes(record_bytes)
        # The index last, written next to the original and renamed over it.
        moved = []
        try:
            for item in (file, f"{stem}.references.json", f"{stem}.provenance.json"):
                shutil.move(str(staging / item), str(directory / item))
                moved.append(directory / item)
            handle, temporary = tempfile.mkstemp(dir=directory, prefix=".index.json.", suffix=".partial")
            with os.fdopen(handle, "wb") as stream:
                stream.write(index_bytes)
            # The mode of the index it replaces, not the 0600 of mkstemp.
            os.chmod(temporary, (directory / INDEX_FILE).stat().st_mode & 0o777)
            os.replace(temporary, directory / INDEX_FILE)
        except OSError:
            for path in moved:
                path.unlink(missing_ok=True)
            raise
    finally:
        shutil.rmtree(staging, ignore_errors=True)
    # Step 7: check.
    check = subprocess.run([sys.executable, "-I", str(TOOL.parent / "check-basis-data.py"), str(directory)])
    elements = sorted(data["elements"], key=int)
    print(f"README line: | `{name}` | {data['name']} | {data['version']} | {len(elements)} elements, "
          f"Z = {elements[0]} to {elements[-1]} | [`{stem}.provenance.json`]({stem}.provenance.json) |")
    print_summary(unverified, without_doi)
    if check.returncode != 0:
        print("import-basis-set: check-basis-data.py failed on the data directory", file=sys.stderr)
        return 1
    return 0


def import_license(options, opener) -> int:
    directory = Path(options.data_dir)
    url = license_url(options.revision)
    path = directory / LICENSE_FILE
    if path.exists():
        raise ImportFailure(f"{path} exists; remove it first to store another copy")
    data = fetch(opener, url, SMALL_LIMIT)
    path.write_bytes(data)
    print(f"stored {path} from {url}")
    print(f"SHA-256 {sha256_of(data)}")
    return 0


def main(arguments: list[str]) -> int:
    parser = argparse.ArgumentParser(prog="import-basis-set",
                                     description="Import a basis set from the Basis Set Exchange "
                                                 "(docs/design/basis.md, \"Import procedure\").")
    parser.add_argument("--name")
    parser.add_argument("--version")
    parser.add_argument("--imported-by", required=True)
    parser.add_argument("--data-dir", default=str(DEFAULT_DATA_DIRECTORY))
    parser.add_argument("--offline", action="store_true")
    parser.add_argument("--proxy-from-environment", action="store_true")
    parser.add_argument("--from-file")
    parser.add_argument("--references-from-file")
    parser.add_argument("--obtained")
    parser.add_argument("--license", action="store_true")
    parser.add_argument("--revision")
    options = parser.parse_args(arguments)
    if options.license:
        if options.revision is None or options.name or options.version or options.from_file:
            parser.error("--license takes --revision and --imported-by only")
        if options.offline:
            parser.error("--license needs the network")
    else:
        if not options.name or options.version is None:
            parser.error("--name and --version are required")
        given = [options.from_file, options.references_from_file, options.obtained]
        if any(given) and not all(given):
            parser.error("--from-file, --references-from-file, and --obtained go together")
    if not options.imported_by.strip():
        parser.error("--imported-by must not be empty")
    opener, proxy = make_opener(options.proxy_from_environment)
    if proxy:
        shown = urllib.parse.urlsplit(proxy)
        print(f"using the proxy {shown.hostname}:{shown.port}" if shown.hostname else "using a proxy")
    today = datetime.date.today().isoformat()
    try:
        if options.license:
            return import_license(options, opener)
        return import_basis_set(options, opener, today)
    except ImportFailure as error:
        print(f"import-basis-set: {error}", file=sys.stderr)
        print("import-basis-set: nothing was written", file=sys.stderr)
        return 1
    except OSError as error:
        print(f"import-basis-set: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
