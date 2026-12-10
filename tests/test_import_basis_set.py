#!/usr/bin/env python3
"""Tests of tools/import-basis-set.py without the network.

docs/verification/basis.md, "Data directory and reading", import tool:

  - --offline --from-file on the fixture files into a temporary data
    directory: the files stored byte for byte, a record that passes
    tools/check-basis-data.py with retrieval.method "file", url null, and
    obtained the given text, the index entry inserted in order, no doi in the
    record, and a normalization sum printed for every shell;
  - refusals with nothing written: a version, name, or schema version
    differing from the file; a name already in the index; a missing
    BSE-LICENSE.txt; one element with l = 7 in an otherwise valid file;
  - the tool file differing from the commit of its repository;
  - the URL policy, the redirect handler, the check of the response URL,
    the TLS context, the proxy rule, the size limit, and the strict parsing,
    each through the function of the tool, with fake request and response
    objects and no socket;
  - the comparison with a Crossref record (crossref_agrees), with fake
    records: the DOI of the record, letter case ignored; markup tags removed
    from the title; the article number in place of a page range; the year of
    the print issue, not of the online publication;
  - step 5 (publications_of) with fake openers: a matching record verifies
    the DOI; a query answered with a redirect, a failed query, and a record
    that differs leave the DOI unverified, recorded without doi, and the
    import continues; the summary of unverified DOIs printed at the end of an
    import;
  - the DOI verification date of the Basis Set Exchange publication, taken
    from its bibliography entry.

The imports run the tool from a scratch Git repository that holds a
committed copy of tools/import-basis-set.py and tools/check-basis-data.py,
so that the test does not depend on the state of the working tree.
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import json
import shutil
import ssl
import subprocess
import sys
import tempfile
import urllib.error
import urllib.request
from pathlib import Path

REPOSITORY = Path(__file__).resolve().parents[1]
FIXTURE = REPOSITORY / "tests" / "fixtures" / "basis-data" / "valid"


def load_tool():
    spec = importlib.util.spec_from_file_location("import_basis_set", REPOSITORY / "tools" / "import-basis-set.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


TOOL = load_tool()


class Checks:
    def __init__(self) -> None:
        self.count = 0
        self.failures = 0

    def check(self, name: str, condition: bool, detail: str = "") -> None:
        self.count += 1
        if not condition:
            self.failures += 1
            print(f"FAIL {name}" + (f": {detail}" if detail else ""))


def refused(function, *arguments) -> str | None:
    """The message of the ImportFailure raised, or None."""
    try:
        function(*arguments)
    except TOOL.ImportFailure as error:
        return str(error)
    return None


def git(repository: Path, *arguments: str) -> subprocess.CompletedProcess:
    return subprocess.run(["git", "-C", str(repository), "-c", "user.name=MahoQC tests",
                           "-c", "user.email=tests@mahoqc.invalid", "-c", "commit.gpgsign=false", *arguments],
                          capture_output=True, text=True, check=False)


def scratch_repository(root: Path) -> Path:
    repository = root / "repository"
    (repository / "tools").mkdir(parents=True)
    for name in ("import-basis-set.py", "check-basis-data.py"):
        shutil.copy(REPOSITORY / "tools" / name, repository / "tools" / name)
    # The tool reads the DOI verification date of the Basis Set Exchange
    # publication from the bibliography.
    (repository / "docs" / "references").mkdir(parents=True)
    shutil.copy(REPOSITORY / "docs" / "references" / "bibliography.md",
                repository / "docs" / "references" / "bibliography.md")
    git(repository, "init", "-q")
    git(repository, "add", "tools", "docs")
    git(repository, "commit", "-q", "-m", "scratch")
    return repository


def data_directory(root: Path, name: str) -> Path:
    directory = root / name
    directory.mkdir()
    shutil.copy(FIXTURE / "README.md", directory / "README.md")
    shutil.copy(FIXTURE / "BSE-LICENSE.txt", directory / "BSE-LICENSE.txt")
    (directory / "index.json").write_text("{}\n", encoding="utf-8")
    return directory


def run_tool(repository: Path, directory: Path, data: Path, references: Path, name: str = "test-set",
             version: str = "1") -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, "-I", str(repository / "tools" / "import-basis-set.py"),
                           "--name", name, "--version", version, "--imported-by", "MahoQC tests",
                           "--offline", "--from-file", str(data), "--references-from-file", str(references),
                           "--obtained", "Copied from the test fixture", "--data-dir", str(directory)],
                          capture_output=True, text=True, check=False)


def listing(directory: Path) -> dict[str, bytes]:
    return {path.name: path.read_bytes() for path in sorted(directory.iterdir())}


def test_offline_import(checks: Checks, root: Path, repository: Path) -> None:
    directory = data_directory(root, "data")
    completed = run_tool(repository, directory, FIXTURE / "test-set.json", FIXTURE / "test-set.references.json")
    checks.check("offline import succeeds", completed.returncode == 0, completed.stdout + completed.stderr)
    for name in ("test-set.json", "test-set.references.json"):
        checks.check(f"{name} stored byte for byte",
                     (directory / name).read_bytes() == (FIXTURE / name).read_bytes())
    record = json.loads((directory / "test-set.provenance.json").read_text(encoding="utf-8"))
    retrieval = record.get("retrieval", {})
    checks.check("retrieval.method file", retrieval.get("method") == "file")
    checks.check("retrieval.url null", retrieval.get("url", 0) is None and record["references"].get("url", 0) is None)
    checks.check("retrieval.obtained", retrieval.get("obtained") == "Copied from the test fixture")
    head = git(repository, "rev-parse", "HEAD").stdout.strip()
    checks.check("retrieval.tool_revision", retrieval.get("tool_revision") == head, str(retrieval))
    checks.check("no doi (offline)", all("doi" not in p for p in record["publications"][1:]))
    checks.check("publications", [p.get("key") for p in record["publications"]] ==
                 ["pritchard2019", "test2026a", "test2026b"], str(record["publications"]))
    checks.check("publication elements", record["publications"][1].get("elements") == ["1", "8"])
    checks.check("citation text", record["publications"][1].get("citation") ==
                 "Tester, A., A basis set written for tests, Test J. 1 1-2 (2026).",
                 record["publications"][1].get("citation"))
    checks.check("citation of a program entry", record["publications"][2].get("citation") ==
                 "Tester, B., Test program. Written for the tests of MahoQC")
    checker = subprocess.run([sys.executable, str(repository / "tools" / "check-basis-data.py"), str(directory)],
                             capture_output=True, text=True, check=False)
    checks.check("record passes check-basis-data.py", checker.returncode == 0, checker.stdout + checker.stderr)
    sums = [line for line in completed.stdout.splitlines() if line.startswith("  elements.")]
    checks.check("a normalization sum for every shell", len(sums) == 6, completed.stdout)
    checks.check("README line printed", "README line: | `test-set` |" in completed.stdout)
    checks.check("BSE publication: verification date of the bibliography",
                 record["publications"][0].get("doi_verified_on") == TOOL.bse_publication()["doi_verified_on"],
                 str(record["publications"][0]))
    tail = completed.stdout[completed.stdout.find("summary of the references:"):]
    checks.check("summary at the end", "summary of the references:" in completed.stdout
                 and tail.splitlines()[1:] == ["  DOIs not verified, recorded without doi: 0",
                                               "  entries without a DOI: 2",
                                               "    test2026a (citation kept as given)",
                                               "    test2026b (citation kept as given)"], tail)
    # A reference with a DOI, offline: not verified, listed in the summary.
    with_doi = root / "with-doi.references.json"
    with_doi.write_bytes((FIXTURE / "test-set.references.json").read_bytes().replace(
        b'"year": "2026"}', b'"year": "2026", "doi": "10.9999/test.1"}'))
    other = data_directory(root, "data-doi")
    completed = run_tool(repository, other, FIXTURE / "test-set.json", with_doi)
    checks.check("offline import with a DOI succeeds", completed.returncode == 0, completed.stdout + completed.stderr)
    tail = completed.stdout[completed.stdout.find("summary of the references:"):]
    checks.check("summary lists the unverified DOI",
                 "  DOIs not verified, recorded without doi: 1\n    test2026a: DOI 10.9999/test.1 (--offline)\n"
                 in tail, tail)
    record = json.loads((other / "test-set.provenance.json").read_text(encoding="utf-8"))
    checks.check("unverified DOI not recorded", all("doi" not in p for p in record["publications"][1:]))
    # A second set whose name sorts first: the index stays in byte order.
    variant = root / "abc.json"
    variant.write_bytes((FIXTURE / "test-set.json").read_bytes().replace(b'"name": "Test-Set"', b'"name": "Abc"'))
    completed = run_tool(repository, directory, variant, FIXTURE / "test-set.references.json", name="Abc")
    checks.check("second import succeeds", completed.returncode == 0, completed.stdout + completed.stderr)
    index_text = (directory / "index.json").read_text(encoding="utf-8")
    checks.check("index entry inserted in order", list(json.loads(index_text)) == ["abc", "test-set"], index_text)


def test_refusals(checks: Checks, root: Path, repository: Path) -> None:
    def refused_import(label: str, data: Path, references: Path, name: str = "test-set", version: str = "1",
                       prepare=None) -> None:
        directory = data_directory(root, f"refused-{label.replace(' ', '-')}")
        if prepare is not None:
            prepare(directory)
        before = listing(directory)
        completed = run_tool(repository, directory, data, references, name=name, version=version)
        checks.check(f"{label}: refused", completed.returncode == 1, completed.stdout + completed.stderr)
        checks.check(f"{label}: message", "import-basis-set: " in completed.stderr, completed.stderr)
        checks.check(f"{label}: nothing written", listing(directory) == before)

    data, references = FIXTURE / "test-set.json", FIXTURE / "test-set.references.json"
    refused_import("version differs", data, references, version="2")
    refused_import("name differs", data, references, name="other-set")
    schema = root / "schema.json"
    schema.write_bytes(data.read_bytes().replace(b'"schema_version": "0.1"', b'"schema_version": "0.2"'))
    refused_import("schema version differs", schema, references)

    def existing(directory: Path) -> None:
        (directory / "index.json").write_text('{\n  "test-set": "test-set.json"\n}\n', encoding="utf-8")
    refused_import("name already in the index", data, references, prepare=existing)
    refused_import("license missing", data, references,
                   prepare=lambda directory: (directory / "BSE-LICENSE.txt").unlink())
    high = root / "high.json"
    high.write_bytes(data.read_bytes().replace(b'"angular_momentum": [1],', b'"angular_momentum": [7],', 1))
    refused_import("l = 7 for one element", high, references)
    # The tool file differing from the commit.
    tool = repository / "tools" / "import-basis-set.py"
    original = tool.read_bytes()
    tool.write_bytes(original + b"\n# changed\n")
    try:
        refused_import("tool differs from the commit", data, references)
    finally:
        tool.write_bytes(original)


class FakeHeaders(dict):
    def get(self, key, default=None):
        return super().get(key, default)


class FakeResponse(io.BytesIO):
    def __init__(self, data: bytes, url: str, length: str | None = None) -> None:
        super().__init__(data)
        self.url = url
        self.status = 200
        self.headers = FakeHeaders({"Content-Length": length} if length is not None else {})

    def geturl(self) -> str:
        return self.url


class FakeOpener:
    def __init__(self, response: FakeResponse) -> None:
        self.response = response
        self.requests = []

    def open(self, request, timeout=None):
        self.requests.append((request.full_url, timeout))
        return self.response


def test_network_rules(checks: Checks) -> None:
    accepted = [
        TOOL.basis_url("6-31g*", "1"), TOOL.references_url("6-31+g", "1"), TOOL.basis_url("sto-3g", "0"),
        TOOL.crossref_url("10.1063/1.1672392"), TOOL.license_url("4adaf1372c7101620ca1a9f3130be9ae97fb8f30"),
        "https://www.basissetexchange.org:443/api/basis/sto-3g/format/json/?version=1",
        "https://WWW.BasisSetExchange.org/api/references/sto-3g/format/json/?version=1",
    ]
    for url in accepted:
        checks.check(f"accepted: {url}", refused(TOOL.url_policy, url) is None, str(refused(TOOL.url_policy, url)))
    checks.check("* as %2A", "/api/basis/6-31g%2A/format/json/?version=1" in TOOL.basis_url("6-31g*", "1"))
    checks.check("+ as %2B", "/api/references/6-31%2Bg/format/json/?version=1" in TOOL.references_url("6-31+g", "1"))
    checks.check("DOI percent-encoded", TOOL.crossref_url("10.1063/1.1672392").endswith("/works/10.1063%2F1.1672392"))
    for version in ("01", "-1", "+1", "1.0", "latest", ""):
        checks.check(f"version {version!r} refused", refused(TOOL.check_version, version) is not None)
    refused_urls = [
        "http://www.basissetexchange.org/api/basis/sto-3g/format/json/?version=1",
        "https://example.org/api/basis/sto-3g/format/json/?version=1",
        "https://api.basissetexchange.org/api/basis/sto-3g/format/json/?version=1",
        "https://evil.www.basissetexchange.org/api/basis/sto-3g/format/json/?version=1",
        "https://192.0.2.1/api/basis/sto-3g/format/json/?version=1",
        "https://www.basissetexchange.org./api/basis/sto-3g/format/json/?version=1",
        "https://user@www.basissetexchange.org/api/basis/sto-3g/format/json/?version=1",
        "https://user:secret@www.basissetexchange.org/api/basis/sto-3g/format/json/?version=1",
        "https://www.basissetexchange.org:8443/api/basis/sto-3g/format/json/?version=1",
        "https://www.basissetexchange.org/api/metadata/",
        "https://www.basissetexchange.org/basis/sto-3g/format/json/?version=1",
        "https://api.crossref.org/members/1",
        "https://raw.githubusercontent.com/MolSSI-BSE/basis_set_exchange/master/LICENSE",
        "https://raw.githubusercontent.com/MolSSI-BSE/basis_set_exchange/4ADAF1372C7101620CA1A9F3130BE9AE97FB8F30/LICENSE",
        "https://raw.githubusercontent.com/MolSSI-BSE/basis_set_exchange/4adaf13/LICENSE",
        "https://raw.githubusercontent.com/MolSSI-BSE/basis_set_exchange/4adaf1372c7101620ca1a9f3130be9ae97fb8f30/README.md",
        "https://www.basissetexchange.org/api/basis/sto-3g/format/json/?version=1#part",
        "https://www.basissetexchange.org/api/basis/sto-3g/format/json/?version=1#",
        "ftp://www.basissetexchange.org/api/basis/sto-3g",
    ]
    for url in refused_urls:
        checks.check(f"refused: {url}", refused(TOOL.url_policy, url) is not None)
    checks.check("license commit checked", refused(TOOL.license_url, "master") is not None)
    # Redirects: every status is a failure naming the status and the target; nothing is requested.
    handler = TOOL.NoRedirectHandler()
    request = urllib.request.Request("https://www.basissetexchange.org/api/basis/sto-3g/format/json/?version=1")
    for code in (301, 302, 303, 307, 308):
        for target in ("https://www.basissetexchange.org/api/basis/sto-3g/format/json/?version=2",
                       "http://www.basissetexchange.org/api/basis/sto-3g/format/json/?version=1"):
            message = refused(handler.redirect_request, request, None, code, "Moved", {}, target)
            checks.check(f"redirect {code} to {target}", message is not None and str(code) in message
                         and target in message, str(message))
    # The response URL must equal the requested URL.
    url = TOOL.basis_url("sto-3g", "1")
    opener = FakeOpener(FakeResponse(b"{}", url.replace("version=1", "version=2")))
    checks.check("response URL differs", refused(TOOL.fetch, opener, url, 100) is not None)
    opener = FakeOpener(FakeResponse(b"{}", url))
    checks.check("response URL equal", TOOL.fetch(opener, url, 100) == b"{}" and opener.requests[0] == (url, 60))
    # A URL outside the policy is not requested.
    opener = FakeOpener(FakeResponse(b"{}", "https://example.org/"))
    checks.check("policy before the request", refused(TOOL.fetch, opener, "https://example.org/", 100) is not None
                 and not opener.requests)
    # TLS.
    context = TOOL.tls_context()
    checks.check("TLS verify_mode", context.verify_mode == ssl.CERT_REQUIRED)
    checks.check("TLS check_hostname", context.check_hostname is True)
    # Proxies.
    environment = {"https_proxy": "http://proxy.invalid:3128", "HTTPS_PROXY": "http://other.invalid:3128"}

    def proxies_of(opener) -> dict:
        # An empty ProxyHandler has no protocol method, so OpenerDirector does
        # not keep it, and build_opener adds no default one in its place.
        for item in opener.handlers:
            if isinstance(item, urllib.request.ProxyHandler):
                return dict(item.proxies)
        return {}
    opener, proxy = TOOL.make_opener(False, environment)
    checks.check("no proxy by default", proxy is None and proxies_of(opener) == {}, str(proxies_of(opener)))
    opener, proxy = TOOL.make_opener(True, environment)
    checks.check("proxy from the environment", proxy == "http://proxy.invalid:3128"
                 and proxies_of(opener) == {"https": "http://proxy.invalid:3128"}, str(proxies_of(opener)))
    checks.check("no redirect handler of urllib", not any(type(h) is urllib.request.HTTPRedirectHandler
                                                          for h in opener.handlers))
    # Size limits.
    checks.check("response above the limit", refused(TOOL.read_limited, FakeResponse(b"x" * 101, url), 100, url)
                 is not None)
    checks.check("response at the limit", TOOL.read_limited(FakeResponse(b"x" * 100, url), 100, url) == b"x" * 100)
    checks.check("Content-Length above the limit",
                 refused(TOOL.read_limited, FakeResponse(b"x", url, length="101"), 100, url) is not None)
    # Parsing.
    for label, data in (("duplicate key", b'{"a": 1, "a": 2}'), ("NaN", b'{"a": NaN}'),
                        ("Infinity", b'[-Infinity]'), ("invalid UTF-8", b'{"a": "\xff"}'),
                        ("byte order mark", b'\xef\xbb\xbf{}'), ("not JSON", b'{"a": ')):
        checks.check(f"parsing refuses {label}", refused(TOOL.parse_json, data, label) is not None)
    checks.check("parsing accepts JSON", TOOL.parse_json(b'{"a": ["1.0"]}', "valid") == {"a": ["1.0"]})
    # Names and stems.
    checks.check("stem of 6-31g*", TOOL.stem_of("6-31g*") == "6-31g_st")
    checks.check("stem of 6-31+g", TOOL.stem_of("6-31+g") == "6-31_plg")
    checks.check("name with ( refused", refused(TOOL.stem_of, "def2-svp(d)") is not None)
    checks.check("name with , refused", refused(TOOL.stem_of, "a,b") is not None)


def crossref_record(**members) -> dict:
    """A fake Crossref record of the article entry ARTICLE, changed by `members`
    (a member given as None is removed)."""
    message = {"DOI": "10.9999/Test.1", "title": ["A <scp>basis</scp> set written for <i>tests</i>"],
               "published-print": {"date-parts": [[2026, 3]]}, "published-online": {"date-parts": [[2025, 11, 2]]},
               "issued": {"date-parts": [[2025, 11, 2]]}, "volume": "1", "page": "1-2"}
    for key, value in members.items():
        if value is None:
            message.pop(key, None)
        else:
            message[key] = value
    return {"status": "ok", "message": message}


ARTICLE = {"_entry_type": "article", "authors": ["Tester, A."], "title": "A basis set written for tests",
           "journal": "Test J.", "volume": "1", "pages": "1-2", "year": "2026", "doi": "10.9999/test.1"}


def test_crossref_agrees(checks: Checks) -> None:
    """crossref_agrees, clarified in implementation (M2 part C)."""
    def agrees(entry: dict, record) -> tuple[bool, str]:
        return TOOL.crossref_agrees(entry, record)
    ok, detail = agrees(ARTICLE, crossref_record())
    checks.check("Crossref: agreeing record (tags removed, DOI case ignored, print year)", ok, detail)
    ok, detail = agrees(ARTICLE, crossref_record(DOI="10.9999/test.2"))
    checks.check("Crossref: record of another DOI", not ok and "DOI" in detail, detail)
    ok, detail = agrees(ARTICLE, crossref_record(DOI=None))
    checks.check("Crossref: record without DOI", not ok and "DOI" in detail, detail)
    ok, detail = agrees(ARTICLE, crossref_record(title=["A basis set written for other tests"]))
    checks.check("Crossref: other title", not ok and "title" in detail, detail)
    ok, detail = agrees(dict(ARTICLE, year="2025"), crossref_record())
    checks.check("Crossref: online year is not the year", not ok and "year 2026" in detail, detail)
    ok, detail = agrees(ARTICLE, crossref_record(**{"published-print": None}))
    checks.check("Crossref: issued year without a print issue", not ok and "year 2025" in detail, detail)
    ok, detail = agrees(dict(ARTICLE, pages="074105"), crossref_record(page=None, **{"article-number": "074105"}))
    checks.check("Crossref: article number as the first page", ok, detail)
    ok, detail = agrees(dict(ARTICLE, pages="074106"), crossref_record(page=None, **{"article-number": "074105"}))
    checks.check("Crossref: other article number", not ok and "first page" in detail, detail)
    ok, detail = agrees(ARTICLE, crossref_record(volume="2"))
    checks.check("Crossref: other volume", not ok and "volume" in detail, detail)
    ok, detail = agrees(ARTICLE, {"status": "ok"})
    checks.check("Crossref: no message", not ok, detail)


class RedirectingOpener:
    """Answers every request as urllib does with the tool's handler when the
    server sends a redirect: NoRedirectHandler raises."""

    def __init__(self) -> None:
        self.requests = []

    def open(self, request, timeout=None):
        self.requests.append(request.full_url)
        TOOL.NoRedirectHandler().redirect_request(request, None, 301, "Moved Permanently", {},
                                                  "https://api.crossref.org/works/10.9999%2Ftest.2")


class FailingOpener:
    def __init__(self) -> None:
        self.requests = []

    def open(self, request, timeout=None):
        self.requests.append(request.full_url)
        raise urllib.error.URLError("no network in the tests")


def test_publications(checks: Checks) -> None:
    """Step 5 (publications_of) with fake openers and no socket."""
    entries = [("test2026a", ARTICLE, ["1", "8"], ["Test data"]),
               ("test2026b", {"_entry_type": "misc", "title": "Test program"}, ["8"], ["Test data"])]
    url = TOOL.crossref_url(ARTICLE["doi"])

    def run(opener, offline: bool = False):
        with contextlib.redirect_stdout(io.StringIO()) as output:
            result = TOOL.publications_of(entries, opener, offline, "2026-12-31")
        return result, output.getvalue()

    (publications, unverified, without), output = run(
        FakeOpener(FakeResponse(json.dumps(crossref_record()).encode("utf-8"), url)))
    checks.check("step 5: verified DOI recorded", publications[1].get("doi") == ARTICLE["doi"]
                 and publications[1].get("doi_verified_on") == "2026-12-31" and not unverified, str(publications[1]))
    checks.check("step 5: entry without DOI listed", without == ["test2026b (citation kept as given)"]
                 and "doi" not in publications[2], str(without))
    checks.check("step 5: BSE publication first", publications[0] == TOOL.bse_publication())
    for label, opener in (("redirect", RedirectingOpener()), ("failed query", FailingOpener()),
                          ("differing record", FakeOpener(FakeResponse(
                              json.dumps(crossref_record(volume="9")).encode("utf-8"), url)))):
        (publications, unverified, without), output = run(opener)
        checks.check(f"step 5, {label}: DOI not recorded, import continues",
                     "doi" not in publications[1] and "doi_verified_on" not in publications[1]
                     and len(publications) == 3, str(publications[1]))
        checks.check(f"step 5, {label}: listed as unverified", len(unverified) == 1
                     and unverified[0].startswith(f"test2026a: DOI {ARTICLE['doi']} ("), str(unverified))
        checks.check(f"step 5, {label}: one request, to Crossref", getattr(opener, "requests", [None])[0] in
                     (url, (url, TOOL.TIMEOUT_SECONDS)), str(getattr(opener, "requests", None)))
        checks.check(f"step 5, {label}: reported", "not verified, recorded without DOI" in output, output)
    (publications, unverified, _), _ = run(RedirectingOpener())
    checks.check("step 5, redirect: status and target named", "status 301" in unverified[0]
                 and "10.9999%2Ftest.2" in unverified[0], unverified[0])
    opener = RedirectingOpener()
    (publications, unverified, _), _ = run(opener, offline=True)
    checks.check("step 5, offline: nothing requested", not opener.requests and "doi" not in publications[1]
                 and unverified == [f"test2026a: DOI {ARTICLE['doi']} (--offline)"], str(unverified))
    with contextlib.redirect_stdout(io.StringIO()) as output:
        TOOL.print_summary(["a: DOI 10.9999/x (status 301)"], [])
    checks.check("summary text", output.getvalue() == "summary of the references:\n"
                 "  DOIs not verified, recorded without doi: 1\n    a: DOI 10.9999/x (status 301)\n"
                 "  entries without a DOI: 0\n", output.getvalue())


def test_bse_publication(checks: Checks, root: Path) -> None:
    """The DOI verification date of the Basis Set Exchange publication comes
    from its bibliography entry, not from the date of the import."""
    bibliography = root / "bibliography.md"
    entry = ('<a id="pritchard-2019"></a>\n### Pritchard\n\n- DOI: [`10.1021/acs.jcim.9b00725`]'
             '(https://doi.org/10.1021/acs.jcim.9b00725) (verified with the Crossref record, 2031-01-02)\n'
             '\n<a id="other"></a>\n- DOI: [`10.1021/acs.jcim.9b00725`](x) (verified with the Crossref record, '
             '2040-01-01)\n')
    bibliography.write_text(entry, encoding="utf-8")
    checks.check("BSE publication: date of the entry",
                 TOOL.bse_publication(bibliography).get("doi_verified_on") == "2031-01-02",
                 str(TOOL.bse_publication(bibliography)))
    bibliography.write_text(entry.replace("2031-01-02", "2031-13-02"), encoding="utf-8")
    checks.check("BSE publication: invalid date refused", refused(TOOL.bse_publication, bibliography) is not None)
    bibliography.write_text(entry.split('\n<a id="other">')[0].replace(" (verified with the Crossref record, "
                                                                          "2031-01-02)", ""), encoding="utf-8")
    checks.check("BSE publication: entry without date refused",
                 refused(TOOL.bse_publication, bibliography) is not None)
    checks.check("BSE publication: missing bibliography refused",
                 refused(TOOL.bse_publication, root / "missing.md") is not None)
    checks.check("BSE publication: the repository bibliography states a date",
                 TOOL.bse_publication().get("doi") == "10.1021/acs.jcim.9b00725"
                 and len(TOOL.bse_publication().get("doi_verified_on", "")) == 10, str(TOOL.bse_publication()))


def main() -> int:
    checks = Checks()
    test_network_rules(checks)
    test_crossref_agrees(checks)
    test_publications(checks)
    with tempfile.TemporaryDirectory(prefix="mahoqc-import-test-") as directory:
        test_bse_publication(checks, Path(directory))
    if shutil.which("git") is None:
        print("SKIP the imports: git is not available")
        return 77
    with tempfile.TemporaryDirectory(prefix="mahoqc-import-test-") as directory:
        root = Path(directory)
        repository = scratch_repository(root)
        test_offline_import(checks, root, repository)
        test_refusals(checks, root, repository)
    print(f"{checks.count} checks, {checks.failures} failures")
    return 0 if checks.count and not checks.failures else 1


if __name__ == "__main__":
    sys.exit(main())
