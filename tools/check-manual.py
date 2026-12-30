#!/usr/bin/env python3
"""Check that the user manual under docs/manual/ covers every executable.

The rule is in AGENTS.md, section "docs/manual/", and in exit criterion 8 of
ROADMAP.md. This checker verifies the parts of it that can be read from the
repository mechanically.

Executables and their sources
-----------------------------

An executable is an add_executable(mahoqc-... <sources>) call in
apps/<module>/CMakeLists.txt (sources added with target_sources() count too).
The sources of the executable are the files listed in those calls, every file
they include with #include "..." (resolved next to the including file or in
modules/*/include/, transitively), and every source and header under src/ and
include/ of the modules whose libraries the executable links
(target_link_libraries() of the executable, transitively through the
target_link_libraries() of the module libraries).

Accepted input keys
-------------------

The machine-readable authority for the accepted keys is the validation code,
because an unknown key is an error (docs/design/input-output-schema.md,
"JSON profile"): every io::require_known_keys(<object>, {<keys>}, <location>)
call in the sources of an executable gives keys and the dotted path of their
parent object. A key is a string literal inside the braces, or an identifier
resolved through a string constant. The location argument is evaluated
statically: string literals, scoped string constants, braced range-for loops
with literal string lists, member_location(<a>, "<key>")
(a dotted path), element_location(<a>, <i>) (the path of the array <a>),
concatenations with + (a part that cannot be evaluated becomes the wildcard
"*"), local variables of the enclosing function, and parameters of the
enclosing function through the arguments of its calls in the sources of the
executable. A call whose list is a named parameter (the threshold names) takes
the keys of the std::initializer_list<std::string_view> constants of the
executable's own sources under apps/. The calls of the files in OTHER_DOCUMENTS
are left out, because they check other documents than the input, and for the
programs in REFUSED_SECTIONS those below a section that the program refuses.

The checker reports:

- an executable without a page docs/manual/<executable>.md, or without a link
  to that page from docs/manual/README.md;
- an executable source listed in CMake that does not exist or cannot be read
  (a CMake variable or generator expression in the source list);
- a call in an executable's own sources whose location cannot be evaluated;
- a require_known_keys call under modules/ that is attributed to no
  executable (its module is linked by none, or its location never resolves);
- an accepted key that its page does not document. A key <k> with parent path
  <p> is documented when, in the section "## Input" of the page, a code span
  holds the full path <p>.<k> (for a key at the root, a span that begins with
  <k>; for a deeper key, the path may also end a longer span, because some
  locations are relative), or a table row of that section holds the key as its
  own code span and names the parent in a subject span (the first span of the
  first cell, or a cell that is a single span) that equals <p> or ends with
  it, or that is a leading part of <p> whose remaining components are spans
  of the same row; or anywhere on the page, a section whose heading names the
  parent in a code span holds the key as a code span. A component written
  `<name>` in a span, or "*" in a location, matches any component; an index
  `[i]` is ignored;
- a feature (a "##" section with a "### Details" subsection) without its own
  "Derivation" and "Basis" subsections; a Derivation subsection that links to
  no equation (#<topic>-eq-<nnn>) of docs/derivations/ or docs/formulation/ or
  to no docs/design/ document; a Basis subsection that cites nothing from
  docs/references/bibliography.md or links to no docs/verification/ record;
  an executable page without a feature;
- a page without a line "Verified at M<n>" (an optional part suffix such as
  "M5 part A" counts as M5), or whose <n> is older than the latest milestone
  marked Done in the milestone table of ROADMAP.md;
- a link into docs/formulation/, docs/derivations/, samples/ or
  docs/references/ whose file or explicit anchor <a id="..."></a> does not
  exist; an equation ID (`TOPIC-EQ-NNN`) that is not active in
  docs/provenance/equation-id-registry.tsv; a link labelled with an equation
  ID that does not point to the anchor of that ID;
- a regression-case name (a code span outside a link label whose first
  hyphen-separated component is that of an existing case under
  regressions/M*/ or regressions/G*/) on a line of an "Examples" section or on a line that
  mentions a "regression case", when no such directory <name>/ exists.

Exit status: 0 when no problem is found, 1 otherwise, 2 for a usage error.
"""

from __future__ import annotations

import argparse
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

CMAKE_CALL = re.compile(r"\b(add_executable|target_sources|target_link_libraries|add_library)\s*\(([^)]*)\)")
LOCAL_INCLUDE = re.compile(r'^[ \t]*#[ \t]*include[ \t]+"([^"]+)"', re.MULTILINE)
KNOWN_KEYS_CALL = re.compile(r"\brequire_known_keys\s*\(")
INITIALIZER_LIST = re.compile(
    r"std::initializer_list\s*<\s*std::string_view\s*>\s*[A-Za-z_][A-Za-z0-9_]*\s*\{")
STRING_CONSTANT = re.compile(
    r'(?:constexpr|const)\s+(?:std::string_view|std::string)\s+([A-Za-z_][A-Za-z0-9_]*)'
    r'\s*(?:=\s*"([^"\\]*)"|\{\s*"([^"\\]*)"\s*\}|\(\s*"([^"\\]*)"\s*\))?\s*;')
STRING_LITERAL = re.compile(r'"([^"\\]*)"')
IDENTIFIER = re.compile(r"\b([A-Za-z_][A-Za-z0-9_]*)\b")
KEY = re.compile(r"^[a-z][a-z0-9_]*$")
HEADING = re.compile(r"^(#{1,6})\s+(.*?)\s*#*\s*$")
FENCE = re.compile(r"^\s*(```+|~~~+)")
CODE_SPAN = re.compile(r"`([^`\n]+)`")
LINK = re.compile(r"(?<!!)\[[^\]\n]+\]\(([^)\s]+)(?:\s+[^)]*)?\)")
LINK_WHOLE = re.compile(r"(?<!!)\[[^\]\n]+\]\([^)\s]+(?:\s+[^)]*)?\)")
EQUATION_ANCHOR = re.compile(r"#[a-z][a-z0-9]*-eq-[0-9]{3}$")
EQUATION_ID = re.compile(r"\b([A-Z][A-Z0-9]*-EQ-[0-9]{3})\b")
LABELLED_LINK = re.compile(r"(?<!!)\[`?([^\]\n`]+)`?\]\(([^)\s]+)(?:\s+[^)]*)?\)")
EXPLICIT_ANCHOR = re.compile(r'<a\s+id="([^"]+)"></a>')
VERIFIED = re.compile(r"^Verified at M([0-9]+)\b", re.MULTILINE)
ROADMAP_ROW = re.compile(r"^\|\s*M([0-9]+)\s*\|.*\|\s*Done\s*\|\s*$", re.MULTILINE)
CASE_NAME = re.compile(r"^[a-z0-9]+(?:-[a-z0-9]+)+$")
SPAN_PATH = re.compile(r"^[A-Za-z_*][A-Za-z0-9_*]*(?:\.[A-Za-z0-9_*]+)*$")
CHECKED_TARGETS = ("docs/formulation/", "docs/derivations/", "samples/", "docs/references/")

# Sources under apps/ whose require_known_keys calls check other documents than the input: the line
# data and the exported Hamiltonian of the gausslet line. Their members are no input keys.
OTHER_DOCUMENTS = ("apps/common/gausslet_line.hpp", "apps/common/gausslet_data.hpp")

# Sections that a program refuses although it links the module that reads them, here for the table
# of solid harmonics of `basis` alone. The tests of the program check the refusal.
REFUSED_SECTIONS = {"mahoqc-gausslet-mp2": ("basis",), "mahoqc-gausslet-cc": ("basis",)}

CMAKE_KEYWORDS = {"WIN32", "MACOSX_BUNDLE", "EXCLUDE_FROM_ALL", "PRIVATE", "PUBLIC", "INTERFACE",
                  "STATIC", "SHARED", "OBJECT", "MODULE"}
NOT_FUNCTIONS = {"if", "for", "while", "switch", "catch", "return", "sizeof", "constexpr",
                 "decltype", "alignof", "noexcept", "requires", "static_assert"}
TRAILING_QUALIFIERS = ("const", "noexcept", "override", "final", "mutable")
SOURCE_SUFFIXES = (".cpp", ".hpp", ".h", ".cc", ".hh", ".ipp", ".tpp")
MAX_DEPTH = 12


# ---------------------------------------------------------------------------
# C++ text handling.


def strip_comments(text: str) -> str:
    """Remove // and /* */ comments, keeping string and character literals."""
    result = []
    index = 0
    length = len(text)
    while index < length:
        char = text[index]
        if char == '"' or (char == "'" and (index == 0 or not text[index - 1].isalnum())):
            end = index + 1
            while end < length and text[end] != char and text[end] != "\n":
                end += 2 if text[end] == "\\" else 1
            result.append(text[index:end + 1])
            index = end + 1
        elif text.startswith("//", index):
            end = text.find("\n", index)
            index = length if end < 0 else end
        elif text.startswith("/*", index):
            end = text.find("*/", index + 2)
            index = length if end < 0 else end + 2
        else:
            result.append(char)
            index += 1
    return "".join(result)


def mask_literals(text: str) -> str:
    """Replace the contents of string and character literals by spaces."""
    chars = list(text)
    index = 0
    length = len(text)
    while index < length:
        char = text[index]
        if char == '"' or (char == "'" and (index == 0 or not text[index - 1].isalnum())):
            end = index + 1
            while end < length and text[end] != char and text[end] != "\n":
                end += 2 if text[end] == "\\" else 1
            for inner in range(index + 1, min(end, length)):
                chars[inner] = " "
            index = end + 1
        else:
            index += 1
    return "".join(chars)


def matching(masked: str, open_index: int) -> int:
    """Index of the bracket that closes the one at `open_index`, or -1."""
    pairs = {"(": ")", "[": "]", "{": "}"}
    stack = []
    for index in range(open_index, len(masked)):
        char = masked[index]
        if char in pairs:
            stack.append(pairs[char])
        elif char in ")]}":
            if not stack or stack.pop() != char:
                return -1
            if not stack:
                return index
    return -1


def split_top(text: str, separator: str, masked: str | None = None) -> list[str]:
    """Split `text` at `separator` outside brackets and literals."""
    masked = mask_literals(text) if masked is None else masked
    parts = []
    depth = 0
    start = 0
    for index, char in enumerate(masked):
        if char in "([{":
            depth += 1
        elif char in ")]}":
            depth -= 1
        elif char == separator and depth == 0:
            parts.append(text[start:index])
            start = index + 1
    parts.append(text[start:])
    return parts


def call_arguments(text: str, masked: str, open_index: int) -> list[str] | None:
    """The arguments of the call whose '(' is at `open_index`."""
    close = matching(masked, open_index)
    if close < 0:
        return None
    inner = text[open_index + 1:close]
    if not inner.strip():
        return []
    return [part.strip() for part in split_top(inner, ",", masked[open_index + 1:close])]


@dataclass
class Function:
    name: str
    params: list[str]
    start: int
    end: int


def function_header(masked: str, brace: int) -> tuple[str, list[str]] | None:
    """Name and parameter names when the '{' at `brace` opens a function body."""
    index = brace - 1
    while True:
        while index >= 0 and masked[index].isspace():
            index -= 1
        for qualifier in TRAILING_QUALIFIERS:
            start = index - len(qualifier) + 1
            if start >= 0 and masked[start:index + 1] == qualifier and \
                    (start == 0 or not (masked[start - 1].isalnum() or masked[start - 1] == "_")):
                index = start - 1
                break
        else:
            break
    if index < 0 or masked[index] != ")":
        return None
    depth = 0
    open_index = -1
    for position in range(index, -1, -1):
        if masked[position] == ")":
            depth += 1
        elif masked[position] == "(":
            depth -= 1
            if depth == 0:
                open_index = position
                break
    if open_index < 0:
        return None
    end = open_index - 1
    while end >= 0 and masked[end].isspace():
        end -= 1
    start = end
    while start >= 0 and (masked[start].isalnum() or masked[start] in "_:~"):
        start -= 1
    name = masked[start + 1:end + 1].split("::")[-1]
    if not name or not (name[0].isalpha() or name[0] == "_") or name in NOT_FUNCTIONS:
        return None
    params = []
    inner = masked[open_index + 1:index]
    if inner.strip():
        for part in split_top(inner, ",", inner):
            declaration = split_top(part, "=", part)[0]
            found = re.search(r"([A-Za-z_][A-Za-z0-9_]*)\s*(?:\[[^\]]*\])?\s*$", declaration)
            params.append(found.group(1) if found else "")
    return name, params


def find_functions(masked: str) -> list[Function]:
    functions = []
    stack: list[tuple[int, tuple[str, list[str]] | None]] = []
    for index, char in enumerate(masked):
        if char == "{":
            inside = any(header is not None for _, header in stack)
            stack.append((index, None if inside else function_header(masked, index)))
        elif char == "}" and stack:
            start, header = stack.pop()
            if header is not None:
                functions.append(Function(header[0], header[1], start, index))
    return functions


@dataclass
class Source:
    path: Path
    relative: str
    text: str
    masked: str
    functions: list[Function] = field(default_factory=list)

    @classmethod
    def read(cls, path: Path, root: Path) -> "Source":
        text = strip_comments(path.read_text(encoding="utf-8"))
        masked = mask_literals(text)
        relative = path.resolve().relative_to(root.resolve()).as_posix()
        return cls(path, relative, text, masked, find_functions(masked))

    def enclosing(self, position: int) -> Function | None:
        for function in self.functions:
            if function.start < position < function.end:
                return function
        return None

    def line(self, position: int) -> int:
        return self.text.count("\n", 0, position) + 1


def keys_in_list(body: str, evaluator: Evaluator, source: Source, position: int) -> set[str]:
    keys = set()
    without_literals = STRING_LITERAL.sub(" ", body)
    for literal in STRING_LITERAL.findall(body):
        if KEY.match(literal):
            keys.add(literal)
    for identifier in IDENTIFIER.findall(without_literals):
        for value in evaluator.evaluate(identifier, source, position) or ():
            if KEY.match(value):
                keys.add(value)
    return keys


def still_in_block(masked: str, start: int, position: int) -> bool:
    """False once the block containing start has closed."""
    level = 0
    for brace in re.findall(r"[{}]", masked[start:position]):
        level += 1 if brace == "{" else -1
        if level < 0:
            return False
    return True


def literal_range(expression: str) -> set[str] | None:
    """Resolve the entire initializer list or none of it."""
    expression = expression.strip()
    if not (expression.startswith("{") and expression.endswith("}")):
        return None
    items = split_top(expression[1:-1].rstrip().removesuffix(","), ",")
    if not all(STRING_LITERAL.fullmatch(item.strip()) for item in items):
        return None
    return {item.strip()[1:-1] for item in items}


def normalize_path(path: str) -> str:
    path = re.sub(r"\[[^\]]*\]", "", path)
    return ".".join(part for part in path.split(".") if part)


class Evaluator:
    """Static evaluation of location arguments within a set of sources."""

    def __init__(self, sources: list[Source]) -> None:
        self.sources = sources
        self.constants: dict[str, list[tuple[Source, int, str]]] = {}
        self.includes: dict[Path, set[Path]] = {}
        for source in sources:
            for match in STRING_CONSTANT.finditer(source.text):
                if source.enclosing(match.start()) is None:
                    value = next((group for group in match.groups()[1:] if group is not None), "")
                    self.constants.setdefault(match.group(1), []).append((source, match.start(), value))

    def constant(self, name: str, source: Source, position: int) -> set[str] | None:
        declarations = self.constants.get(name, [])
        local = [value for owner, start, value in declarations if owner is source and start < position]
        if local:
            return {local[-1]}
        if not declarations:
            return None
        if source.path not in self.includes:
            root = source.path.parents[len(Path(source.relative).parts) - 1]
            self.includes[source.path] = set(include_closure([source.path], root))
        values = {value for owner, _, value in declarations
                  if owner is not source and owner.path in self.includes[source.path]}
        return values if len(values) == 1 else None

    def evaluate(self, expression: str, source: Source, position: int, depth: int = 0,
                 visiting: frozenset = frozenset()) -> set[str] | None:
        if depth > MAX_DEPTH:
            return None
        expression = expression.strip()
        parts = split_top(expression, "+")
        if len(parts) > 1:
            results = {""}
            for part in parts:
                values = self.atom(part.strip(), source, position, depth, visiting) or {"*"}
                results = {left + right for left in results for right in values}
            return {normalize_path(value) for value in results}
        values = self.atom(expression, source, position, depth, visiting)
        return None if values is None else {normalize_path(value) for value in values}

    def atom(self, expression: str, source: Source, position: int, depth: int,
             visiting: frozenset) -> set[str] | None:
        masked = mask_literals(expression)
        if expression.startswith("(") and matching(masked, 0) == len(expression) - 1:
            return self.evaluate(expression[1:-1], source, position, depth + 1, visiting)
        literal = re.fullmatch(r'"([^"\\]*)"', expression)
        if literal:
            return {literal.group(1)}
        call = re.fullmatch(r"([A-Za-z_][A-Za-z0-9_:]*)\s*(?:<[^()]*>)?\s*([({])", masked, re.DOTALL)
        if call is None:
            call = re.match(r"([A-Za-z_][A-Za-z0-9_:]*)\s*(?:<[^()]*>)?\s*([({])", masked)
            if call is not None and matching(masked, call.end(2) - 1) != len(expression) - 1:
                call = None
        if call is not None:
            name = call.group(1).split("::")[-1]
            arguments = call_arguments(expression, masked, call.end(2) - 1) or []
            if name in ("string", "string_view") and len(arguments) == 1:
                return self.evaluate(arguments[0], source, position, depth + 1, visiting)
            if name == "member_location" and len(arguments) == 2:
                parents = self.evaluate(arguments[0], source, position, depth + 1, visiting)
                keys = self.evaluate(arguments[1], source, position, depth + 1, visiting)
                if parents is None or keys is None:
                    return None
                return {f"{parent}.{key}" if parent else key for parent in parents for key in keys}
            if name == "element_location" and arguments:
                return self.evaluate(arguments[0], source, position, depth + 1, visiting)
            return None
        identifier = re.fullmatch(r"(?:[A-Za-z_][A-Za-z0-9_]*::)*([A-Za-z_][A-Za-z0-9_]*)", expression)
        if identifier:
            return self.identifier(identifier.group(1), source, position, depth, visiting)
        return None

    def identifier(self, name: str, source: Source, position: int, depth: int,
                   visiting: frozenset) -> set[str] | None:
        function = source.enclosing(position)
        if function is not None:
            # Walk backwards through declarations, skipping closed sibling
            # blocks. An unsupported binding still shadows outer constants.
            pattern = re.compile(r"(?:\bfor\s*(\()\s*)?(?:const\s+)?\b(?:std::string_view|std::string|auto)\b"
                                 r"\s*(?:const\s+)?&{0,2}\s*" + re.escape(name) + r"\s*([=({;:])")
            for declaration in reversed(list(pattern.finditer(source.masked, function.start, position))):
                begin = declaration.end()
                kind = declaration.group(2)
                if kind == ":":
                    if not declaration.group(1):
                        continue
                    close = matching(source.masked, declaration.start(1))
                    if close < begin or close >= position:
                        continue
                    block = re.compile(r"\s*\{").match(source.masked, close + 1)
                    if not block or not block.end() <= position < matching(source.masked, block.end() - 1):
                        continue
                    return literal_range(source.text[begin:close])
                if not still_in_block(source.masked, declaration.start(), position):
                    continue
                if kind == ";":
                    return {""}
                end = source.masked.find(";", begin) if kind == "=" else matching(source.masked, begin - 1)
                return self.evaluate(source.text[begin:end], source, declaration.start(), depth + 1, visiting)
            if name in function.params:
                return self.callers(function.name, function.params.index(name), depth, visiting)
        return self.constant(name, source, position)

    def callers(self, function: str, index: int, depth: int, visiting: frozenset) -> set[str] | None:
        key = (function, index)
        if key in visiting:
            return None
        visiting = visiting | {key}
        results: set[str] = set()
        pattern = re.compile(r"\b" + re.escape(function) + r"\s*(?:<[^;(){}]*>)?\s*\(")
        for source in self.sources:
            for match in pattern.finditer(source.masked):
                arguments = call_arguments(source.text, source.masked, match.end() - 1)
                if arguments is None or len(arguments) <= index:
                    continue
                values = self.evaluate(arguments[index], source, match.start(), depth + 1, visiting)
                if values is not None:
                    results |= values
        return results or None


@dataclass
class KeyCall:
    source: Source
    position: int
    keys: set[str]
    named: bool
    location: str


def known_keys_calls(source: Source, evaluator: Evaluator) -> list[KeyCall]:
    calls = []
    for match in KNOWN_KEYS_CALL.finditer(source.masked):
        before = source.masked[:match.start()].rstrip()
        if re.search(r"\bvoid$", before):
            continue  # The declaration or definition of the function itself.
        arguments = call_arguments(source.text, source.masked, match.end() - 1)
        if arguments is None or len(arguments) < 3:
            continue
        listed = arguments[1]
        if listed.startswith("{"):
            calls.append(KeyCall(source, match.start(), keys_in_list(listed[1:-1], evaluator, source, match.start()),
                                 False, arguments[2]))
        else:
            calls.append(KeyCall(source, match.start(), set(), True, arguments[2]))
    return calls


# ---------------------------------------------------------------------------
# CMake: executables, their sources and linked modules.


def cmake_calls(path: Path) -> list[tuple[str, list[str]]]:
    text = "\n".join(line.split("#", 1)[0] for line in path.read_text(encoding="utf-8").splitlines())
    return [(command, arguments.split()) for command, arguments in CMAKE_CALL.findall(text)]


@dataclass
class Executable:
    name: str
    directory: Path
    sources: list[Path] = field(default_factory=list)
    libraries: list[str] = field(default_factory=list)
    problems: list[str] = field(default_factory=list)


def executables(root: Path) -> dict[str, Executable]:
    found: dict[str, Executable] = {}
    for cmake in sorted((root / "apps").glob("*/CMakeLists.txt")):
        relative = cmake.relative_to(root).as_posix()
        for command, arguments in cmake_calls(cmake):
            if not arguments or not arguments[0].startswith("mahoqc-"):
                continue
            name = arguments[0]
            if command == "add_executable":
                if "ALIAS" in arguments or "IMPORTED" in arguments:
                    continue
                found.setdefault(name, Executable(name, cmake.parent))
            executable = found.get(name)
            if executable is None:
                continue
            if command in ("add_executable", "target_sources"):
                for token in arguments[1:]:
                    if token in CMAKE_KEYWORDS:
                        continue
                    if "${" in token or "$<" in token:
                        executable.problems.append(
                            f"{relative}: the source {token} of {name} cannot be read by the checker")
                        continue
                    path = cmake.parent / token
                    if not path.is_file():
                        executable.problems.append(f"{relative}: the source {token} of {name} does not exist")
                        continue
                    executable.sources.append(path)
            elif command == "target_link_libraries":
                executable.libraries.extend(token for token in arguments[1:] if token not in CMAKE_KEYWORDS)
    return found


def module_libraries(root: Path) -> tuple[dict[str, Path], dict[str, list[str]]]:
    """Map library names (target and alias) to module directories, and their links."""
    directory_of: dict[str, Path] = {}
    links: dict[str, list[str]] = {}
    for cmake in sorted((root / "modules").glob("*/CMakeLists.txt")):
        calls = cmake_calls(cmake)
        for command, arguments in calls:
            if command == "add_library" and arguments:
                if len(arguments) >= 3 and arguments[1] == "ALIAS":
                    directory_of[arguments[0]] = cmake.parent
                    directory_of[arguments[2]] = cmake.parent
                else:
                    directory_of[arguments[0]] = cmake.parent
        for command, arguments in calls:
            if command == "target_link_libraries" and arguments and arguments[0] in directory_of:
                links.setdefault(arguments[0], []).extend(
                    token for token in arguments[1:] if token not in CMAKE_KEYWORDS)
    return directory_of, links


def module_files(directory: Path) -> list[Path]:
    files = []
    for part in ("src", "include"):
        base = directory / part
        if base.is_dir():
            files.extend(path for path in sorted(base.rglob("*"))
                         if path.is_file() and path.suffix in SOURCE_SUFFIXES)
    return files


def include_closure(start: list[Path], root: Path) -> list[Path]:
    include_directories = sorted(root.glob("modules/*/include"))
    allowed = [(root / "apps").resolve(), (root / "modules").resolve()]
    seen: list[Path] = []
    pending = [path.resolve() for path in start]
    while pending:
        path = pending.pop()
        if path in seen or not path.is_file():
            continue
        seen.append(path)
        for include in LOCAL_INCLUDE.findall(path.read_text(encoding="utf-8")):
            for base in [path.parent, *include_directories]:
                candidate = (base / include).resolve()
                if candidate.is_file() and any(directory in candidate.parents for directory in allowed):
                    pending.append(candidate)
                    break
    return seen


def executable_files(executable: Executable, root: Path) -> list[Path]:
    """Own sources, their includes, and the files of the linked modules."""
    directory_of, links = module_libraries(root)
    files = include_closure(executable.sources, root)
    pending = list(executable.libraries)
    linked: list[str] = []
    while pending:
        library = pending.pop()
        if library in linked or library not in directory_of:
            continue
        linked.append(library)
        target = next((name for name, path in directory_of.items()
                       if path == directory_of[library] and name in links), None)
        if target is not None:
            pending.extend(links[target])
        pending.extend(links.get(library, []))
    for directory in sorted({directory_of[library] for library in linked}):
        for path in module_files(directory):
            if path.resolve() not in files:
                files.append(path.resolve())
    return files


@dataclass
class KeyScan:
    pairs: set[tuple[str, str]]
    attributed: set[tuple[str, int]]
    problems: list[str]


def scan_executable(executable: Executable, root: Path) -> KeyScan:
    """The (parent path, key) pairs an executable accepts."""
    sources = [Source.read(path, root) for path in executable_files(executable, root)]
    evaluator = Evaluator(sources)
    named_keys: set[str] = set()
    for source in sources:
        if source.relative.startswith("apps/"):
            for match in INITIALIZER_LIST.finditer(source.text):
                close = matching(source.masked, match.end() - 1)
                if close > 0:
                    named_keys |= keys_in_list(source.text[match.end():close], evaluator, source, match.start())
    pairs: set[tuple[str, str]] = set()
    attributed: set[tuple[str, int]] = set()
    problems: list[str] = []
    for source in sources:
        if source.relative in OTHER_DOCUMENTS:
            continue
        for call in known_keys_calls(source, evaluator):
            locations = evaluator.evaluate(call.location, source, call.position)
            where = f"{source.relative}:{source.line(call.position)}"
            if locations is None:
                if source.relative.startswith("apps/"):
                    problems.append(f"{where}: the location {call.location} of a require_known_keys "
                                    f"call of {executable.name} cannot be evaluated")
                continue
            keys = named_keys if call.named else call.keys
            if not keys:
                continue
            attributed.add((source.relative, source.line(call.position)))
            for location in locations:
                if location.split(".")[0] in REFUSED_SECTIONS.get(executable.name, ()):
                    continue
                for key in keys:
                    pairs.add((location, key))
    return KeyScan(pairs, attributed, problems)


def module_calls(root: Path) -> list[tuple[str, int]]:
    calls = []
    for directory in sorted(path for path in (root / "modules").glob("*") if path.is_dir()):
        for path in module_files(directory):
            source = Source.read(path, root)
            for call in known_keys_calls(source, Evaluator([source])):
                calls.append((source.relative, source.line(call.position)))
    return calls


def keys_of_executable(executable: Executable, root: Path) -> set[tuple[str, str]]:
    return scan_executable(executable, root).pairs


# ---------------------------------------------------------------------------
# Manual pages.


def page_lines(text: str) -> list[tuple[int, str, bool]]:
    """(line number, line, inside a fenced block) for each line."""
    lines = []
    in_fence = False
    marker = ""
    for number, line in enumerate(text.splitlines(), start=1):
        fence = FENCE.match(line)
        if fence:
            if not in_fence:
                in_fence, marker = True, fence.group(1)[0]
            elif fence.group(1)[0] == marker:
                in_fence = False
            lines.append((number, line, True))
            continue
        lines.append((number, line, in_fence))
    return lines


@dataclass
class Section:
    level: int
    title: str
    lines: list[str]
    children: list["Section"] = field(default_factory=list)


def sections(text: str) -> list[Section]:
    """Every heading section of the page, with its lines (subsections included)."""
    found: list[Section] = []
    open_sections: list[Section] = []
    for _, line, fenced in page_lines(text):
        heading = None if fenced else HEADING.match(line)
        if heading:
            level = len(heading.group(1))
            while open_sections and open_sections[-1].level >= level:
                open_sections.pop()
            section = Section(level, heading.group(2), [])
            if open_sections:
                open_sections[-1].children.append(section)
            found.append(section)
            open_sections.append(section)
            continue
        for section in open_sections:
            section.lines.append(line)
    return found


def spans(lines: list[str]) -> list[str]:
    return [span.strip() for line in lines for span in CODE_SPAN.findall(line)]


def span_path(span: str) -> list[str] | None:
    text = re.sub(r"\[[^\]]*\]", "", span)
    text = re.sub(r"<[^<>.]*>", "*", text)
    if not SPAN_PATH.match(text):
        return None
    return [part for part in text.split(".") if part]


def components_match(left: str, right: str) -> bool:
    return left == right or left == "*" or right == "*"


def contains_at(path: list[str], target: list[str], anchored: bool) -> bool:
    offsets = [0] if anchored else range(len(path) - len(target) + 1)
    for offset in offsets:
        if offset + len(target) <= len(path) and all(
                components_match(path[offset + index], target[index]) for index in range(len(target))):
            return True
    return False


def row_subjects(line: str) -> list[str]:
    """The spans that name what a table row is about.

    These are the first code span of the first cell and every cell that
    consists of one code span only (for example a location column); the other
    spans of the row are its content.
    """
    cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
    subjects = []
    if cells:
        first = CODE_SPAN.findall(cells[0])
        if first:
            subjects.append(first[0].strip())
    for cell in cells[1:]:
        found = re.fullmatch(r"`([^`]+)`", cell)
        if found:
            subjects.append(found.group(1).strip())
    return subjects


def names_parent(parent: list[str], subjects: list[str], row_spans: list[str]) -> bool:
    """Whether a subject span names the parent path.

    A subject names it when it ends with the parent path, or when it is a
    leading part of the parent path and the remaining components are spans
    of the same row.
    """
    paths = [path for path in (span_path(span) for span in subjects) if path]
    plain = set(row_spans)
    for path in paths:
        if len(path) >= len(parent) and contains_at(path[len(path) - len(parent):], parent, True):
            return True
        if len(path) < len(parent) and contains_at(parent[:len(path)], path, True) and all(
                component == "*" or component in plain for component in parent[len(path):]):
            return True
    return False


def documented(parent: str, key: str, input_lines: list[str], page_sections: list[Section]) -> bool:
    parent_parts = [part for part in parent.split(".") if part]
    target = parent_parts + [key]
    for span in spans(input_lines):
        path = span_path(span)
        if path and contains_at(path, target, anchored=not parent_parts):
            return True
    if not parent_parts:
        return False
    for line in input_lines:
        if line.lstrip().startswith("|"):
            row = spans([line])
            if key in row and names_parent(parent_parts, row_subjects(line), row):
                return True
    for section in page_sections:
        title = spans([section.title])
        if names_parent(parent_parts, title, title) and key in spans(section.lines):
            return True
    return False


def links(lines: list[str]) -> list[str]:
    return [target for line in lines for target in LINK.findall(line)]


def check_features(relative: Path, page_sections: list[Section], required: bool) -> list[str]:
    problems = []
    features = [section for section in page_sections
                if section.level == 2 and any(child.title == "Details" for child in section.children)]
    if required and not features:
        problems.append(f"{relative}: no feature section (a \"##\" heading with a \"### Details\" subsection)")
    for feature in features:
        children = {child.title: child for child in feature.children}
        for title in ("Derivation", "Basis"):
            if title not in children:
                problems.append(f"{relative}: the feature \"{feature.title}\" has no \"{title}\" subsection")
        if "Derivation" in children:
            derivation = links(children["Derivation"].lines)
            if not any(("derivations/" in target or "formulation/" in target)
                       and EQUATION_ANCHOR.search(target) for target in derivation):
                problems.append(f"{relative}: the Derivation of \"{feature.title}\" links to no equation "
                                "of docs/derivations/ or docs/formulation/")
            if not any("design/" in target for target in derivation):
                problems.append(f"{relative}: the Derivation of \"{feature.title}\" links to no design document")
        if "Basis" in children:
            basis = links(children["Basis"].lines)
            if not any("references/bibliography.md" in target for target in basis):
                problems.append(f"{relative}: the Basis of \"{feature.title}\" cites nothing from the bibliography")
            if not any("verification/" in target for target in basis):
                problems.append(f"{relative}: the Basis of \"{feature.title}\" links to no verification record")
    return problems


def check_page(name: str, page: Path, pairs: set[tuple[str, str]], root: Path) -> list[str]:
    problems = []
    text = page.read_text(encoding="utf-8")
    relative = page.relative_to(root)
    page_sections = sections(text)
    inputs = [section for section in page_sections if section.level == 2 and section.title == "Input"]
    if not inputs:
        problems.append(f"{relative}: no section \"## Input\"")
    input_lines = [line for section in inputs for line in section.lines]
    for parent, key in sorted(pairs):
        if not documented(parent, key, input_lines, page_sections):
            path = f"{parent}.{key}" if parent else key
            problems.append(f"{relative}: the input key `{path}` accepted by {name} is not documented "
                            "in its Input section")
    problems.extend(check_features(relative, page_sections, required=True))
    return problems


def active_equations(root: Path) -> dict[str, tuple[str, str]]:
    """Map each active equation ID to its document and anchor."""
    registry = root / "docs" / "provenance" / "equation-id-registry.tsv"
    result: dict[str, tuple[str, str]] = {}
    if not registry.is_file():
        return result
    for line in registry.read_text(encoding="utf-8").splitlines()[1:]:
        fields = line.split("\t")
        if len(fields) >= 4 and fields[1] == "active":
            result[fields[0]] = (fields[2], fields[3])
    return result


def check_references(page: Path, root: Path, equations: dict[str, tuple[str, str]]) -> list[str]:
    """Links into formulation, derivations, samples and references; equation IDs."""
    problems = []
    relative = page.relative_to(root)
    for number, line, fenced in page_lines(page.read_text(encoding="utf-8")):
        if fenced:
            continue
        for identifier in EQUATION_ID.findall(line):
            if identifier not in equations:
                problems.append(f"{relative}:{number}: {identifier} is not an active equation ID")
        for label, target in LABELLED_LINK.findall(line):
            if target.startswith(("http://", "https://", "mailto:")):
                continue
            path_text, _, fragment = target.partition("#")
            resolved = (page.parent / path_text).resolve() if path_text else page.resolve()
            try:
                inside = resolved.relative_to(root.resolve()).as_posix()
            except ValueError:
                problems.append(f"{relative}:{number}: link {target} leaves the repository")
                continue
            if not inside.startswith(CHECKED_TARGETS):
                continue
            if not resolved.exists():
                problems.append(f"{relative}:{number}: link {target}: the target no longer exists")
                continue
            if fragment and resolved.is_file():
                anchors = set(EXPLICIT_ANCHOR.findall(resolved.read_text(encoding="utf-8")))
                if fragment not in anchors:
                    problems.append(f"{relative}:{number}: link {target}: no anchor {fragment}")
            labelled = EQUATION_ID.fullmatch(label.strip())
            if labelled and labelled.group(1) in equations:
                document, anchor = equations[labelled.group(1)]
                if inside != document or fragment != anchor:
                    problems.append(f"{relative}:{number}: the link labelled {label.strip()} "
                                    f"points to {target}, not to {document}#{anchor}")
    return problems


def regression_cases(root: Path) -> set[str]:
    return {path.name for path in root.glob("regressions/[MG]*/*") if path.is_dir()}


def check_case_names(page: Path, root: Path, cases: set[str]) -> list[str]:
    problems = []
    if not cases:
        return problems
    prefixes = {name.split("-", 1)[0] for name in cases}
    relative = page.relative_to(root)
    in_examples = False
    for number, line, fenced in page_lines(page.read_text(encoding="utf-8")):
        heading = None if fenced else HEADING.match(line)
        if heading:
            if len(heading.group(1)) <= 2:
                in_examples = heading.group(2) == "Examples"
            continue
        if fenced or not (in_examples or "regression case" in line.lower()):
            continue
        for span in CODE_SPAN.findall(LINK_WHOLE.sub(" ", line)):
            name = span.strip().rstrip("/")
            if CASE_NAME.match(name) and name.split("-", 1)[0] in prefixes and name not in cases:
                problems.append(f"{relative}:{number}: the regression case `{name}` does not exist "
                                "under regressions/")
    return problems


def latest_done_milestone(root: Path) -> int | None:
    roadmap = root / "ROADMAP.md"
    if not roadmap.is_file():
        return None
    done = [int(number) for number in ROADMAP_ROW.findall(roadmap.read_text(encoding="utf-8"))]
    return max(done) if done else None


def check_manual(root: Path) -> tuple[int, int, list[str]]:
    manual = root / "docs" / "manual"
    problems: list[str] = []
    equations = active_equations(root)
    latest = latest_done_milestone(root)
    cases = regression_cases(root)
    found = executables(root)
    pages = {f"{name}.md" for name in found}
    for page in sorted(manual.glob("*.md")):
        text = page.read_text(encoding="utf-8")
        relative = page.relative_to(root)
        verified = VERIFIED.search(text)
        if not verified:
            problems.append(f"{relative}: no line \"Verified at M<n>\" records the milestone of its "
                            "last verification")
        elif latest is not None and int(verified.group(1)) < latest:
            problems.append(f"{relative}: verified at M{verified.group(1)}, before M{latest}, the latest "
                            "milestone marked Done in ROADMAP.md")
        problems.extend(check_references(page, root, equations))
        problems.extend(check_case_names(page, root, cases))
        if page.name not in pages:
            problems.extend(check_features(relative, sections(text), required=False))
    index = manual / "README.md"
    index_text = index.read_text(encoding="utf-8") if index.is_file() else ""
    if not index.is_file():
        problems.append("docs/manual/README.md does not exist")
    key_count = 0
    attributed: set[tuple[str, int]] = set()
    for name, executable in sorted(found.items()):
        problems.extend(executable.problems)
        scan = scan_executable(executable, root)
        problems.extend(scan.problems)
        attributed |= scan.attributed
        key_count += len(scan.pairs)
        page = manual / f"{name}.md"
        if not page.is_file():
            problems.append(f"docs/manual/{name}.md does not exist: the executable {name} "
                            f"({executable.directory.relative_to(root).as_posix()}/) has no manual page")
            continue
        if f"({name}.md" not in index_text:
            problems.append(f"docs/manual/README.md does not link to {name}.md")
        problems.extend(check_page(name, page, scan.pairs, root))
    for relative, line in module_calls(root):
        if (relative, line) not in attributed:
            problems.append(f"{relative}:{line}: this require_known_keys call is attributed to no "
                            "executable (no executable links its module, or its location never resolves)")
    return len(found), key_count, problems


def main(arguments: list[str]) -> int:
    parser = argparse.ArgumentParser(
        prog="check-manual",
        description="Verify that docs/manual/ covers every executable and its input keys, that "
                    "every feature has its Derivation and Basis, and that the pages are current.",
        epilog="Exit status: 0 valid, 1 problems found, 2 usage error.")
    parser.add_argument("--root", type=Path, default=ROOT,
                        help="the repository root (default: this repository)")
    parser.add_argument("--list-keys", action="store_true",
                        help="print the accepted (parent path, key) pairs of each executable and exit")
    options = parser.parse_args(arguments)
    root = options.root.resolve()
    if options.list_keys:
        for name, executable in sorted(executables(root).items()):
            for parent, key in sorted(keys_of_executable(executable, root)):
                print(f"{name}\t{parent}.{key}" if parent else f"{name}\t{key}")
        return 0
    count, key_count, problems = check_manual(root)
    for problem in problems:
        print(f"ERROR {problem}", file=sys.stderr)
    if problems:
        print(f"check-manual: {count} executable(s), {len(problems)} problem(s)", file=sys.stderr)
        return 1
    print(f"Manual check passed: {count} executable(s), {key_count} accepted input key path(s) documented")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
