"""JSON reading and writing that keeps the text of every number.

Reading follows RFC 8259 with these additions: the text is UTF-8 without a byte
order mark, a key occurs at most once per object, NaN and infinity are rejected,
and a string holding a lone surrogate is rejected. Numbers are returned as
JsonNumber objects holding their text, never as float.

Writing reproduces the form of the MahoQC io writer
(modules/io/include/mahoqc/io/json.hpp, write_json): two spaces of indentation
per level, one member or element per line, ": " after a key, numbers as their
text, non-ASCII characters as UTF-8, and a final line feed.
"""

from __future__ import annotations

import json
import re
from pathlib import Path


class JsonError(Exception):
    """A document that is not valid JSON under the rules above."""


class JsonNumber:
    """A JSON number token, kept as its text."""

    __slots__ = ("text",)

    def __init__(self, text: str) -> None:
        self.text = text

    def __eq__(self, other: object) -> bool:
        return isinstance(other, JsonNumber) and other.text == self.text

    def __hash__(self) -> int:
        return hash(self.text)

    def __repr__(self) -> str:
        return f"JsonNumber({self.text!r})"

    def is_integer_token(self) -> bool:
        return INTEGER_PATTERN.fullmatch(self.text) is not None


INTEGER_PATTERN = re.compile(r"-?(?:0|[1-9][0-9]*)")
NUMBER_PATTERN = re.compile(r"-?(?:0|[1-9][0-9]*)(?:\.[0-9]+)?(?:[eE][-+]?[0-9]+)?")


def _reject_constant(name: str) -> None:
    raise JsonError(f"{name} is not a JSON number")


def _object_without_duplicates(pairs: list[tuple[str, object]]) -> dict:
    result: dict = {}
    for key, value in pairs:
        if key in result:
            raise JsonError(f'the key "{key}" occurs twice in one object')
        result[key] = value
    return result


def _check_strings(value: object) -> None:
    """Rejects strings with lone surrogates, which are not Unicode text."""
    stack = [value]
    while stack:
        item = stack.pop()
        if isinstance(item, str):
            if any(0xD800 <= ord(character) <= 0xDFFF for character in item):
                raise JsonError("a string holds a lone surrogate")
        elif isinstance(item, dict):
            for key, member in item.items():
                stack.append(key)
                stack.append(member)
        elif isinstance(item, list):
            stack.extend(item)


def loads(data: bytes | str) -> object:
    """Parses one JSON document. Raises JsonError."""
    if isinstance(data, bytes):
        if data.startswith(b"\xef\xbb\xbf"):
            raise JsonError("the document begins with a byte order mark")
        try:
            text = data.decode("utf-8")
        except UnicodeDecodeError as error:
            raise JsonError(f"the document is not valid UTF-8: {error}") from None
    else:
        text = data
    try:
        value = json.loads(
            text,
            parse_float=JsonNumber,
            parse_int=JsonNumber,
            parse_constant=_reject_constant,
            object_pairs_hook=_object_without_duplicates,
        )
    except json.JSONDecodeError as error:
        raise JsonError(f"line {error.lineno}, column {error.colno}: {error.msg}") from None
    except RecursionError:
        raise JsonError("the document nests too deeply") from None
    _check_strings(value)
    return value


def load_file(path: Path) -> object:
    """Reads and parses a file. Raises JsonError, naming the file."""
    try:
        data = Path(path).read_bytes()
    except OSError as error:
        raise JsonError(f"{path}: cannot be read: {error.strerror}") from None
    try:
        return loads(data)
    except JsonError as error:
        raise JsonError(f"{path}: {error}") from None


def _write_string(out: list[str], text: str) -> None:
    out.append('"')
    for character in text:
        if character == '"':
            out.append('\\"')
        elif character == "\\":
            out.append("\\\\")
        elif character == "\b":
            out.append("\\b")
        elif character == "\f":
            out.append("\\f")
        elif character == "\n":
            out.append("\\n")
        elif character == "\r":
            out.append("\\r")
        elif character == "\t":
            out.append("\\t")
        elif ord(character) < 0x20:
            out.append(f"\\u{ord(character):04x}")
        else:
            out.append(character)
    out.append('"')


def _write_value(out: list[str], value: object, level: int) -> None:
    if value is None:
        out.append("null")
    elif value is True:
        out.append("true")
    elif value is False:
        out.append("false")
    elif isinstance(value, JsonNumber):
        out.append(value.text)
    elif isinstance(value, int):
        out.append(str(value))
    elif isinstance(value, str):
        _write_string(out, value)
    elif isinstance(value, list):
        if not value:
            out.append("[]")
            return
        out.append("[\n")
        for index, element in enumerate(value):
            out.append("  " * (level + 1))
            _write_value(out, element, level + 1)
            out.append(",\n" if index + 1 < len(value) else "\n")
        out.append("  " * level + "]")
    elif isinstance(value, dict):
        if not value:
            out.append("{}")
            return
        out.append("{\n")
        items = list(value.items())
        for index, (key, member) in enumerate(items):
            out.append("  " * (level + 1))
            _write_string(out, key)
            out.append(": ")
            _write_value(out, member, level + 1)
            out.append(",\n" if index + 1 < len(items) else "\n")
        out.append("  " * level + "}")
    else:
        raise TypeError(f"cannot write a value of type {type(value).__name__} as JSON")


def dumps(value: object) -> str:
    """The text of a value in the form of the MahoQC io writer."""
    out: list[str] = []
    _write_value(out, value, 0)
    out.append("\n")
    return "".join(out)


def dump_bytes(value: object) -> bytes:
    return dumps(value).encode("utf-8")


# ---------------------------------------------------------------------------
# Paths into a document

PATH_STEP = re.compile(r"([a-z][a-z0-9_]*)((?:\[[0-9]+\])*)")


class PathError(Exception):
    """A malformed path."""


def parse_path(path: str) -> list[str | int]:
    """The steps of a path such as `results.total_energy` or `a.b[2].c`.

    The form is that of error locations in docs/design/input-output-schema.md,
    "Errors": keys joined by dots, array indices from zero in brackets.
    """
    if not path:
        raise PathError("the path is empty")
    steps: list[str | int] = []
    for part in path.split("."):
        match = PATH_STEP.fullmatch(part)
        if match is None:
            raise PathError(f'"{path}" is not a path of keys and indices')
        steps.append(match.group(1))
        for index in re.findall(r"\[([0-9]+)\]", match.group(2)):
            if len(index) > 1 and index.startswith("0"):
                raise PathError(f'"{path}" has an index with a leading zero')
            steps.append(int(index))
    return steps


_MISSING = object()


def get_path(document: object, path: str) -> object:
    """The value at `path`, or the sentinel MISSING when there is none."""
    node = document
    for step in parse_path(path):
        if isinstance(step, str):
            if not isinstance(node, dict) or step not in node:
                return _MISSING
            node = node[step]
        else:
            if not isinstance(node, list) or step >= len(node):
                return _MISSING
            node = node[step]
    return node


MISSING = _MISSING


def number_texts(value: object, skip: tuple[str, ...] = (), prefix: str = "") -> list[tuple[str, str]]:
    """Every number of a document in document order, as (path, text).

    A number is a JSON number token or a string that follows the JSON number
    grammar, which is how reals wider than binary64 are written. Paths listed
    in `skip` and everything below them are left out.
    """
    found: list[tuple[str, str]] = []

    def visit(node: object, path: str) -> None:
        if path in skip:
            return
        if isinstance(node, JsonNumber):
            found.append((path, node.text))
        elif isinstance(node, str):
            if NUMBER_PATTERN.fullmatch(node):
                found.append((path, node))
        elif isinstance(node, list):
            for index, element in enumerate(node):
                visit(element, f"{path}[{index}]")
        elif isinstance(node, dict):
            for key, member in node.items():
                visit(member, f"{path}.{key}" if path else key)

    visit(value, prefix)
    return found
