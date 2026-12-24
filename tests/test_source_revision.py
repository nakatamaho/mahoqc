#!/usr/bin/env python3
"""The version text and the source revision written by cmake/source_revision.cmake.

docs/design/input-output-schema.md, "Version text". The script runs in CMake
script mode on scratch Git repositories whose commits have stated dates; the
expected UTC dates are worked out by hand next to each case. Each run is
repeated in several host time zones and locales.

Exits with status 77, reported as skipped by CTest, when Git is not installed.

Usage: test_source_revision.py <cmake> <source_revision.cmake>
"""

from __future__ import annotations

import os
import re
import shutil
import stat
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

CMAKE = ""
SCRIPT = Path()
GIT = shutil.which("git") or ""

# POSIX time zones, which need no zone database: UTC, nine hours east, eight
# hours west. The locale need not be installed; the C library then uses "C".
HOSTS = (("UTC0", "C"), ("JST-9", "ja_JP.UTF-8"), ("PST8", "de_DE.UTF-8"))


def environment(**extra: str) -> dict[str, str]:
    """The environment without Git settings of the caller or the user."""
    result = {key: value for key, value in os.environ.items()
              if not key.startswith("GIT_") and key != "SOURCE_DATE_EPOCH"}
    result.update(GIT_CONFIG_GLOBAL=os.devnull, GIT_CONFIG_NOSYSTEM="1", **extra)
    return result


class SourceRevision(unittest.TestCase):
    def setUp(self) -> None:
        scratch = tempfile.TemporaryDirectory(prefix="mahoqc-source-revision-")
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        self.source = self.root / "source tree"
        self.source.mkdir()
        self.output = self.root / "source_revision.cpp"

    def git(self, *arguments: str, **extra: str) -> str:
        return subprocess.run([GIT, "-C", str(self.source), *arguments], env=environment(**extra),
                              check=True, capture_output=True, text=True).stdout.strip()

    def commit(self, committer_date: str, author_date: str | None = None) -> str:
        """Commits a change of one file; returns the full commit."""
        if not (self.source / ".git").exists():
            self.git("init", "--quiet")
        with (self.source / "file.txt").open("a", encoding="utf-8") as stream:
            stream.write(committer_date + "\n")
        self.git("add", "file.txt")
        people = {f"GIT_{role}_{item}": value for role in ("AUTHOR", "COMMITTER")
                  for item, value in (("NAME", "Test"), ("EMAIL", "test@example.invalid"))}
        self.git("commit", "--quiet", "--no-gpg-sign", "--message", "test",
                 GIT_COMMITTER_DATE=committer_date, GIT_AUTHOR_DATE=author_date or committer_date, **people)
        return self.git("rev-parse", "HEAD")

    def run_script(self, *definitions: str, milestone: str = "m008-dev", source: Path | None = None,
                   **extra: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run([CMAKE, f"-DSOURCE_DIR={source or self.source}", f"-DMILESTONE={milestone}",
                               f"-DOUTPUT={self.output}", *definitions, "-P", str(SCRIPT)],
                              env=environment(**extra), check=False, capture_output=True, text=True)

    def texts(self, *definitions: str, **options) -> tuple[str, str]:
        """(version, source revision), the same on every host of HOSTS."""
        found = set()
        for zone, locale in HOSTS:
            completed = self.run_script(*definitions, TZ=zone, LC_ALL=locale, **options)
            self.assertEqual(completed.returncode, 0, completed.stderr)
            content = self.output.read_text(encoding="utf-8")
            found.add(tuple(re.search(rf'^const char\* const {name} = "(.*)";$', content, re.M).group(1)
                            for name in ("version_text", "source_revision_text")))
        self.assertEqual(len(found), 1, f"the texts depend on the time zone or locale of the host: {found}")
        return found.pop()

    def fake_git(self, word: str, status: int = 1, output: str = "", *others: tuple[str, int, str]) -> str:
        """A git that prints `output` and exits with `status` when `word` is an argument, and likewise for
        each (word, status, output) of `others`; returns the definition."""
        program = self.root / "git"
        answers = "".join(f"    if [ \"$word\" = '{name}' ]; then printf '%s' '{text}'; exit {code}; fi\n"
                          for name, code, text in ((word, status, output), *others))
        program.write_text(f"#!/bin/sh\nfor word in \"$@\"; do\n{answers}done\nexec '{GIT}' \"$@\"\n",
                           encoding="utf-8")
        program.chmod(program.stat().st_mode | stat.S_IXUSR)
        return f"-DGIT_EXECUTABLE={program}"

    def test_committer_zone_east(self) -> None:
        # 00:30 on 1 March at +0900 is 15:30 on 28 February in UTC.
        head = self.commit("2026-03-01T00:30:00+0900")
        self.assertEqual(self.texts(), ("20260228-m008-dev", head))

    def test_committer_zone_west(self) -> None:
        # 20:00 on 31 December at -0800 is 04:00 on 1 January in UTC.
        head = self.commit("2025-12-31T20:00:00-0800")
        self.assertEqual(self.texts(), ("20260101-m008-dev", head))

    def test_around_midnight_utc(self) -> None:
        self.commit("2026-12-24T23:59:59+0000")
        self.assertEqual(self.texts()[0], "20261224-m008-dev")
        self.commit("2026-12-25T00:00:00+0000")
        self.assertEqual(self.texts()[0], "20261225-m008-dev")

    def test_committer_not_author_date(self) -> None:
        self.commit("2026-05-06T12:00:00+0000", author_date="2024-02-03T12:00:00+0000")
        self.assertEqual(self.texts()[0], "20260506-m008-dev")

    def test_modified_tree(self) -> None:
        # The date stays that of the commit; only the revision has the suffix.
        head = self.commit("2026-05-06T12:00:00+0000")
        (self.source / "file.txt").write_text("changed\n", encoding="utf-8")
        self.assertEqual(self.texts(), ("20260506-m008-dev", head + "-modified"))

    def test_closed_milestone(self) -> None:
        head = self.commit("2026-05-06T12:00:00+0000")
        self.assertEqual(self.texts(milestone="m008"), ("20260506-m008", head))

    def test_no_git(self) -> None:
        self.commit("2026-05-06T12:00:00+0000")
        disabled = "-DCMAKE_DISABLE_FIND_PACKAGE_Git=TRUE"
        self.assertEqual(self.texts(disabled), ("unknown-m008-dev", "unknown"))
        self.assertEqual(self.texts(disabled, milestone="m008"), ("unknown-m008", "unknown"))

    def test_not_a_repository(self) -> None:
        self.assertEqual(self.texts(GIT_CEILING_DIRECTORIES=str(self.root)), ("unknown-m008-dev", "unknown"))

    def test_repository_without_commit(self) -> None:
        self.git("init", "--quiet")
        self.assertEqual(self.texts(), ("unknown-m008-dev", "unknown"))

    def test_inside_another_repository(self) -> None:
        self.commit("2026-05-06T12:00:00+0000")
        inner = self.source / "unpacked"
        inner.mkdir()
        self.assertEqual(self.texts(source=inner), ("unknown-m008-dev", "unknown"))

    def test_git_failures(self) -> None:
        head = self.commit("2026-05-06T12:00:00+0000")
        self.assertEqual(self.texts("-DGIT_EXECUTABLE=/nonexistent/git"), ("unknown-m008-dev", "unknown"))
        self.assertEqual(self.texts(self.fake_git("rev-parse")), ("unknown-m008-dev", "unknown"))
        self.assertEqual(self.texts(self.fake_git("--verify")), ("unknown-m008-dev", "unknown"))
        # The date alone fails: no output, a failure after output, or output
        # that is not a time of this commit.
        for status, output in ((1, ""), (0, ""), (1, f"1778068800 {head}"), (0, head), (0, f"17780 {'0' * 40}"),
                               (0, f"-5 {head}"), (0, f"99999999999999999999999 {head}")):
            with self.subTest(status=status, output=output):
                self.assertEqual(self.texts(self.fake_git("rev-list", status, output)), ("unknown-m008-dev", head))
        self.assertEqual(self.texts(self.fake_git("status")), ("20260506-m008-dev", head + "-modified"))

    def test_full_object_name(self) -> None:
        # HEAD is answered with a name of the stated form, and its date is
        # always available: 1778068800 is 2026-05-06T12:00:00Z.
        self.commit("2026-05-06T12:00:00+0000")
        for name in ("0123456789abcdef" * 2 + "01234567", "0123456789abcdef" * 4):
            with self.subTest(valid=name):
                git = self.fake_git("--verify", 0, name, ("rev-list", 0, f"1778068800 {name}"))
                self.assertEqual(self.texts(git), ("20260506-m008-dev", name))
        for name in ("", "abc1234", "a" * 39, "a" * 41, "a" * 63, "a" * 65, "A" * 40, "g" * 40):
            with self.subTest(invalid=name):
                git = self.fake_git("--verify", 0, name, ("rev-list", 0, f"1778068800 {name}"))
                self.assertEqual(self.texts(git), ("unknown-m008-dev", "unknown"))

    def test_replaced_commit(self) -> None:
        # A replacement of HEAD with the same tree and another date (git replace)
        # changes neither the date nor the revision of the source commit.
        self.commit("2026-05-05T12:00:00+0000")
        head = self.commit("2026-05-06T12:00:00+0000")
        original = self.git("cat-file", "commit", head)
        changed = original.replace(" 1778068800 +0000", " 1783339200 +0000")  # 2026-07-06T12:00:00Z
        self.assertNotEqual(changed, original)
        replacement = subprocess.run([GIT, "-C", str(self.source), "hash-object", "-t", "commit", "-w", "--stdin"],
                                     env=environment(), input=changed + "\n", check=True, capture_output=True,
                                     text=True).stdout.strip()
        self.git("replace", head, replacement)
        # Git itself now shows the date of the replacement for HEAD.
        self.assertEqual(self.git("log", "-1", "--format=%H %ct"), f"{head} 1783339200")
        self.assertEqual(self.texts(), ("20260506-m008-dev", head))

    def test_environment_epoch_is_not_used(self) -> None:
        self.commit("2026-05-06T12:00:00+0000")
        self.assertEqual(self.texts(SOURCE_DATE_EPOCH="0")[0], "20260506-m008-dev")

    def test_follows_commits_and_rewrites_only_changes(self) -> None:
        self.commit("2026-05-06T12:00:00+0000")
        self.texts()
        old = 1_000_000_000
        os.utime(self.output, (old, old))
        self.texts()
        self.assertEqual(self.output.stat().st_mtime, old, "an unchanged state rewrote the file")
        head = self.commit("2026-05-07T12:00:00+0000")
        self.assertEqual(self.texts(), ("20260507-m008-dev", head))
        self.assertNotEqual(self.output.stat().st_mtime, old)
        self.assertEqual([path.name for path in self.root.glob("source_revision.cpp*")], [self.output.name])

    def test_invalid_milestone(self) -> None:
        for milestone in ("", "m8", "m0008", "M008", "m008-", "m008-dev-dev", "8"):
            with self.subTest(milestone=milestone):
                completed = self.run_script(milestone=milestone)
                self.assertNotEqual(completed.returncode, 0)
                self.assertIn("MAHOQC_MILESTONE must be", completed.stderr)
                self.assertFalse(self.output.exists())


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print(__doc__.strip().splitlines()[-1], file=sys.stderr)
        sys.exit(2)
    CMAKE, SCRIPT = sys.argv[1], Path(sys.argv[2]).resolve()
    if not GIT:
        print("skipped: Git is not installed")
        sys.exit(77)
    unittest.main(argv=[sys.argv[0], *sys.argv[3:]], verbosity=2)
