# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring,too-many-public-methods

import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from antismash.common import path


class TestChangedDir(unittest.TestCase):
    def setUp(self):
        self.original_dir = os.getcwd()

    def tearDown(self):
        os.chdir(self.original_dir)

    def test_functions(self):
        with TemporaryDirectory() as tmpdir:
            assert os.getcwd() != tmpdir
            with path.changed_directory(tmpdir):
                assert os.getcwd() == os.path.realpath(tmpdir)
            assert os.getcwd() == self.original_dir

    def test_with_errors(self):
        try:
            with TemporaryDirectory() as tmpdir:
                with path.changed_directory(tmpdir):
                    raise ValueError("die mid-context")
        except ValueError as err:
            assert "die mid-context" in str(err)
        finally:
            assert os.getcwd() == self.original_dir


class TestFindVersioned(unittest.TestCase):
    def test_missing_base(self):
        with TemporaryDirectory() as temp:
            with self.assertRaises(FileNotFoundError):
                path.find_versioned_database(os.path.join(temp, "missing"))

    def test_missing_sub_dir(self):
        with TemporaryDirectory() as temp:
            with self.assertRaises(FileNotFoundError):
                path.find_versioned_database(temp, "missing", "sub", "dirs")

    def test_missing_any_version(self):
        with TemporaryDirectory() as temp:
            with self.assertRaises(FileNotFoundError):
                path.find_versioned_database(temp, version="latest")

    def test_not_a_dir(self):
        base, name = os.path.split(__file__)
        with self.assertRaises(FileNotFoundError):
            path.find_versioned_database(base, version=name)

    def test_versioning(self):
        with TemporaryDirectory() as temp:
            base = Path(temp)
            earlier = base / "sub" / "1.0"
            later = base / "sub" / "1.5"
            bad = base / "sub" / "2bad"

            for version in [earlier, later, bad]:
                os.makedirs(version)
                with open(version / "some_db", "w", encoding="utf-8"):
                    pass

            with self.assertRaisesRegex(ValueError, "version naming"):
                path.find_versioned_database(temp, "sub", version="latest")
            assert path.find_versioned_database(temp, "sub", version="latest",
                                                ignore_invalid=True) == str(later)
            assert path.find_versioned_database(temp, "sub", version="1.0") == str(earlier)
            assert path.find_versioned_database(temp, "sub", version="2bad") == str(bad)
