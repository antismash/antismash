# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import dataclasses
import unittest
from unittest.mock import mock_open, patch

from antismash.common import json
from antismash.detection.subclusters import compounds
from antismash.detection.subclusters.compounds import CompoundInfo, get_compound


class TestReadCompounds(unittest.TestCase):
    def read(self, text):
        with patch.object(compounds, "_get_db_path", return_value="dummy") as patched_db:
            with patch("builtins.open", mock_open(read_data=text)):
                comp = compounds._read_compounds("dummy")
            patched_db.assert_not_called()
        return comp

    def test_simple(self):
        compound = CompoundInfo(name="name", smiles="CCO", classification=["amino acid"])
        result = self.read(json.dumps({"SCG0001": dataclasses.asdict(compound)}))
        assert result == {"SCG0001": compound}


class TestGetCompound(unittest.TestCase):
    def setUp(self):
        cache_patch = patch.dict(compounds._COMPOUND_CACHE, clear=True)
        cache_patch.start()
        self.addCleanup(cache_patch.stop)
        self.compound = CompoundInfo(name="name", smiles=None, classification=[])

    def test_loads_once(self):
        with patch.object(compounds, "_read_compounds",
                          return_value={"SCG0001": self.compound}) as patched:
            assert get_compound("SCG0001") is self.compound
            assert get_compound("SCG0001") is self.compound
        patched.assert_called_once()

    def test_unknown_rule(self):
        compounds._COMPOUND_CACHE = {"SCG0001": self.compound}
        with self.assertRaises(KeyError):
            get_compound("SCG9999")
