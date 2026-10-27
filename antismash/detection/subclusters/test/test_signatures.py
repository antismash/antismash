# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import unittest
from unittest.mock import mock_open, patch

from antismash.common import json
from antismash.detection.subclusters import signatures
from antismash.detection.subclusters.signatures import SubclusterHmmSignature, get_signatures


def build_signature(name):
    return SubclusterHmmSignature(name, "desc", 10, f"{name}.hmm", accession="PF00001.1")


class TestSignatures(unittest.TestCase):
    def setUp(self):
        signatures._SIGNATURE_CACHE.clear()

    def tearDown(self):
        signatures._SIGNATURE_CACHE.clear()

    def test_load(self):
        sigs = [build_signature(c) for c in "ABC"]
        text = f"{json.dumps([s.to_json() for s in sigs])}"
        with patch("builtins.open", mock_open(read_data=text)):
            with patch.object(signatures, "_get_db_path", return_value="dummy"):
                sigs_read = signatures._read_signatures("dummy")
        assert [s.name for s in sigs] == [s.name for s in sigs_read]

    def test_loads_once(self):
        sigs = [build_signature("A"), build_signature("B")]
        with patch.object(signatures, "_read_signatures", return_value=sigs) as patched:
            with patch.object(signatures, "_get_db_path", return_value="dummy"):
                first = get_signatures()
            assert get_signatures() is first
        patched.assert_called_once()
        assert first == {"A": sigs[0], "B": sigs[1]}

    def test_duplicate_names(self):
        sigs = [build_signature("A"), build_signature("A")]
        with patch.object(signatures, "_read_signatures", return_value=sigs):
            with patch.object(signatures, "_get_db_path", return_value="dummy"):
                with self.assertRaisesRegex(ValueError, "Duplicate signature names"):
                    get_signatures()

    def test_serialisation(self):
        sig = build_signature("dummy")
        sig.accession = ""
        sig.seeds = ""
        raw = json.loads(json.dumps(sig.to_json()))
        assert "seed_count" not in raw
        assert "accession" not in raw
        rebuilt = SubclusterHmmSignature(**raw)
        assert rebuilt.name == sig.name
        assert rebuilt.cutoff == sig.cutoff
        assert not rebuilt.seed_count
        assert not rebuilt.accession

        sig.accession = "acc"
        sig.seed_count = 5
        rebuilt = SubclusterHmmSignature(**json.loads(json.dumps(sig.to_json())))
        assert rebuilt.accession == "acc"
        assert rebuilt.seed_count == 5
