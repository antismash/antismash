# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import unittest
from io import StringIO

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature
from Bio.SeqRecord import SeqRecord

from antismash.common.secmet import PrepeptideCore, Record
from antismash.common.secmet.errors import SecmetInvalidInputError
from antismash.common.secmet.locations import (
    CompoundLocation,
    FeatureLocation,
    location_from_biopython,
)
from antismash.common.secmet.test.helpers import DummyCDS

DETAILS = {
    "bridges": 2,
    "macrocycle": "26-member",
    "amidated": True,
    "weights": [1050.5, 1032.4],
    "numeric_text": "5",
    "with_equals": "a=b",
    "empty": "",
    "spaced": " Central  ring:\tpyridine ",
    "escapes": "100% \"quoted\" é a%20b%",
    "spaced_list": ["a b", "c", "d  e"],
    "long": "x" * 200,
    "long_list": [1234.5678 + i for i in range(30)],
}


def build_core(**kwargs) -> PrepeptideCore:
    args = {
        "location": FeatureLocation(35, 65, 1),
        "name": "loc_test_class",
        "locus_tag": "loc",
        "protein_location": FeatureLocation(10, 20),
        "peptide_class": "test_class",
        "core": "CORESEQCOR",
        "tool": "test tool",
    }
    args.update(kwargs)
    return PrepeptideCore(**args)


def convert(core: PrepeptideCore) -> SeqFeature:
    features = core.to_biopython()
    assert len(features) == 1
    return features[0]


class TestPrepeptideCore(unittest.TestCase):
    def test_names(self):
        core = build_core()
        assert core.get_name() == "loc_test_class"
        assert core.locus_tag == "loc"

    def test_core(self):
        core = build_core()
        assert core.core == core.translation == "CORESEQCOR"

    def test_invalid(self):
        cases = [
            {"name": ""},
            {"peptide_class": ""},
            {"tool": ""},
            {"core": ""},
            {"locus_tag": ""},
            # the protein location doesn't match the core length
            {"protein_location": FeatureLocation(10, 21)},
        ]
        for kwargs in cases:
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                build_core(**kwargs)

    def test_subclass_normalised(self):
        assert build_core(peptide_subclass="Type-II").peptide_subclass == "Type II"


class TestConversion(unittest.TestCase):
    def test_round_trip(self):
        old = build_core(
            peptide_subclass="test subclass",
            score=20.4,
            monoisotopic_mass=6.7,
            molecular_weight=0.5,
            alternative_weights=[5.2, 6.7, 20.5],
        )
        bio = convert(old)
        assert bio.type == "CDS_motif"
        assert bio.qualifiers["prepeptide"] == ["core"]
        assert bio.qualifiers["locus_tag"] == ["loc"]
        assert bio.qualifiers["domain_id"] == ["loc_test_class"]
        assert bio.qualifiers["translation"] == ["CORESEQCOR"]
        for old_part in ["leader_sequence", "leader_location", "tail_sequence", "tail_location"]:
            assert old_part not in bio.qualifiers

        new = PrepeptideCore.from_biopython(bio)
        assert isinstance(new, PrepeptideCore)
        assert new.location == old.location
        assert new.protein_location == old.protein_location
        for attr in ["get_name", "locus_tag", "peptide_class", "core", "tool", "peptide_subclass",
                     "score", "monoisotopic_mass", "molecular_weight", "alternative_weights"]:
            old_value, new_value = getattr(old, attr), getattr(new, attr)
            if attr == "get_name":
                old_value, new_value = old_value(), new_value()
            assert new_value == old_value, attr

    def test_compound_location(self):
        location = CompoundLocation([FeatureLocation(40, 50, 1), FeatureLocation(130, 150, 1)])
        old = build_core(location=location)
        new = PrepeptideCore.from_biopython(convert(old))
        assert new.location == location

    def test_not_a_core(self):
        for value in ["leader", "tail", ""]:
            bio = convert(build_core())
            bio.qualifiers["prepeptide"] = [value]
            with self.subTest(prepeptide=value), self.assertRaisesRegex(SecmetInvalidInputError,
                                                                        "not a prepeptide core"):
                PrepeptideCore.from_biopython(bio)

    def test_missing_qualifier(self):
        for qualifier in ["domain_id", "peptide", "aSTool", "molecular_weight"]:
            bio = convert(build_core())
            bio.qualifiers.pop(qualifier)
            with self.subTest(qualifier=qualifier), self.assertRaisesRegex(SecmetInvalidInputError,
                                                                           qualifier):
                PrepeptideCore.from_biopython(bio)


class TestDetails(unittest.TestCase):
    def test_none(self):
        core = build_core()
        assert core.details == {}
        bio = convert(core)
        assert "ripp_detail" not in bio.qualifiers
        assert PrepeptideCore.from_biopython(bio).details == {}

    def test_invalid(self):
        for key in ["", "a=b", " a", "a b", "a\tb"]:
            with self.subTest(key=key), self.assertRaises(ValueError):
                build_core(details={key: 1})
        for value in [None, {"a": 1}, [[1]], [None], (1, 2)]:
            with self.subTest(value=value), self.assertRaises(TypeError):
                build_core(details={"key": value})

    def test_qualifiers(self):
        bio = convert(build_core(details={"bridges": 3, "weights": [1.5, 2.5]}))
        assert bio.qualifiers["ripp_detail"] == ["bridges=3", "weights=[1.5,2.5]"]

    def test_genbank_round_trip(self):
        bio = SeqRecord(Seq("A" * 100), id="test", annotations={"molecule_type": "DNA"})
        bio.features.append(convert(build_core(details=DETAILS)))
        handle = StringIO()
        SeqIO.write([bio], handle, "genbank")
        # long values are wrapped by the writer, which must not change the values
        first_line = next(line for line in handle.getvalue().splitlines() if "long_list=" in line)
        assert "1263.5678" not in first_line
        handle.seek(0)
        parsed = SeqIO.read(handle, "genbank").features[0]
        # as when parsing a record, the location has to be converted first
        parsed.location = location_from_biopython(parsed.location)
        details = PrepeptideCore.from_biopython(parsed).details
        assert details == DETAILS
        assert list(details) == list(DETAILS)
        for key, value in details.items():
            assert type(value) is type(DETAILS[key]), key

    def test_malformed(self):
        bio = convert(build_core())
        bio.qualifiers["ripp_detail"] = ["no separator"]
        with self.assertRaisesRegex(ValueError, "invalid ripp_detail"):
            PrepeptideCore.from_biopython(bio)


class TestRecordInput(unittest.TestCase):
    def setUp(self):
        self.record = Record(Seq("A" * 200))
        self.record.add_cds_feature(DummyCDS(start=5, end=95, locus_tag="loc"))

    def test_core_added(self):
        self.record.add_biopython_feature(convert(build_core()))
        motifs = self.record.get_cds_motifs()
        assert len(motifs) == 1
        assert isinstance(motifs[0], PrepeptideCore)
        assert motifs[0].get_name() == "loc_test_class"

    def test_legacy_discarded(self):
        # older versions of antiSMASH wrote leaders and tails as separate motifs,
        # and named cores by locus tag only
        legacy_core = convert(build_core())
        legacy_core.qualifiers.pop("domain_id")
        legacy_core.qualifiers["leader_sequence"] = ["LEADER"]
        legacy_parts = []
        for part in ["leader", "tail"]:
            feature = convert(build_core())
            feature.qualifiers = {"prepeptide": [part], "locus_tag": ["loc"]}
            legacy_parts.append(feature)
        for feature in [legacy_core, *legacy_parts]:
            with self.subTest(feature=feature.qualifiers):
                self.record.add_biopython_feature(feature)
                assert self.record.get_cds_motifs() == ()
