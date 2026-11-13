# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring,unbalanced-tuple-unpacking

from io import StringIO
import json
import unittest

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

from antismash.common.secmet import Prepeptide
from antismash.common.secmet.locations import CompoundLocation, FeatureLocation

DETAILS = {
    "bridges": 2,
    "macrocycle": "26-member",
    "amidated": True,
    "weights": [1050.5, 1032.4],
    "numeric_text": "5",
    "with_equals": "a=b",
    "empty": "",
    "spaced": " Central  ring:\tpyridine ",
    "escapes": "100% \"quoted\" \u00e9 a%20b%",
    "spaced_list": ["a b", "c", "d  e"],
    "long": "x" * 200,
    "long_list": [1234.5678 + i for i in range(30)],
}


def build_prepeptide(**kwargs):
    args = {
        "location": FeatureLocation(5, 95),
        "peptide_class": "test_class",
        "core": "coreseq...",
        "locus_tag": "loc",
        "tool": "test tool",
        "leader": "leaderseq.",
        "tail": "tailseq...",
    }
    args.update(kwargs)
    return Prepeptide(**args)


class TestDetails(unittest.TestCase):
    def test_none(self):
        prepeptide = build_prepeptide()
        assert prepeptide.details == {}
        for feature in prepeptide.to_biopython():
            assert "ripp_detail" not in feature.qualifiers
        assert Prepeptide.from_biopython(prepeptide.to_biopython()[1]).details == {}

    def test_invalid(self):
        for key in ["", "a=b", " a", "a b", "a\tb"]:
            with self.assertRaises(ValueError):
                build_prepeptide(details={key: 1})
        for value in [None, {"a": 1}, [[1]], [None], (1, 2)]:
            with self.assertRaises(TypeError):
                build_prepeptide(details={"key": value})

    def test_only_on_core(self):
        leader, core, tail = build_prepeptide(details={"bridges": 3, "weights": [1.5, 2.5]}).to_biopython()
        assert "ripp_detail" not in leader.qualifiers
        assert "ripp_detail" not in tail.qualifiers
        assert core.qualifiers["ripp_detail"] == ["bridges=3", "weights=[1.5,2.5]"]

    def test_json_conversion(self):
        data = json.loads(json.dumps(build_prepeptide(details=DETAILS).to_json()))
        assert Prepeptide.from_json(data).details == DETAILS

    def test_genbank_round_trip(self):
        prepeptide = build_prepeptide(details=DETAILS)
        bio = SeqRecord(Seq("A" * 100), id="test", annotations={"molecule_type": "DNA"})
        bio.features.extend(prepeptide.to_biopython())
        handle = StringIO()
        SeqIO.write([bio], handle, "genbank")
        # long values are wrapped by the writer, which must not change the values
        first_line = next(line for line in handle.getvalue().splitlines() if "long_list=" in line)
        assert "1263.5678" not in first_line
        handle.seek(0)
        parsed = SeqIO.read(handle, "genbank")
        core = next(feature for feature in parsed.features if feature.qualifiers.get("prepeptide") == ["core"])
        details = Prepeptide.from_biopython(core).details
        assert details == DETAILS
        assert list(details) == list(DETAILS)
        for key, value in details.items():
            assert type(value) is type(DETAILS[key]), key  # pylint: disable=unidiomatic-typecheck

    def test_malformed(self):
        _, core, _ = build_prepeptide().to_biopython()
        core.qualifiers["ripp_detail"] = ["no separator"]
        with self.assertRaisesRegex(ValueError, "invalid ripp_detail"):
            Prepeptide.from_biopython(core)


class TestConversion(unittest.TestCase):
    def test_basic_conversion(self):
        old = Prepeptide(
            FeatureLocation(5, 95),
            peptide_class="test_class",
            core="coreseq...",
            locus_tag="loc",
            tool="test tool",
            peptide_subclass="test_subclass",
            score=20.4,
            monoisotopic_mass=6.7,
            molecular_weight=0.5,
            alternative_weights=[5.2, 6.7, 20.5],
            leader="leaderseq.",
            tail="tailseq..."
        )
        leader, core, tail = old.to_biopython()

        assert leader.location.start == 5
        assert leader.location.end == 35
        assert leader.qualifiers["prepeptide"] == ["leader"]

        assert core.location.start == 35
        assert core.location.end == 65
        assert core.qualifiers["prepeptide"] == ["core"]

        assert tail.location.start == 65
        assert tail.location.end == 95
        assert tail.qualifiers["prepeptide"] == ["tail"]

        with self.assertRaisesRegex(ValueError, "can only be reconstructed from core feature"):
            Prepeptide.from_biopython(leader)
        with self.assertRaisesRegex(ValueError, "can only be reconstructed from core feature"):
            Prepeptide.from_biopython(tail)

        new = Prepeptide.from_biopython(core)
        assert isinstance(new, Prepeptide)
        assert str(new.location) == str(old.location)
        assert new.peptide_class == old.peptide_class
        assert new.core == old.core
        assert new.locus_tag == old.locus_tag
        assert new.peptide_subclass == old.peptide_subclass
        assert new.score == old.score
        assert new.monoisotopic_mass == old.monoisotopic_mass
        assert new.molecular_weight == old.molecular_weight
        assert new.alternative_weights == old.alternative_weights
        assert new.leader == old.leader
        assert new.tail == old.tail

    def test_compound_location(self):
        old = Prepeptide(
            CompoundLocation([FeatureLocation(10, 50, 1),
                              FeatureLocation(130, 180, 1)],
                             operator="join"),
            peptide_class="test_class",
            core="coreseq...",
            locus_tag="loc",
            tool="test tool",
            leader="10chleader",
            tail="10chartail"
        )

        leader, core, tail = old.to_biopython()
        assert leader.location.start == 10
        assert leader.location.end == 40
        assert isinstance(core.location, CompoundLocation)
        assert core.location.start == 40
        assert core.location.end == 150
        assert tail.location.start == 150
        assert tail.location.end == 180

        new = Prepeptide.from_biopython(core)
        assert str(new.location) == str(old.location)
