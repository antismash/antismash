# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

from io import StringIO
import unittest

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import SeqFeature
from Bio.SeqRecord import SeqRecord

from antismash.common.secmet.errors import SecmetInvalidInputError
from antismash.common.secmet.locations import FeatureLocation
from antismash.common.secmet.qualifiers import RiPPAnnotation, RiPPAnnotations


class TestAnnotation(unittest.TestCase):
    def test_invalid_class(self):
        for ripp_class in ["", "a:b", "a b", "a\tb"]:
            with self.subTest(ripp_class=ripp_class), self.assertRaises(ValueError):
                RiPPAnnotation(ripp_class, 1.)

    def test_empty_spacer(self):
        with self.assertRaisesRegex(ValueError, "spacers cannot be empty"):
            RiPPAnnotation("lanthipeptide", 1., spacers=("A", ""))


class TestFromCores(unittest.TestCase):
    TRANSLATION = "LLLLCCCSSCCCTT"

    def build(self, cores):
        return RiPPAnnotation.from_cores("lanthipeptide", 21., self.TRANSLATION, cores)

    def test_single_core(self):
        annotation = self.build([(4, 7)])
        assert annotation.ripp_class == "lanthipeptide"
        assert annotation.score == 21.
        assert annotation.leader == "LLLL"
        assert annotation.spacers == ()
        assert annotation.tail == "SSCCCTT"

    def test_multiple_cores(self):
        # order of the cores doesn't matter
        annotation = self.build([(9, 12), (4, 7)])
        assert annotation.leader == "LLLL"
        assert annotation.spacers == ("SS",)
        assert annotation.tail == "TT"

    def test_adjacent_cores_have_no_spacer(self):
        annotation = self.build([(4, 7), (7, 9)])
        assert annotation.spacers == ()
        assert annotation.tail == "CCCTT"

    def test_core_at_ends(self):
        annotation = self.build([(0, len(self.TRANSLATION))])
        assert annotation.leader == ""
        assert annotation.spacers == ()
        assert annotation.tail == ""

    def test_no_cores(self):
        assert self.build([]) == RiPPAnnotation("lanthipeptide", 21.)

    def test_invalid_cores(self):
        cases = [
            [(-1, 4)],  # before the start
            [(10, 15)],  # past the end
            [(4, 4)],  # empty
            [(4, 8), (7, 9)],  # overlapping
        ]
        for cores in cases:
            with self.subTest(cores=cores), self.assertRaises(ValueError):
                self.build(cores)


class TestQualifier(unittest.TestCase):
    FULL = RiPPAnnotation("alpha", 21., leader="LLLL", spacers=("SS", "GG"), tail="TT")
    CORE_ONLY = RiPPAnnotation("beta", 1.5)

    def test_empty(self):
        qualifier = RiPPAnnotations()
        assert not qualifier
        assert qualifier.to_qualifiers() == {}
        assert not RiPPAnnotations.from_qualifiers({})

    def test_single(self):
        qualifiers = RiPPAnnotations([self.FULL]).to_qualifiers()
        assert qualifiers == {
            "ripp_class": ["alpha"],
            "ripp_score": ["21.00"],
            "ripp_leader": ["LLLL"],
            "ripp_spacer": ["SS", "GG"],
            "ripp_tail": ["TT"],
        }

    def test_empty_parts_omitted(self):
        qualifiers = RiPPAnnotations([self.CORE_ONLY]).to_qualifiers()
        assert qualifiers == {"ripp_class": ["beta"], "ripp_score": ["1.50"]}

    def test_multiple_prefixed(self):
        qualifiers = RiPPAnnotations([self.FULL, self.CORE_ONLY]).to_qualifiers()
        assert qualifiers == {
            "ripp_class": ["alpha", "beta"],
            "ripp_score": ["alpha: 21.00", "beta: 1.50"],
            "ripp_leader": ["alpha: LLLL"],
            "ripp_spacer": ["alpha: SS", "alpha: GG"],
            "ripp_tail": ["alpha: TT"],
        }

    def test_duplicate_class(self):
        qualifier = RiPPAnnotations([self.FULL])
        with self.assertRaisesRegex(ValueError, "already annotated"):
            qualifier.add(RiPPAnnotation("alpha", 5.))

    def test_round_trip(self):
        for annotations in [[self.FULL], [self.CORE_ONLY], [self.FULL, self.CORE_ONLY]]:
            with self.subTest(annotations=annotations):
                qualifiers = RiPPAnnotations(annotations).to_qualifiers()
                qualifiers["unrelated"] = ["kept"]
                assert list(RiPPAnnotations.from_qualifiers(qualifiers)) == annotations
                # only the RiPP qualifiers are consumed
                assert qualifiers == {"unrelated": ["kept"]}

    def test_genbank_round_trip(self):
        # long values are wrapped by the writer, which must not change the values
        long_leader = "L" * 200
        annotations = [
            RiPPAnnotation("alpha", 21., leader=long_leader, tail="TT"),
            RiPPAnnotation("beta", 1.5, leader=long_leader),
        ]
        feature = SeqFeature(FeatureLocation(0, 99, 1), type="CDS",
                             qualifiers=RiPPAnnotations(annotations).to_qualifiers())
        bio = SeqRecord(Seq("A" * 100), id="test", annotations={"molecule_type": "DNA"},
                        features=[feature])
        handle = StringIO()
        SeqIO.write([bio], handle, "genbank")
        handle.seek(0)
        parsed = SeqIO.read(handle, "genbank").features[0]
        qualifiers = {key: list(values) for key, values in parsed.qualifiers.items()}
        assert list(RiPPAnnotations.from_qualifiers(qualifiers)) == annotations

    def test_invalid_qualifiers(self):
        cases = [
            {"ripp_score": ["1.0"]},  # no class
            {"ripp_class": ["alpha"]},  # no score
            {"ripp_class": ["alpha", "alpha"], "ripp_score": ["alpha: 1.0"]},  # duplicate class
            {"ripp_class": ["alpha"], "ripp_score": ["1.0", "2.0"]},  # multiple scores
            {"ripp_class": ["alpha"], "ripp_score": ["1.0"], "ripp_leader": ["A", "B"]},
            # multiple classes without prefixes
            {"ripp_class": ["alpha", "beta"], "ripp_score": ["1.0", "2.0"]},
            # prefix of an unknown class
            {"ripp_class": ["alpha", "beta"], "ripp_score": ["alpha: 1.0", "gamma: 2.0"]},
        ]
        for qualifiers in cases:
            with self.subTest(qualifiers=qualifiers), self.assertRaises(SecmetInvalidInputError):
                RiPPAnnotations.from_qualifiers(qualifiers)
