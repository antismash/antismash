# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import unittest
from dataclasses import dataclass

from antismash.modules.ripps.analysis import find_precursors
from antismash.modules.ripps.cleavage import SegmentKind
from antismash.modules.ripps.types import (
    CandidateConstraints,
    CleavageRule,
    ContextScoring,
    GenomicContext,
    LeaderTail,
    MultiCore,
    Product,
    ProductModel,
    RegexRequirement,
    RiPPType,
    Scoring,
)

from .helpers import ANCHOR_DOMAIN, DEFAULT_PRODUCT, RecordBuilder

WW = RegexRequirement("ww", "WW", score=10.)
CC = RegexRequirement("cc", "CC", score=5.)

ANCHOR_START = 2000


@dataclass(frozen=True)
class NeedsCysteine(ProductModel):
    """ Only accepts cores containing a cysteine """
    def analyse(self, core: str, context: GenomicContext) -> Product | None:
        if "C" not in core:
            return None
        return super().analyse(core, context)


def make_type(name: str = "test-type", product: str = DEFAULT_PRODUCT,
              requirements=(WW,), threshold: float = 5., context: ContextScoring | None = None,
              **kwargs) -> RiPPType:
    return RiPPType(
        name=name,
        description="a test type",
        constraints=CandidateConstraints(min_length=5, max_length=50,
                                         anchor_domains=frozenset({ANCHOR_DOMAIN})),
        scoring=Scoring(
            requirements=tuple(requirements),
            threshold=threshold,
            context=context,
        ),
        products=frozenset({product}),
        **kwargs,
    )


def peptide(motifs: str = "", length: int = 20) -> str:
    """ A peptide of the given length containing the given motifs right after the Met """
    assert 1 + len(motifs) <= length
    return "M" + motifs + "S" * (length - 1 - len(motifs))


def make_builder() -> RecordBuilder:
    builder = RecordBuilder()
    builder.add_anchor(ANCHOR_START)
    return builder


def by_gene(precursors) -> dict[str, list[str]]:
    """ Maps CDS name to a sorted list of the type names predicted for it """
    result: dict[str, list[str]] = {}
    for precursor in precursors:
        result.setdefault(precursor.cds.get_name(), []).append(precursor.ripp_type.name)
    return {name: sorted(types) for name, types in result.items()}


class TestSelection(unittest.TestCase):
    def setUp(self):
        self.builder = make_builder()

    def test_basic_prediction(self):
        prec = self.builder.add_cds(1000, peptide("WW"), "prec")
        record = self.builder.build()
        precursors = find_precursors(record, [make_type()])
        assert len(precursors) == 1
        precursor = precursors[0]
        assert precursor.cds is prec
        assert precursor.ripp_type.name == "test-type"
        assert not precursor.new_orf
        assert precursor.protoclusters == record.get_protoclusters()
        assert precursor.score.evidence == {"ww": 10.}

    def test_no_types(self):
        self.builder.add_cds(1000, peptide("WW"), "prec")
        assert find_precursors(self.builder.build(), []) == []

    def test_no_protocluster_of_product(self):
        self.builder.add_cds(1000, peptide("WW"), "prec")
        record = self.builder.build(products=["other-product"])
        assert find_precursors(record, [make_type()]) == []

    def test_outside_protocluster(self):
        self.builder.add_cds(4000, peptide("WW"), "prec")
        record = self.builder.build(protoclusters=[(0, 3000)])
        assert find_precursors(record, [make_type()]) == []

    def test_no_evidence(self):
        self.builder.add_cds(1000, peptide(), "prec")
        assert find_precursors(self.builder.build(), [make_type()]) == []

    def test_threshold(self):
        for threshold, predicted in [(10., True), (10.1, False)]:
            with self.subTest(threshold=threshold, predicted=predicted):
                builder = make_builder()
                builder.add_cds(1000, peptide("WW"), "prec")
                precursors = find_precursors(builder.build(), [make_type(threshold=threshold)])
                assert bool(precursors) == predicted

    def test_context_alone_insufficient(self):
        # right next to the anchor, so the context scores are high
        self.builder.add_cds(ANCHOR_START - 100, peptide(), "prec")
        scoring = ContextScoring(near_score=50., adjacent_score=50.)
        ripp_type = make_type(context=scoring)
        assert find_precursors(self.builder.build(), [ripp_type]) == []

    def test_context_lifts_over_threshold(self):
        self.builder.add_cds(ANCHOR_START - 100, peptide("CC"), "prec")
        without = make_type(requirements=(CC,), threshold=8.)
        assert find_precursors(self.builder.build(), [without]) == []

        with_context = make_type(requirements=(CC,), threshold=8.,
                                 context=ContextScoring(near_score=2., adjacent_score=2.))
        precursors = find_precursors(self.builder.build(), [with_context])
        assert len(precursors) == 1
        assert precursors[0].score.context

    def test_overlapping_same_product(self):
        self.builder.add_cds(1000, peptide("WW"), "prec")
        record = self.builder.build(protoclusters=[(0, 5000), (500, 4500)])
        precursors = find_precursors(record, [make_type()])
        assert len(precursors) == 1
        first, second = record.get_protoclusters()  # pylint: disable=unbalanced-tuple-unpacking
        assert precursors[0].protoclusters == (first, second)

    def test_other_product_not_listed(self):
        self.builder.add_cds(1000, peptide("WW"), "prec")
        record = self.builder.build(protoclusters=[(0, 5000), (0, 5000), (500, 4500)],
                                    products=[DEFAULT_PRODUCT, "other-product", DEFAULT_PRODUCT])
        precursors = find_precursors(record, [make_type()])
        assert len(precursors) == 1
        # the record orders protoclusters itself, so pick them by product rather than position
        expected = tuple(proto for proto in record.get_protoclusters()
                         if proto.product == DEFAULT_PRODUCT)
        assert len(expected) == 2
        assert precursors[0].protoclusters == expected

    def test_proto_without_gene_not_listed(self):
        self.builder.add_cds(1000, peptide("WW"), "prec")
        record = self.builder.build(protoclusters=[(0, 2500), (2500, 5000)])
        precursors = find_precursors(record, [make_type()])
        assert len(precursors) == 1
        first, _ = record.get_protoclusters()  # pylint: disable=unbalanced-tuple-unpacking
        assert precursors[0].protoclusters == (first,)

    def test_multiple_genes(self):
        self.builder.add_cds(500, peptide("WW"), "first")
        self.builder.add_cds(1000, peptide(), "unrelated")
        self.builder.add_cds(1500, peptide("WW"), "second")
        precursors = find_precursors(self.builder.build(), [make_type()])
        assert by_gene(precursors) == {"first": ["test-type"], "second": ["test-type"]}


class TestVersions(unittest.TestCase):
    """ Different versions of the same gene, i.e. sharing a stop codon, compete """
    def setUp(self):
        self.builder = make_builder()

    @staticmethod
    def add_versions(builder, long_motifs: str, short_motifs: str):
        long_length = 30
        short_length = 20
        start = 1000
        long = builder.add_cds(start, peptide(long_motifs, long_length), "long")
        short = builder.add_cds(start + 3 * (long_length - short_length),
                                peptide(short_motifs, short_length), "short")
        assert long.location.end == short.location.end
        return long, short

    def test_better_version_kept(self):
        for long_wins in [True, False]:
            with self.subTest(long_wins=long_wins):
                builder = make_builder()
                long_motifs, short_motifs = ("WW", "CC") if long_wins else ("CC", "WW")
                long, short = self.add_versions(builder, long_motifs, short_motifs)
                precursors = find_precursors(builder.build(), [make_type(requirements=(WW, CC))])
                assert len(precursors) == 1
                assert precursors[0].cds is (long if long_wins else short)

    def test_tie_goes_to_longer(self):
        long, _ = self.add_versions(self.builder, "WW", "WW")
        precursors = find_precursors(self.builder.build(), [make_type()])
        assert len(precursors) == 1
        assert precursors[0].cds is long

    def test_failing_version_ignored(self):
        _, short = self.add_versions(self.builder, "", "WW")
        precursors = find_precursors(self.builder.build(), [make_type()])
        assert len(precursors) == 1
        assert precursors[0].cds is short

    def test_different_strands_do_not_compete(self):
        forward = self.builder.add_cds(1000, peptide("WW"), "forward", strand=1)
        reverse = self.builder.add_cds(1000, peptide("WWCC"), "reverse", strand=-1)
        precursors = find_precursors(self.builder.build(), [make_type(requirements=(WW, CC))])
        assert {precursor.cds.get_name() for precursor in precursors} == {
            forward.get_name(), reverse.get_name()
        }


class TestCores(unittest.TestCase):
    LEADER_END = RegexRequirement("leader-end", "PR")
    CORE_START = RegexRequirement("core-start", "PR")
    CORE_END = RegexRequirement("core-end", "PE")
    MULTI = MultiCore(start=CORE_START, end=CORE_END, min_length=3, max_length=10)
    LEADER_TAIL = LeaderTail(leader=(CleavageRule(LEADER_END),))

    def setUp(self):
        self.builder = make_builder()

    @staticmethod
    def get_core_segments(precursor):
        return [seg for seg in precursor.segments if seg.kind == SegmentKind.CORE]

    @classmethod
    def check_cores_match_segments(cls, precursor):
        # rejected cores have no Core, but keep their segment,
        # so the cores must be some of the core segments, in order
        translation = precursor.cds.translation
        core_segments = cls.get_core_segments(precursor)
        indices = [core_segments.index(core.segment) for core in precursor.cores]
        assert indices == sorted(set(indices))
        for core in precursor.cores:
            assert core.sequence == translation[core.segment.start:core.segment.end]

    def test_single_core(self):
        self.builder.add_cds(1000, "MWWSSPR" + "CAAAAA", "prec")
        ripp_type = make_type(core=self.LEADER_TAIL, model=NeedsCysteine())
        precursors = find_precursors(self.builder.build(), [ripp_type])
        assert len(precursors) == 1
        precursor = precursors[0]
        assert [seg.kind for seg in precursor.segments] == [SegmentKind.LEADER, SegmentKind.CORE]
        assert [core.sequence for core in precursor.cores] == ["CAAAAA"]
        assert precursor.cores[0].product is not None
        self.check_cores_match_segments(precursor)

    def test_single_core_rejected(self):
        self.builder.add_cds(1000, "MWWSSPR" + "DAAAAA", "prec")
        ripp_type = make_type(core=self.LEADER_TAIL, model=NeedsCysteine())
        assert find_precursors(self.builder.build(), [ripp_type]) == []

    def test_rejected_core_dropped_segment_kept(self):
        self.builder.add_cds(1000, "MWWSS" + "PR" + "CAAAA" + "PR" + "DAAAA" + "PE" + "SS", "prec")
        ripp_type = make_type(core=self.MULTI, model=NeedsCysteine())
        precursors = find_precursors(self.builder.build(), [ripp_type])
        assert len(precursors) == 1
        precursor = precursors[0]
        assert [core.sequence for core in precursor.cores] == ["CAAAA"]
        assert precursor.cores[0].product is not None
        translation = precursor.cds.translation
        core_segments = self.get_core_segments(precursor)
        assert [translation[seg.start:seg.end] for seg in core_segments] == ["CAAAA", "DAAAA"]
        assert precursor.cores[0].segment == core_segments[0]
        self.check_cores_match_segments(precursor)

    def test_all_cores_rejected(self):
        self.builder.add_cds(1000, "MWWSS" + "PR" + "DAAAA" + "PR" + "DAAAA" + "PE" + "SS", "prec")
        ripp_type = make_type(core=self.MULTI, model=NeedsCysteine())
        assert find_precursors(self.builder.build(), [ripp_type]) == []

    def test_no_core_finder(self):
        self.builder.add_cds(1000, peptide("WW"), "prec")
        precursors = find_precursors(self.builder.build(), [make_type(model=NeedsCysteine())])
        assert len(precursors) == 1
        assert precursors[0].segments == ()
        assert precursors[0].cores == ()

    def test_no_cleavage_site_found(self):
        # no leader motif and no fallback, so no cores, but still a precursor
        self.builder.add_cds(1000, peptide("WW"), "prec")
        ripp_type = make_type(core=self.LEADER_TAIL, model=NeedsCysteine())
        precursors = find_precursors(self.builder.build(), [ripp_type])
        assert len(precursors) == 1
        assert precursors[0].cores == ()


class TestConflicts(unittest.TestCase):
    """ Genes predicted by multiple types go to the type(s) with the most specific evidence """
    YY = RegexRequirement("yy", "YY", score=10.)
    GENERIC = RegexRequirement("generic", "GGG", score=20., generic=True)

    def setUp(self):
        self.builder = make_builder()

    def build(self):
        return self.builder.build(protoclusters=[(0, 5000), (0, 5000)],
                                  products=["alpha", "beta"])

    def test_more_specific_wins(self):
        self.builder.add_cds(1000, peptide("WWCC"), "prec")
        types = [make_type("alpha", "alpha", (WW,)), make_type("beta", "beta", (CC,))]
        assert by_gene(find_precursors(self.build(), types)) == {"prec": ["alpha"]}

    def test_generic_evidence_does_not_count(self):
        # alpha has the higher total score, but only from generic evidence
        self.builder.add_cds(1000, peptide("GGGCC"), "prec")
        types = [make_type("alpha", "alpha", (WW, self.GENERIC)),
                 make_type("beta", "beta", (CC,))]
        assert by_gene(find_precursors(self.build(), types)) == {"prec": ["beta"]}

    def test_tie_keeps_both(self):
        self.builder.add_cds(1000, peptide("WWYY"), "prec")
        types = [make_type("alpha", "alpha", (WW,)), make_type("beta", "beta", (self.YY,))]
        precursors = find_precursors(self.build(), types)
        assert by_gene(precursors) == {"prec": ["alpha", "beta"]}

    def test_only_generic_keeps_both(self):
        self.builder.add_cds(1000, peptide("GGG"), "prec")
        types = [make_type("alpha", "alpha", (WW, self.GENERIC)),
                 make_type("beta", "beta", (CC, self.GENERIC))]
        precursors = find_precursors(self.build(), types)
        assert by_gene(precursors) == {"prec": ["alpha", "beta"]}

    def test_different_genes_do_not_compete(self):
        self.builder.add_cds(500, peptide("WWCC"), "first")
        self.builder.add_cds(1500, peptide("CC"), "second")
        types = [make_type("alpha", "alpha", (WW,)), make_type("beta", "beta", (CC,))]
        assert by_gene(find_precursors(self.build(), types)) == {
            "first": ["alpha"],
            "second": ["beta"],
        }

    def test_separate_protoclusters(self):
        self.builder.add_cds(500, peptide("WWCC"), "first")
        self.builder.add_cds(3500, peptide("WWCC"), "second")
        self.builder.add_anchor(4000, name="second_anchor")
        record = self.builder.build(protoclusters=[(0, 2500), (2500, 5000)],
                                    products=["alpha", "beta"])
        types = [make_type("alpha", "alpha", (WW,)), make_type("beta", "beta", (CC,))]
        assert by_gene(find_precursors(record, types)) == {
            "first": ["alpha"],
            "second": ["beta"],
        }
