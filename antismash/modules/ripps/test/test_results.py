# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring,unbalanced-tuple-unpacking

import json
import unittest
from unittest.mock import patch

import pytest
from Bio.Seq import Seq

from antismash.common import all_orfs
from antismash.common.errors import AntismashInputError
from antismash.common.secmet import CDSFeature, Record
from antismash.common.secmet.locations import FeatureLocation
from antismash.common.secmet.test.helpers import DummyProtocluster
from antismash.modules.ripps.chemistry import calculate_base_masses
from antismash.modules.ripps.cleavage import Segment, SegmentKind
from antismash.modules.ripps.results import Core, Precursor, RiPPResults
from antismash.modules.ripps.scoring import ContextScoreComponent, Score
from antismash.modules.ripps.types import (
    ALL_RIPPS,
    CandidateConstraints,
    Product,
    RegexRequirement,
    RiPPType,
    Scoring,
)

LEADER, CORE, TAIL, SPACER = SegmentKind.LEADER, SegmentKind.CORE, SegmentKind.TAIL, SegmentKind.SPACER

CODONS = {
    "M": "ATG", "A": "GCT", "C": "TGT", "S": "TCT", "W": "TGG",
    "G": "GGT", "K": "AAG", "T": "ACT", "Y": "TAT", "D": "GAT",
}

# leader 0-6, core 6-14, tail 14-18
SINGLE = "MAAAAA" + "CWCWCWCW" + "SSSS"
# leader 0-4, core 4-8, spacer 8-10, core 10-15, spacer 15-17, core 17-21, tail 21-23
MULTI = "MAAA" + "CCCC" + "GG" + "WWCWW" + "GG" + "YCYY" + "TT"

FORWARD_START = 100
REVERSE_START = 600
ORF_START = 1200


def make_type(name: str, product: str) -> RiPPType:
    return RiPPType(
        name=name,
        description=f"test type {name}",
        constraints=CandidateConstraints(min_length=5, max_length=50,
                                         anchor_domains=frozenset({"Anchor_domain"})),
        scoring=Scoring(
            requirements=(RegexRequirement("ww", "WW", score=10.),),
            threshold=5.,
        ),
        products=frozenset({product}),
    )


TYPE_A = make_type("type-a", "product-a")
TYPE_B = make_type("type-b", "product-b")


@pytest.fixture(autouse=True)
def registered_types():
    with patch.dict(ALL_RIPPS, {TYPE_A.name: TYPE_A, TYPE_B.name: TYPE_B}):
        yield


def encode(peptide: str) -> str:
    return "".join(CODONS[aa] for aa in peptide) + "TAA"


def build_record(*, protoclusters=((0, 3000),), new_orf_peptide: str | None = None) -> Record:
    """ A record with a forward strand gene 'fwd' (SINGLE) and a reverse strand
        gene 'rev' (MULTI), plus optionally an unannotated ORF.
    """
    seq = ["A"] * 3000

    def place(start: int, dna: str) -> FeatureLocation:
        seq[start:start + len(dna)] = list(dna)
        return FeatureLocation(start, start + len(dna))

    fwd = place(FORWARD_START, encode(SINGLE))
    rev = place(REVERSE_START, str(Seq(encode(MULTI)).reverse_complement()))
    if new_orf_peptide:
        place(ORF_START, encode(new_orf_peptide))

    record = Record(Seq("".join(seq)))
    record.id = "test_record"
    record.add_cds_feature(CDSFeature(FeatureLocation(fwd.start, fwd.end, 1),
                                      translation=SINGLE, locus_tag="fwd"))
    record.add_cds_feature(CDSFeature(FeatureLocation(rev.start, rev.end, -1),
                                      translation=MULTI, locus_tag="rev"))
    for start, end in protoclusters:
        record.add_protocluster(DummyProtocluster(core_start=start, core_end=end,
                                                  neighbourhood_range=0))
    return record


def make_new_orf(record: Record, peptide: str) -> CDSFeature:
    location = FeatureLocation(ORF_START, ORF_START + len(encode(peptide)), 1)
    orf = all_orfs.create_feature_from_location(record, location)
    assert orf.translation == peptide
    assert orf.get_name() not in record.get_cds_name_mapping()
    return orf


def make_precursor(cds: CDSFeature, ripp_type: RiPPType, record: Record,
                   segments: list[tuple[SegmentKind, int, int]],
                   *, rejected: tuple[int, ...] = (), new_orf: bool = False,
                   protoclusters=None) -> Precursor:
    """ Builds a precursor with a product for every core segment, except the
        core segments at the given (core-only) indices in rejected.
    """
    built = tuple(Segment(kind, start, end) for kind, start, end in segments)
    cores = []
    for i, segment in enumerate(s for s in built if s.kind == CORE):
        if i in rejected:
            continue
        sequence = cds.translation[segment.start:segment.end]
        product = Product(
            calculate_base_masses(sequence, alternative_deltas=(-18.02, -36.04)),
            details={"cysteines": sequence.count("C"), "rings": [1, 2], "note": "a b%c"},
            subclass=f"class {len(sequence)}",
        )
        cores.append(Core(segment, sequence, product))
    if protoclusters is None:
        protoclusters = tuple(record.get_protoclusters())
    score = Score({"ww": 10., "cc": 2.5}, {ContextScoreComponent.NEAR: 3.}, 10.)
    return Precursor(cds, ripp_type, protoclusters, built, tuple(cores), score, new_orf=new_orf)


def single_core(record: Record, ripp_type: RiPPType = TYPE_A, **kwargs) -> Precursor:
    return make_precursor(record.get_cds_by_name("fwd"), ripp_type, record,
                          [(LEADER, 0, 6), (CORE, 6, 14), (TAIL, 14, 18)], **kwargs)


def multi_core(record: Record, ripp_type: RiPPType = TYPE_A, **kwargs) -> Precursor:
    return make_precursor(record.get_cds_by_name("rev"), ripp_type, record,
                          [(LEADER, 0, 4), (CORE, 4, 8), (SPACER, 8, 10), (CORE, 10, 15),
                           (SPACER, 15, 17), (CORE, 17, 21), (TAIL, 21, 23)], **kwargs)


def round_trip(results: RiPPResults, record: Record) -> RiPPResults | None:
    """ Converts to JSON text and back, as when reusing results from file """
    return RiPPResults.from_json(json.loads(json.dumps(results.to_json())), record)


def prepeptides_by_core(record: Record) -> dict[str, object]:
    return {motif.core: motif for motif in record.get_cds_motifs()}


class TestJSON(unittest.TestCase):
    def test_empty(self):
        record = build_record()
        reloaded = round_trip(RiPPResults(record.id, []), record)
        assert isinstance(reloaded, RiPPResults)
        assert reloaded.record_id == record.id
        assert reloaded.precursors == []

    def test_precursors_identical(self):
        record = build_record()
        precursors = [
            single_core(record),
            multi_core(record),
            # a tie on the same gene keeps both types
            multi_core(record, TYPE_B),
            # no segments found
            make_precursor(record.get_cds_by_name("fwd"), TYPE_B, record, []),
            # a rejected core segment
            multi_core(record, TYPE_B, rejected=(1,)),
        ]
        reloaded = round_trip(RiPPResults(record.id, precursors), record)
        assert reloaded.precursors == precursors

    def test_references_resolved_against_record(self):
        record = build_record(protoclusters=[(0, 1000), (500, 3000)])
        first, second = record.get_protoclusters()
        precursor = multi_core(record, protoclusters=(first, second))
        reloaded = round_trip(RiPPResults(record.id, [precursor]), record).precursors[0]
        assert reloaded.cds is record.get_cds_by_name("rev")
        assert reloaded.ripp_type is TYPE_A
        assert reloaded.protoclusters[0] is first
        assert reloaded.protoclusters[1] is second

    def test_only_overlapping_protoclusters(self):
        record = build_record(protoclusters=[(0, 1000), (500, 3000)])
        second = record.get_protoclusters()[1]
        precursor = multi_core(record, protoclusters=(second,))
        reloaded = round_trip(RiPPResults(record.id, [precursor]), record).precursors[0]
        assert reloaded.protoclusters == (second,)

    def test_new_orf(self):
        peptide = "MKKKWWCCSS"
        record = build_record(new_orf_peptide=peptide)
        orf = make_new_orf(record, peptide)
        precursor = make_precursor(orf, TYPE_A, record, [(LEADER, 0, 4), (CORE, 4, 10)],
                                   new_orf=True)

        # the ORF isn't in the record when reloading, so must be rebuilt
        reloaded = round_trip(RiPPResults(record.id, [precursor]), build_record(
            new_orf_peptide=peptide)).precursors[0]
        assert reloaded.new_orf
        assert reloaded.cds.get_name() == orf.get_name()
        assert reloaded.cds.location == orf.location
        assert reloaded.cds.translation == orf.translation
        assert reloaded.segments == precursor.segments
        assert reloaded.cores == precursor.cores
        assert reloaded.score == precursor.score

    def test_shared_new_orf_rebuilt_once(self):
        peptide = "MKKKWWCCSS"
        record = build_record(new_orf_peptide=peptide)
        orf = make_new_orf(record, peptide)
        precursors = [make_precursor(orf, ripp_type, record, [(LEADER, 0, 4), (CORE, 4, 10)],
                                     new_orf=True)
                      for ripp_type in [TYPE_A, TYPE_B]]
        first, second = round_trip(RiPPResults(record.id, precursors), record).precursors
        assert first.cds is second.cds

    def test_record_mismatch(self):
        record = build_record()
        data = json.loads(json.dumps(RiPPResults(record.id, [single_core(record)]).to_json()))
        record.id = "other_record"
        assert RiPPResults.from_json(data, record) is None

    def test_schema_mismatch(self):
        record = build_record()
        data = json.loads(json.dumps(RiPPResults(record.id, [single_core(record)]).to_json()))
        data["schema_version"] = RiPPResults.schema_version - 1
        assert RiPPResults.from_json(data, record) is None

    def test_unknown_ripp_type(self):
        record = build_record()
        results = RiPPResults(record.id, [single_core(record), multi_core(record, TYPE_B)])
        data = json.loads(json.dumps(results.to_json()))
        # e.g. a type was removed or renamed since the results were generated
        del ALL_RIPPS[TYPE_B.name]
        with self.assertRaisesRegex(AntismashInputError, "unknown RiPP type"):
            RiPPResults.from_json(data, record)


class TestAddToRecord:
    def check_location_matches(self, record: Record, prepeptide) -> None:
        translation = str(record.get_aa_translation_from_location(prepeptide.location))
        assert translation.rstrip("*") == prepeptide.leader + prepeptide.core + prepeptide.tail

    def test_single_core(self):
        record = build_record()
        precursor = single_core(record)
        RiPPResults(record.id, [precursor]).add_to_record(record)

        prepeptides = record.get_cds_motifs()
        assert len(prepeptides) == 1
        prepeptide = prepeptides[0]
        product = precursor.cores[0].product
        assert prepeptide.tool == "ripps"
        assert prepeptide.peptide_class == TYPE_A.name
        assert prepeptide.peptide_subclass == product.subclass
        assert prepeptide.core == "CWCWCWCW"
        assert prepeptide.monoisotopic_mass == product.masses.monoisotopic
        assert prepeptide.molecular_weight == product.masses.average
        assert prepeptide.alternative_weights == list(product.masses.alternatives)
        assert prepeptide.details == product.details
        self.check_location_matches(record, prepeptide)

    def test_multiple_cores(self):
        record = build_record()
        precursor = multi_core(record)
        RiPPResults(record.id, [precursor]).add_to_record(record)

        prepeptides = prepeptides_by_core(record)
        assert set(prepeptides) == {"CCCC", "WWCWW", "YCYY"}
        # each with the properties of its own core
        for core in precursor.cores:
            prepeptide = prepeptides[core.sequence]
            assert prepeptide.monoisotopic_mass == core.product.masses.monoisotopic
            assert prepeptide.peptide_subclass == core.product.subclass
            assert prepeptide.details == core.product.details
        # on the reverse strand, locations still cover exactly those sequences
        for prepeptide in prepeptides.values():
            self.check_location_matches(record, prepeptide)
        assert len({p.get_name() for p in prepeptides.values()}) == 3

    def test_rejected_core_not_added(self):
        record = build_record()
        RiPPResults(record.id, [multi_core(record, rejected=(1,))]).add_to_record(record)
        assert set(prepeptides_by_core(record)) == {"CCCC", "YCYY"}

    def test_no_segments_adds_nothing(self):
        record = build_record()
        precursor = make_precursor(record.get_cds_by_name("fwd"), TYPE_A, record, [])
        RiPPResults(record.id, [precursor]).add_to_record(record)
        assert record.get_cds_motifs() == ()

    def test_same_gene_multiple_types(self):
        record = build_record()
        precursors = [single_core(record, TYPE_A), single_core(record, TYPE_B)]
        RiPPResults(record.id, precursors).add_to_record(record)
        prepeptides = record.get_cds_motifs()
        assert sorted(p.peptide_class for p in prepeptides) == [TYPE_A.name, TYPE_B.name]
        assert len({p.get_name() for p in prepeptides}) == 2

    def test_new_orf_added(self):
        peptide = "MKKKWWCCSS"
        record = build_record(new_orf_peptide=peptide)
        orf = make_new_orf(record, peptide)
        precursors = [make_precursor(orf, ripp_type, record, [(LEADER, 0, 4), (CORE, 4, 10)],
                                     new_orf=True)
                      for ripp_type in [TYPE_A, TYPE_B]]
        RiPPResults(record.id, precursors).add_to_record(record)

        # only once, even if multiple types predicted it
        added = [cds for cds in record.get_cds_features() if cds.get_name() == orf.get_name()]
        assert len(added) == 1
        assert added[0].location == orf.location
        assert {p.core for p in record.get_cds_motifs()} == {"WWCCSS"}

    def test_regenerated_results(self):
        peptide = "MKKKWWCCSS"
        record = build_record(new_orf_peptide=peptide)
        orf = make_new_orf(record, peptide)
        precursors = [
            single_core(record),
            multi_core(record),
            make_precursor(orf, TYPE_A, record, [(LEADER, 0, 4), (CORE, 4, 10)], new_orf=True),
        ]
        expected = build_record(new_orf_peptide=peptide)
        RiPPResults(record.id, precursors).add_to_record(expected)

        fresh = build_record(new_orf_peptide=peptide)
        round_trip(RiPPResults(record.id, precursors), fresh).add_to_record(fresh)

        def describe(rec):
            return sorted((p.get_name(), str(p.location), p.leader, p.core, p.tail)
                          for p in rec.get_cds_motifs())
        assert describe(fresh) == describe(expected)
        assert fresh.get_cds_by_name(orf.get_name())

    def test_survives_genbank_conversion(self):
        record = build_record()
        precursors = [single_core(record), multi_core(record)]
        RiPPResults(record.id, precursors).add_to_record(record)

        rebuilt = Record.from_biopython(record.to_biopython(), taxon="bacteria")

        def describe(rec):
            return sorted((p.peptide_class, p.leader, p.core, p.tail, sorted(p.details.items()))
                          for p in rec.get_cds_motifs())
        assert describe(rebuilt) == describe(record)
