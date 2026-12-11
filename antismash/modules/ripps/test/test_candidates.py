# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

from unittest.mock import patch

import pytest

from antismash.common import all_orfs
from antismash.common.secmet import CDSFeature
from antismash.common.secmet.locations import CompoundLocation, FeatureLocation
from antismash.modules.ripps.candidates import Candidate, StopCodonPosition, gather_candidates
from antismash.modules.ripps.types import (
    AnchorInfo,
    CandidateConstraints,
    DomainDistance,
)

from .helpers import ANCHOR_DOMAIN, RecordBuilder, make_cds

PEPTIDE = "M" + "KLLEEL" * 3 + "GG" + "CAACTTCAAC"  # 31 aa, 96 bp with the stop codon

ANCHOR_END = 303  # the end of an anchor placed at 0


def constraints(**kwargs) -> CandidateConstraints:
    args = {
        "min_length": 20,
        "max_length": 50,
        "anchor_domains": frozenset({ANCHOR_DOMAIN}),
        "max_distance_to_anchor": 1000,
    }
    args.update(kwargs)
    return CandidateConstraints(**args)


def gather(record, protoclusters=None, **kwargs) -> list[Candidate]:
    if protoclusters is None:
        protoclusters = record.get_protoclusters()
    return gather_candidates(record, protoclusters, constraints(**kwargs))


def by_name(candidates: list[Candidate]) -> dict[str, Candidate]:
    result = {candidate.cds.get_name(): candidate for candidate in candidates}
    assert len(result) == len(candidates), "candidate names not unique"
    return result


@pytest.fixture(name="find_orfs", autouse=True)
def fixture_find_orfs():
    with patch.object(all_orfs, "find_all_orfs", autospec=True, return_value=[]) as find_orfs:
        yield find_orfs


@pytest.fixture(name="trim_orfs", autouse=True)
def fixture_trim_orfs():
    # A found ORF is its own sole variant unless the test supplies trimmed variants.
    with patch.object(all_orfs, "get_all_trimmed_orfs", autospec=True,
                      side_effect=lambda orf, _record, **_kwargs: [orf]) as trim_orfs:
        yield trim_orfs


@pytest.fixture(name="builder")
def fixture_builder():
    builder = RecordBuilder()
    builder.add_anchor(0)
    return builder


class TestAnnotated:
    def test_found(self, builder):
        near = builder.add_cds(400, PEPTIDE, "near")
        record = builder.build()
        candidates = gather(record)
        assert [candidate.cds for candidate in candidates] == [near]
        candidate = candidates[0]
        assert not candidate.new_orf
        assert candidate.record is record
        assert candidate.protoclusters == record.get_protoclusters()
        assert candidate.anchor.feature.get_name() == "anchor"
        assert candidate.anchor.distance == 400 - ANCHOR_END

    @pytest.mark.parametrize("length, found", [(19, False), (20, True), (50, True), (51, False)])
    def test_length_limits(self, builder, length, found):
        builder.add_cds(400, "M" + "K" * (length - 1), "prec")
        names = [candidate.cds.get_name() for candidate in gather(builder.build())]
        assert names == (["prec"] if found else [])

    @pytest.mark.parametrize("distance, found", [(1000, True), (1001, False)])
    def test_distance_limit(self, builder, distance, found):
        builder.add_cds(ANCHOR_END + distance, PEPTIDE, "prec")
        names = [candidate.cds.get_name() for candidate in gather(builder.build())]
        assert names == (["prec"] if found else [])

    def test_distance_limit_upstream(self):
        builder = RecordBuilder()
        prec = builder.add_cds(400, PEPTIDE, "prec")
        builder.add_anchor(prec.location.end + 500)
        candidates = gather(builder.build())
        assert [candidate.cds for candidate in candidates] == [prec]
        assert candidates[0].anchor.distance == 500
        assert not gather(builder.build(), max_distance_to_anchor=499)

    def test_closest_anchor(self, builder):
        second = builder.add_anchor(2000, name="second")
        prec = builder.add_cds(1500, PEPTIDE, "prec")
        candidate = gather(builder.build())[0]
        assert candidate.anchor
        assert candidate.anchor.feature is second
        assert candidate.anchor.distance == 2000 - prec.location.end

    def test_any_anchor_domain(self):
        builder = RecordBuilder()
        builder.add_anchor(0, domain="other_anchor")
        builder.add_cds(400, PEPTIDE, "prec")
        record = builder.build()
        assert not gather(record)
        candidates = gather(record, anchor_domains=frozenset({ANCHOR_DOMAIN, "other_anchor"}))
        assert [candidate.cds.get_name() for candidate in candidates] == ["prec"]

    def test_anchor_is_never_a_candidate(self):
        builder = RecordBuilder()
        # an anchor short enough to fit the length constraints
        builder.add_cds(0, PEPTIDE, "small_anchor", domains=(ANCHOR_DOMAIN,))
        builder.add_cds(400, PEPTIDE, "prec")
        names = [candidate.cds.get_name() for candidate in gather(builder.build())]
        assert names == ["prec"]

    def test_anchors_required_but_missing(self, find_orfs):
        builder = RecordBuilder()
        builder.add_cds(400, PEPTIDE, "prec")
        find_orfs.return_value = [make_cds(1000, PEPTIDE, "orf")]
        assert gather(builder.build()) == []

    def test_anchor_elsewhere_not_used(self, builder):
        builder.add_cds(3000, PEPTIDE, "prec")
        record = builder.build(protoclusters=[(0, 1000), (2000, 5000)])
        assert gather(record, max_distance_to_anchor=5000) == []

    def test_only_given_protoclusters(self, builder):
        builder.add_cds(400, PEPTIDE, "prec")
        builder.add_anchor(3000, name="other_anchor")
        builder.add_cds(3400, PEPTIDE, "elsewhere")
        record = builder.build(protoclusters=[(0, 2000), (2500, 5000)])
        candidates = gather(record, protoclusters=record.get_protoclusters()[:1])
        assert [candidate.cds.get_name() for candidate in candidates] == ["prec"]


class TestNoAnchorDomains:
    def test_candidates_without_anchor(self, find_orfs):
        builder = RecordBuilder()
        builder.add_cds(400, PEPTIDE, "prec")
        find_orfs.return_value = [make_cds(1000, PEPTIDE, "orf")]
        candidates = gather(builder.build(), anchor_domains=frozenset())
        assert sorted(candidate.new_orf for candidate in candidates) == [False, True]
        for candidate in candidates:
            assert candidate.anchor is None
            assert candidate.context.anchor_distance is None
            assert candidate.context.same_strand_as_anchor is None

    def test_distance_irrelevant(self):
        builder = RecordBuilder()
        builder.add_cds(4000, PEPTIDE, "prec")
        candidates = gather(builder.build(), anchor_domains=frozenset(), max_distance_to_anchor=1)
        assert [candidate.cds.get_name() for candidate in candidates] == ["prec"]

    def test_domain_cds_can_be_candidate(self):
        # without anchor domains, CDSs with domains are not special
        builder = RecordBuilder()
        builder.add_cds(400, PEPTIDE, "prec", domains=(ANCHOR_DOMAIN,))
        candidates = gather(builder.build(), anchor_domains=frozenset())
        assert [candidate.cds.get_name() for candidate in candidates] == ["prec"]


class TestNewORFs:
    @pytest.mark.parametrize("strand", [1, -1])
    def test_found(self, builder, find_orfs, strand):
        orf = make_cds(400, PEPTIDE, "orf", strand=strand)
        find_orfs.return_value = [orf]
        record = builder.build()
        candidates = gather(record)
        assert len(candidates) == 1
        candidate = candidates[0]
        assert candidate.new_orf
        assert candidate.cds is orf
        assert candidate.anchor.feature.get_name() == "anchor"
        assert candidate.anchor.distance == 400 - ANCHOR_END
        # and that it's not added to the record
        assert candidate.cds.get_name() not in {cds.get_name() for cds in record.get_cds_features()}

    @pytest.mark.parametrize("length, found", [(19, False), (20, True), (50, True), (51, False)])
    def test_length_limits(self, builder, find_orfs, length, found):
        find_orfs.return_value = [make_cds(400, "M" + "K" * (length - 1), "orf")]
        lengths = [len(candidate.cds.translation) for candidate in gather(builder.build())]
        assert lengths == ([length] if found else [])

    def test_too_far(self, builder, find_orfs):
        find_orfs.return_value = [make_cds(ANCHOR_END + 1001, PEPTIDE, "orf")]
        assert gather(builder.build()) == []

    def test_trimmed_variants_become_candidates(self, builder, find_orfs, trim_orfs):
        extension = "M" + "K" * 17
        orf = make_cds(400, extension * 2 + PEPTIDE, "orf")
        variants = [make_cds(454, extension + PEPTIDE, "long"), make_cds(508, PEPTIDE, "short")]
        find_orfs.return_value = [orf]
        trim_orfs.side_effect = None
        trim_orfs.return_value = variants
        record = builder.build()

        candidates = gather(record)

        assert {candidate.cds.get_name(): candidate.cds for candidate in candidates} == {
            variant.get_name(): variant for variant in variants
        }
        assert len(candidates) == len(variants)
        assert all(candidate.new_orf for candidate in candidates)
        find_orfs.assert_called_once_with(record, record.get_protoclusters()[0], min_length=60)
        trim_orfs.assert_called_once_with(orf, record, min_length=60, max_length=153)


class TestOverlappingProtoclusters:
    def test_merged(self, builder, find_orfs):
        builder.add_cds(400, PEPTIDE, "prec")
        find_orfs.return_value = [make_cds(800, PEPTIDE, "orf")]
        record = builder.build(protoclusters=[(0, 2000), (0, 3000)])
        candidates = gather(record)
        assert len(candidates) == 2
        assert sorted(candidate.new_orf for candidate in candidates) == [False, True]
        for candidate in candidates:
            assert candidate.protoclusters == record.get_protoclusters()

    def test_protocluster_order(self, builder):
        builder.add_cds(400, PEPTIDE, "prec")
        record = builder.build(protoclusters=[(0, 2000), (0, 3000)])
        reversed_order = tuple(reversed(record.get_protoclusters()))
        candidate = gather(record, protoclusters=reversed_order)[0]
        assert candidate.protoclusters == record.get_protoclusters()

    def test_only_containing_protoclusters(self, builder):
        builder.add_cds(400, PEPTIDE, "prec")
        builder.add_anchor(3000, name="other_anchor")
        builder.add_cds(3400, PEPTIDE, "elsewhere")
        record = builder.build(protoclusters=[(0, 2000), (2500, 5000)])
        candidates = by_name(gather(record))
        assert candidates["prec"].protoclusters == record.get_protoclusters()[:1]
        assert candidates["elsewhere"].protoclusters == record.get_protoclusters()[1:]

    @pytest.mark.parametrize("reverse", [False, True])
    @pytest.mark.parametrize("annotated", [True, False])
    def test_closest_anchor_wins(self, builder, find_orfs, reverse, annotated):
        # the first anchor (at 0) is only in the first protocluster,
        # the second only in the second, the precursor in both
        second = builder.add_anchor(1600, name="second")
        if annotated:
            prec = builder.add_cds(1100, PEPTIDE, "prec")
        else:
            prec = make_cds(1100, PEPTIDE, "orf")
            find_orfs.return_value = [prec]
        record = builder.build(protoclusters=[(0, 1500), (1000, 5000)])
        protoclusters = record.get_protoclusters()
        if reverse:
            protoclusters = tuple(reversed(protoclusters))

        candidates = gather(record, protoclusters=protoclusters)
        assert len(candidates) == 1
        candidate = candidates[0]
        assert candidate.new_orf is not annotated
        assert candidate.protoclusters == record.get_protoclusters()
        assert candidate.anchor
        assert candidate.anchor.feature is second
        assert candidate.anchor.distance == 1600 - prec.location.end


class TestTarget:
    def test_annotated(self, builder):
        builder.add_cds(400, PEPTIDE, "prec", domains=("some_domain", "other_domain"))
        target = gather(builder.build())[0].target
        assert target.name == "prec"
        assert target.translation == PEPTIDE
        assert target.domains == {"some_domain", "other_domain"}

    def test_new_orf(self, builder, find_orfs):
        find_orfs.return_value = [make_cds(400, PEPTIDE, "orf")]
        candidate = gather(builder.build())[0]
        target = candidate.target
        assert target.name == candidate.cds.get_name()
        assert target.translation == PEPTIDE
        assert target.domains == set()


class TestContext:
    @pytest.mark.parametrize("strand, start, codon", [(1, 400, "GTG"), (-1, 493, "CAC")])
    def test_start_codon(self, builder, find_orfs, strand, start, codon):
        find_orfs.return_value = [make_cds(400, PEPTIDE, "orf", strand=strand)]
        record = builder.build()
        record.seq = record.seq[:start] + codon + record.seq[start + 3:]
        assert gather(record)[0].context.start_codon == "GTG"

    @pytest.mark.parametrize("strand", [1, -1])
    def test_anchor(self, builder, strand):
        builder.add_cds(400, PEPTIDE, "prec", strand=strand)
        context = gather(builder.build())[0].context
        assert context.anchor_distance == 400 - ANCHOR_END
        assert context.same_strand_as_anchor is (strand == 1)

    def test_domains_relative_to_anchor(self, builder):
        builder.add_cds(400, PEPTIDE, "prec")
        builder.add_cds(1500, "M" + "S" * 99, "other", domains=("other_domain",))
        context = gather(builder.build())[0].context
        assert sorted(context.domains, key=lambda d: d.name) == [
            DomainDistance(ANCHOR_DOMAIN, 0),
            DomainDistance("other_domain", 1500 - ANCHOR_END),
        ]

    def test_domains_relative_to_candidate(self):
        builder = RecordBuilder()
        prec = builder.add_cds(400, PEPTIDE, "prec")
        builder.add_cds(1500, "M" + "S" * 99, "other", domains=("other_domain",))
        context = gather(builder.build(), anchor_domains=frozenset())[0].context
        assert context.domains == (DomainDistance("other_domain", 1500 - prec.location.end),)

    def test_domains_only_own_protoclusters(self, builder):
        builder.add_cds(400, PEPTIDE, "prec")
        builder.add_cds(3000, "M" + "S" * 99, "other", domains=("other_domain",))
        record = builder.build(protoclusters=[(0, 2000), (2500, 5000)])
        context = by_name(gather(record))["prec"].context
        assert [domain.name for domain in context.domains] == [ANCHOR_DOMAIN]

    def test_domains_counted_once(self, builder):
        # with overlapping protoclusters
        builder.add_cds(400, PEPTIDE, "prec")
        record = builder.build(protoclusters=[(0, 2000), (0, 3000)])
        context = gather(record)[0].context
        assert context.domains == (DomainDistance(ANCHOR_DOMAIN, 0),)


class TestCandidate:
    @pytest.fixture(name="candidate")
    def fixture_candidate(self, builder):
        builder.add_cds(400, PEPTIDE, "prec")
        return gather(builder.build())[0]

    def test_merge_with_nothing(self, candidate):
        assert candidate.merge(None) is candidate

    def test_merge_different_cds(self, builder):
        builder.add_cds(400, PEPTIDE, "first")
        builder.add_cds(600, PEPTIDE, "second")
        candidates = by_name(gather(builder.build()))
        with pytest.raises(ValueError, match="different CDS"):
            candidates["first"].merge(candidates["second"])

    def test_merge_different_records(self, candidate):
        builder = RecordBuilder()
        builder.add_anchor(0)
        builder.add_cds(400, PEPTIDE, "prec")
        other = gather(builder.build())[0]
        with pytest.raises(ValueError, match="different records"):
            candidate.merge(other)


class TestMerge:
    @pytest.fixture(name="parts")
    def fixture_parts(self):
        builder = RecordBuilder()
        first_anchor = builder.add_anchor(0, name="first_anchor")
        second_anchor = builder.add_anchor(2000, name="second_anchor")
        prec = builder.add_cds(1000, PEPTIDE, "prec")
        record = builder.build(protoclusters=[(0, 1500), (500, 5000)])
        return {
            "record": record,
            "cds": prec,
            "protoclusters": record.get_protoclusters(),
            "first_anchor": first_anchor,
            "second_anchor": second_anchor,
        }

    @staticmethod
    def make(parts, proto_index: int, anchor: str | None = None, distance: int | None = None,
             **kwargs) -> Candidate:
        info = None
        if anchor or distance:
            assert distance is not None and anchor
            info = AnchorInfo(parts[anchor], distance)
        return Candidate(
            parts["cds"], (parts["protoclusters"][proto_index],), parts["record"],
            anchor=info, **kwargs,
        )

    def test_protoclusters_combined(self, parts):
        merged = self.make(parts, 1).merge(self.make(parts, 0))
        assert merged.protoclusters == parts["protoclusters"]
        assert merged.cds is parts["cds"]
        assert merged.record is parts["record"]

    def test_same_protocluster_not_repeated(self, parts):
        merged = self.make(parts, 0).merge(self.make(parts, 0))
        assert merged.protoclusters == parts["protoclusters"][:1]

    @pytest.mark.parametrize("new_orf", [True, False])
    def test_new_orf_kept(self, parts, new_orf):
        merged = self.make(parts, 0, new_orf=new_orf).merge(self.make(parts, 1, new_orf=new_orf))
        assert merged.new_orf is new_orf

    def test_new_orf_mismatch(self, parts):
        with pytest.raises(ValueError, match="new_orf"):
            self.make(parts, 0, new_orf=True).merge(self.make(parts, 1, new_orf=False))

    def test_neither_anchored(self, parts):
        merged = self.make(parts, 0).merge(self.make(parts, 1))
        assert merged.anchor is None

    @pytest.mark.parametrize("anchored_first", [True, False])
    def test_one_anchored(self, parts, anchored_first):
        anchored = self.make(parts, 0, "first_anchor", 700)
        unanchored = self.make(parts, 1)
        if anchored_first:
            merged = anchored.merge(unanchored)
        else:
            merged = unanchored.merge(anchored)
        assert merged.anchor.feature is parts["first_anchor"]
        assert merged.anchor.distance == 700
        assert merged.protoclusters == parts["protoclusters"]

    @pytest.mark.parametrize("closer_first", [True, False])
    def test_closer_anchor_kept(self, parts, closer_first):
        closer = self.make(parts, 1, "second_anchor", 50)
        further = self.make(parts, 0, "first_anchor", 700)
        if closer_first:
            merged = closer.merge(further)
        else:
            merged = further.merge(closer)
        assert merged.anchor.feature is parts["second_anchor"]
        assert merged.anchor.distance == 50

    def test_equal_distances(self, parts):
        first = self.make(parts, 0, "first_anchor", 100)
        second = self.make(parts, 1, "second_anchor", 100)
        for merged in [first.merge(second), second.merge(first)]:
            assert merged.anchor.feature in (parts["first_anchor"], parts["second_anchor"])
            assert merged.anchor.distance == 100

    def test_inputs_unchanged(self, parts):
        first = self.make(parts, 0, "first_anchor", 700)
        second = self.make(parts, 1, "second_anchor", 50)
        first.merge(second)
        assert first.protoclusters == parts["protoclusters"][:1]
        assert first.anchor.feature is parts["first_anchor"]
        assert first.anchor.distance == 700


class TestStopLocation:
    """ Versions of a gene share a stop codon, and only those should share a stop location """
    @pytest.fixture(name="record")
    def fixture_record(self, builder):
        return builder.build()

    @staticmethod
    def make(record, location) -> Candidate:
        translation = "M" * (len(location) // 3 - 1)
        cds = CDSFeature(location, translation=translation, locus_tag=f"cds{location}")
        return Candidate(cds, tuple(record.get_protoclusters()), record)

    def test_trimmed_versions_share_stop(self, builder, find_orfs, trim_orfs):
        extension = "M" + "K" * 17
        orf = make_cds(400, extension + PEPTIDE, "orf")
        find_orfs.return_value = [orf]
        trim_orfs.side_effect = None
        trim_orfs.return_value = [orf, make_cds(454, PEPTIDE, "short")]
        candidates = gather(builder.build())
        assert len(candidates) == 2
        assert len({candidate.stop_location for candidate in candidates}) == 1

    @pytest.mark.parametrize("strand", [1, -1])
    def test_shared_stop(self, record, strand):
        if strand == 1:
            longer, shorter = FeatureLocation(400, 499, 1), FeatureLocation(430, 499, 1)
        else:
            longer, shorter = FeatureLocation(400, 499, -1), FeatureLocation(400, 469, -1)
        first = self.make(record, longer)
        second = self.make(record, shorter)
        assert first.stop_location == second.stop_location
        assert len({first.stop_location, second.stop_location}) == 1

    @pytest.mark.parametrize("strand", [1, -1])
    def test_shared_start_is_not_shared_stop(self, record, strand):
        if strand == 1:
            first, second = FeatureLocation(400, 499, 1), FeatureLocation(400, 469, 1)
        else:
            first, second = FeatureLocation(400, 499, -1), FeatureLocation(430, 499, -1)
        assert self.make(record, first).stop_location != self.make(record, second).stop_location

    def test_different_genes(self, record):
        first = self.make(record, FeatureLocation(400, 499, 1))
        second = self.make(record, FeatureLocation(600, 699, 1))
        assert first.stop_location != second.stop_location

    def test_opposite_strands_never_share(self, record):
        # the forward stop codon ends exactly where the reverse one starts
        forward = self.make(record, FeatureLocation(400, 499, 1))
        reverse = self.make(record, FeatureLocation(499, 598, -1))
        assert forward.stop_location != reverse.stop_location
        # and the same coordinates on both strands
        forward = self.make(record, FeatureLocation(400, 499, 1))
        reverse = self.make(record, FeatureLocation(400, 499, -1))
        assert forward.stop_location != reverse.stop_location

    def test_forward_across_origin(self, record):
        spanning = CompoundLocation([FeatureLocation(4949, 5000, 1), FeatureLocation(0, 60, 1)])
        shorter = FeatureLocation(3, 60, 1)
        assert self.make(record, spanning).stop_location == self.make(record, shorter).stop_location

    def test_reverse_across_origin(self, record):
        spanning = CompoundLocation([FeatureLocation(0, 60, -1), FeatureLocation(4949, 5000, -1)])
        shorter = FeatureLocation(4949, 4997, -1)
        assert self.make(record, spanning).stop_location == self.make(record, shorter).stop_location


class TestStopCodonPosition:
    @pytest.mark.parametrize("strand", [1, -1])
    def test_valid(self, strand):
        assert StopCodonPosition(position=0, strand=strand).position == 0

    def test_negative_position(self):
        with pytest.raises(ValueError, match="non-negative"):
            StopCodonPosition(position=-1, strand=1)

    @pytest.mark.parametrize("strand", [0, None, 2])
    def test_bad_strand(self, strand):
        with pytest.raises(ValueError, match="Strand"):
            StopCodonPosition(position=5, strand=strand)
