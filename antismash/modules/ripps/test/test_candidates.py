# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import itertools
import unittest
from unittest.mock import Mock, patch

from antismash.common import all_orfs
from antismash.common.secmet import CDSFeature
from antismash.common.secmet.locations import CompoundLocation, FeatureLocation
from antismash.modules.ripps.candidates import (
    Candidate,
    StopCodonPosition,
    gather_candidates,
)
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


def make_builder() -> RecordBuilder:
    builder = RecordBuilder()
    builder.add_anchor(0)
    return builder


def patch_orfs(test: unittest.TestCase) -> tuple[Mock, Mock]:
    """ Patches ORF finding and trimming for the duration of the given test.

        Returns:
            a tuple of the mocks for finding ORFs and trimming ORFs
    """
    find_patcher = patch.object(all_orfs, "find_all_orfs", autospec=True, return_value=[])
    find_orfs = find_patcher.start()
    test.addCleanup(find_patcher.stop)
    # A found ORF is its own sole variant unless the test supplies trimmed variants.
    trim_patcher = patch.object(all_orfs, "get_all_trimmed_orfs", autospec=True,
                                side_effect=lambda orf, _record, **_kwargs: [orf])
    trim_orfs = trim_patcher.start()
    test.addCleanup(trim_patcher.stop)
    return find_orfs, trim_orfs


class TestAnnotated(unittest.TestCase):
    def setUp(self):
        self.find_orfs, _ = patch_orfs(self)
        self.builder = make_builder()

    def test_found(self):
        near = self.builder.add_cds(400, PEPTIDE, "near")
        record = self.builder.build()
        candidates = gather(record)
        assert [candidate.cds for candidate in candidates] == [near]
        candidate = candidates[0]
        assert not candidate.new_orf
        assert candidate.record is record
        assert candidate.protoclusters == record.get_protoclusters()
        assert candidate.anchor.feature.get_name() == "anchor"
        assert candidate.anchor.distance == 400 - ANCHOR_END

    def test_length_limits(self):
        for length, found in [(19, False), (20, True), (50, True), (51, False)]:
            with self.subTest(length=length, found=found):
                builder = make_builder()
                builder.add_cds(400, "M" + "K" * (length - 1), "prec")
                names = [candidate.cds.get_name() for candidate in gather(builder.build())]
                assert names == (["prec"] if found else [])

    def test_distance_limit(self):
        for distance, found in [(1000, True), (1001, False)]:
            with self.subTest(distance=distance, found=found):
                builder = make_builder()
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

    def test_closest_anchor(self):
        second = self.builder.add_anchor(2000, name="second")
        prec = self.builder.add_cds(1500, PEPTIDE, "prec")
        candidate = gather(self.builder.build())[0]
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

    def test_anchors_required_but_missing(self):
        builder = RecordBuilder()
        builder.add_cds(400, PEPTIDE, "prec")
        self.find_orfs.return_value = [make_cds(1000, PEPTIDE, "orf")]
        assert gather(builder.build()) == []

    def test_anchor_elsewhere_not_used(self):
        self.builder.add_cds(3000, PEPTIDE, "prec")
        record = self.builder.build(protoclusters=[(0, 1000), (2000, 5000)])
        assert gather(record, max_distance_to_anchor=5000) == []

    def test_only_given_protoclusters(self):
        self.builder.add_cds(400, PEPTIDE, "prec")
        self.builder.add_anchor(3000, name="other_anchor")
        self.builder.add_cds(3400, PEPTIDE, "elsewhere")
        record = self.builder.build(protoclusters=[(0, 2000), (2500, 5000)])
        candidates = gather(record, protoclusters=record.get_protoclusters()[:1])
        assert [candidate.cds.get_name() for candidate in candidates] == ["prec"]


class TestNoAnchorDomains(unittest.TestCase):
    def setUp(self):
        self.find_orfs, _ = patch_orfs(self)

    def test_candidates_without_anchor(self):
        builder = RecordBuilder()
        builder.add_cds(400, PEPTIDE, "prec")
        self.find_orfs.return_value = [make_cds(1000, PEPTIDE, "orf")]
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


class TestNewORFs(unittest.TestCase):
    def setUp(self):
        self.find_orfs, self.trim_orfs = patch_orfs(self)
        self.builder = make_builder()

    def test_found(self):
        for strand in [1, -1]:
            with self.subTest(strand=strand):
                orf = make_cds(400, PEPTIDE, "orf", strand=strand)
                self.find_orfs.return_value = [orf]
                record = make_builder().build()
                candidates = gather(record)
                assert len(candidates) == 1
                candidate = candidates[0]
                assert candidate.new_orf
                assert candidate.cds is orf
                assert candidate.anchor.feature.get_name() == "anchor"
                assert candidate.anchor.distance == 400 - ANCHOR_END
                # and that it's not added to the record
                record_names = {cds.get_name() for cds in record.get_cds_features()}
                assert candidate.cds.get_name() not in record_names

    def test_length_limits(self):
        for length, found in [(19, False), (20, True), (50, True), (51, False)]:
            with self.subTest(length=length, found=found):
                self.find_orfs.return_value = [make_cds(400, "M" + "K" * (length - 1), "orf")]
                candidates = gather(make_builder().build())
                lengths = [len(candidate.cds.translation) for candidate in candidates]
                assert lengths == ([length] if found else [])

    def test_too_far(self):
        self.find_orfs.return_value = [make_cds(ANCHOR_END + 1001, PEPTIDE, "orf")]
        assert gather(self.builder.build()) == []

    def test_trimmed_variants_become_candidates(self):
        extension = "M" + "K" * 17
        orf = make_cds(400, extension * 2 + PEPTIDE, "orf")
        variants = [make_cds(454, extension + PEPTIDE, "long"), make_cds(508, PEPTIDE, "short")]
        self.find_orfs.return_value = [orf]
        self.trim_orfs.side_effect = None
        self.trim_orfs.return_value = variants
        record = self.builder.build()

        candidates = gather(record)

        assert {candidate.cds.get_name(): candidate.cds for candidate in candidates} == {
            variant.get_name(): variant for variant in variants
        }
        assert all(candidate.new_orf for candidate in candidates)


class TestOverlappingProtoclusters(unittest.TestCase):
    def setUp(self):
        self.find_orfs, _ = patch_orfs(self)
        self.builder = make_builder()

    def test_merged(self):
        self.builder.add_cds(400, PEPTIDE, "prec")
        self.find_orfs.return_value = [make_cds(800, PEPTIDE, "orf")]
        record = self.builder.build(protoclusters=[(0, 2000), (0, 3000)])
        candidates = gather(record)
        assert len(candidates) == 2
        assert sorted(candidate.new_orf for candidate in candidates) == [False, True]
        for candidate in candidates:
            assert candidate.protoclusters == record.get_protoclusters()

    def test_protocluster_order(self):
        self.builder.add_cds(400, PEPTIDE, "prec")
        record = self.builder.build(protoclusters=[(0, 2000), (0, 3000)])
        reversed_order = tuple(reversed(record.get_protoclusters()))
        candidate = gather(record, protoclusters=reversed_order)[0]
        assert candidate.protoclusters == record.get_protoclusters()

    def test_only_containing_protoclusters(self):
        self.builder.add_cds(400, PEPTIDE, "prec")
        self.builder.add_anchor(3000, name="other_anchor")
        self.builder.add_cds(3400, PEPTIDE, "elsewhere")
        record = self.builder.build(protoclusters=[(0, 2000), (2500, 5000)])
        candidates = by_name(gather(record))
        assert candidates["prec"].protoclusters == record.get_protoclusters()[:1]
        assert candidates["elsewhere"].protoclusters == record.get_protoclusters()[1:]

    def test_closest_anchor_wins(self):
        for annotated, reverse in itertools.product([True, False], [False, True]):
            with self.subTest(annotated=annotated, reverse=reverse):
                self.find_orfs.return_value = []
                builder = make_builder()
                # the first anchor (at 0) is only in the first protocluster,
                # the second only in the second, the precursor in both
                second = builder.add_anchor(1600, name="second")
                if annotated:
                    prec = builder.add_cds(1100, PEPTIDE, "prec")
                else:
                    prec = make_cds(1100, PEPTIDE, "orf")
                    self.find_orfs.return_value = [prec]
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


class TestTarget(unittest.TestCase):
    def setUp(self):
        self.find_orfs, _ = patch_orfs(self)
        self.builder = make_builder()

    def test_annotated(self):
        self.builder.add_cds(400, PEPTIDE, "prec", domains=("some_domain", "other_domain"))
        target = gather(self.builder.build())[0].target
        assert target.name == "prec"
        assert target.translation == PEPTIDE
        assert target.domains == {"some_domain", "other_domain"}

    def test_new_orf(self):
        self.find_orfs.return_value = [make_cds(400, PEPTIDE, "orf")]
        candidate = gather(self.builder.build())[0]
        target = candidate.target
        assert target.name == candidate.cds.get_name()
        assert target.translation == PEPTIDE
        assert target.domains == set()


class TestContext(unittest.TestCase):
    def setUp(self):
        self.find_orfs, _ = patch_orfs(self)
        self.builder = make_builder()

    def test_start_codon(self):
        for strand, start, codon in [(1, 400, "GTG"), (-1, 493, "CAC")]:
            with self.subTest(strand=strand, start=start, codon=codon):
                self.find_orfs.return_value = [make_cds(400, PEPTIDE, "orf", strand=strand)]
                record = make_builder().build()
                record.seq = record.seq[:start] + codon + record.seq[start + 3:]
                assert gather(record)[0].context.start_codon == "GTG"

    def test_anchor(self):
        for strand in [1, -1]:
            with self.subTest(strand=strand):
                builder = make_builder()
                builder.add_cds(400, PEPTIDE, "prec", strand=strand)
                context = gather(builder.build())[0].context
                assert context.anchor_distance == 400 - ANCHOR_END
                assert context.same_strand_as_anchor is (strand == 1)

    def test_domains_relative_to_anchor(self):
        self.builder.add_cds(400, PEPTIDE, "prec")
        self.builder.add_cds(1500, "M" + "S" * 99, "other", domains=("other_domain",))
        context = gather(self.builder.build())[0].context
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

    def test_domains_only_own_protoclusters(self):
        self.builder.add_cds(400, PEPTIDE, "prec")
        self.builder.add_cds(3000, "M" + "S" * 99, "other", domains=("other_domain",))
        record = self.builder.build(protoclusters=[(0, 2000), (2500, 5000)])
        context = by_name(gather(record))["prec"].context
        assert [domain.name for domain in context.domains] == [ANCHOR_DOMAIN]

    def test_domains_counted_once(self):
        # with overlapping protoclusters
        self.builder.add_cds(400, PEPTIDE, "prec")
        record = self.builder.build(protoclusters=[(0, 2000), (0, 3000)])
        context = gather(record)[0].context
        assert context.domains == (DomainDistance(ANCHOR_DOMAIN, 0),)


class TestCandidate(unittest.TestCase):
    def setUp(self):
        patch_orfs(self)

    @staticmethod
    def make_candidate() -> Candidate:
        builder = make_builder()
        builder.add_cds(400, PEPTIDE, "prec")
        return gather(builder.build())[0]

    def test_merge_with_nothing(self):
        candidate = self.make_candidate()
        assert candidate.merge(None) is candidate

    def test_merge_different_cds(self):
        builder = make_builder()
        builder.add_cds(400, PEPTIDE, "first")
        builder.add_cds(600, PEPTIDE, "second")
        candidates = by_name(gather(builder.build()))
        with self.assertRaisesRegex(ValueError, "different CDS"):
            candidates["first"].merge(candidates["second"])

    def test_merge_different_records(self):
        candidate = self.make_candidate()
        builder = RecordBuilder()
        builder.add_anchor(0)
        builder.add_cds(400, PEPTIDE, "prec")
        other = gather(builder.build())[0]
        with self.assertRaisesRegex(ValueError, "different records"):
            candidate.merge(other)


class TestMerge(unittest.TestCase):
    def setUp(self):
        builder = RecordBuilder()
        first_anchor = builder.add_anchor(0, name="first_anchor")
        second_anchor = builder.add_anchor(2000, name="second_anchor")
        prec = builder.add_cds(1000, PEPTIDE, "prec")
        record = builder.build(protoclusters=[(0, 1500), (500, 5000)])
        self.parts = {
            "record": record,
            "cds": prec,
            "protoclusters": record.get_protoclusters(),
            "first_anchor": first_anchor,
            "second_anchor": second_anchor,
        }

    def make(self, proto_index: int, anchor: str | None = None, distance: int | None = None,
             **kwargs) -> Candidate:
        info = None
        if anchor or distance:
            assert distance is not None and anchor
            info = AnchorInfo(self.parts[anchor], distance)
        return Candidate(
            self.parts["cds"], (self.parts["protoclusters"][proto_index],), self.parts["record"],
            anchor=info, **kwargs,
        )

    def test_protoclusters_combined(self):
        merged = self.make(1).merge(self.make(0))
        assert merged.protoclusters == self.parts["protoclusters"]
        assert merged.cds is self.parts["cds"]
        assert merged.record is self.parts["record"]

    def test_same_protocluster_not_repeated(self):
        merged = self.make(0).merge(self.make(0))
        assert merged.protoclusters == self.parts["protoclusters"][:1]

    def test_new_orf_kept(self):
        for new_orf in [True, False]:
            with self.subTest(new_orf=new_orf):
                merged = self.make(0, new_orf=new_orf).merge(self.make(1, new_orf=new_orf))
                assert merged.new_orf is new_orf

    def test_new_orf_mismatch(self):
        with self.assertRaisesRegex(ValueError, "new_orf"):
            self.make(0, new_orf=True).merge(self.make(1, new_orf=False))

    def test_neither_anchored(self):
        merged = self.make(0).merge(self.make(1))
        assert merged.anchor is None

    def test_one_anchored(self):
        for anchored_first in [True, False]:
            with self.subTest(anchored_first=anchored_first):
                anchored = self.make(0, "first_anchor", 700)
                unanchored = self.make(1)
                if anchored_first:
                    merged = anchored.merge(unanchored)
                else:
                    merged = unanchored.merge(anchored)
                assert merged.anchor.feature is self.parts["first_anchor"]
                assert merged.anchor.distance == 700
                assert merged.protoclusters == self.parts["protoclusters"]

    def test_closer_anchor_kept(self):
        for closer_first in [True, False]:
            with self.subTest(closer_first=closer_first):
                closer = self.make(1, "second_anchor", 50)
                further = self.make(0, "first_anchor", 700)
                if closer_first:
                    merged = closer.merge(further)
                else:
                    merged = further.merge(closer)
                assert merged.anchor.feature is self.parts["second_anchor"]
                assert merged.anchor.distance == 50

    def test_equal_distances(self):
        first = self.make(0, "first_anchor", 100)
        second = self.make(1, "second_anchor", 100)
        for merged in [first.merge(second), second.merge(first)]:
            assert merged.anchor.feature in (self.parts["first_anchor"],
                                             self.parts["second_anchor"])
            assert merged.anchor.distance == 100

    def test_inputs_unchanged(self):
        first = self.make(0, "first_anchor", 700)
        second = self.make(1, "second_anchor", 50)
        first.merge(second)
        assert first.protoclusters == self.parts["protoclusters"][:1]
        assert first.anchor.feature is self.parts["first_anchor"]
        assert first.anchor.distance == 700


class TestStopLocation(unittest.TestCase):
    """ Versions of a gene share a stop codon, and only those should share a stop location """
    def setUp(self):
        self.find_orfs, self.trim_orfs = patch_orfs(self)
        self.builder = make_builder()
        self.record = self.builder.build()

    def make(self, location) -> Candidate:
        translation = "M" * (len(location) // 3 - 1)
        cds = CDSFeature(location, translation=translation, locus_tag=f"cds{location}")
        return Candidate(cds, tuple(self.record.get_protoclusters()), self.record)

    def test_trimmed_versions_share_stop(self):
        extension = "M" + "K" * 17
        orf = make_cds(400, extension + PEPTIDE, "orf")
        self.find_orfs.return_value = [orf]
        self.trim_orfs.side_effect = None
        self.trim_orfs.return_value = [orf, make_cds(454, PEPTIDE, "short")]
        candidates = gather(make_builder().build())
        assert len(candidates) == 2
        assert len({candidate.stop_location for candidate in candidates}) == 1

    def test_shared_stop(self):
        for strand in [1, -1]:
            with self.subTest(strand=strand):
                if strand == 1:
                    longer, shorter = FeatureLocation(400, 499, 1), FeatureLocation(430, 499, 1)
                else:
                    longer, shorter = FeatureLocation(400, 499, -1), FeatureLocation(400, 469, -1)
                first = self.make(longer)
                second = self.make(shorter)
                assert first.stop_location == second.stop_location
                assert len({first.stop_location, second.stop_location}) == 1

    def test_shared_start_is_not_shared_stop(self):
        for strand in [1, -1]:
            with self.subTest(strand=strand):
                if strand == 1:
                    first, second = FeatureLocation(400, 499, 1), FeatureLocation(400, 469, 1)
                else:
                    first, second = FeatureLocation(400, 499, -1), FeatureLocation(430, 499, -1)
                assert self.make(first).stop_location != self.make(second).stop_location

    def test_different_genes(self):
        first = self.make(FeatureLocation(400, 499, 1))
        second = self.make(FeatureLocation(600, 699, 1))
        assert first.stop_location != second.stop_location

    def test_opposite_strands_never_share(self):
        # the forward stop codon ends exactly where the reverse one starts
        forward = self.make(FeatureLocation(400, 499, 1))
        reverse = self.make(FeatureLocation(499, 598, -1))
        assert forward.stop_location != reverse.stop_location
        # and the same coordinates on both strands
        forward = self.make(FeatureLocation(400, 499, 1))
        reverse = self.make(FeatureLocation(400, 499, -1))
        assert forward.stop_location != reverse.stop_location

    def test_forward_across_origin(self):
        end = len(self.record)
        spanning = CompoundLocation([FeatureLocation(end - 51, end, 1), FeatureLocation(0, 60, 1)])
        shorter = FeatureLocation(3, 60, 1)
        assert self.make(spanning).stop_location == self.make(shorter).stop_location

    def test_reverse_across_origin(self):
        end = len(self.record)
        spanning = CompoundLocation([FeatureLocation(0, 60, -1), FeatureLocation(end - 51, end, -1)])
        shorter = FeatureLocation(end - 51, end - 3, -1)
        assert self.make(spanning).stop_location == self.make(shorter).stop_location


class TestStopCodonPosition(unittest.TestCase):
    def test_valid(self):
        for strand in [1, -1]:
            with self.subTest(strand=strand):
                assert StopCodonPosition(position=0, strand=strand).position == 0

    def test_negative_position(self):
        with self.assertRaisesRegex(ValueError, "non-negative"):
            StopCodonPosition(position=-1, strand=1)

    def test_bad_strand(self):
        for strand in [0, None, 2]:
            with self.subTest(strand=strand), self.assertRaisesRegex(ValueError, "Strand"):
                StopCodonPosition(position=5, strand=strand)
