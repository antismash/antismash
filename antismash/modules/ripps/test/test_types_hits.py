# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import tempfile
import unittest
from pathlib import Path
from typing import ClassVar
from unittest.mock import patch

from Bio.SearchIO import HSP, HSPFragment, QueryResult
from Bio.SearchIO import Hit as SearchHit

from antismash.common import subprocessing
from antismash.modules.ripps.types._base import (
    CandidateConstraints,
    DynamicRequirement,
    Hit,
    ProfileRequirement,
    RegexMatchRegion,
    RegexRequirement,
    RiPPType,
    Scoring,
    Target,
)


def make_target(name: str = "a", translation: str = "MAGIC") -> Target:
    return Target(name, translation, frozenset())


def gather_hits(requirements, targets: list[Target]) -> dict[str, list[Hit]]:
    ripp_type = RiPPType(
        name="test-type",
        description="a test type",
        constraints=CandidateConstraints(min_length=5, max_length=50,
                                         anchor_domains=frozenset({"Anchor"})),
        scoring=Scoring(
            requirements=tuple(requirements),
            threshold=1.,
        ),
        products=frozenset({"test-product"}),
    )
    return ripp_type.find_hits(targets)


def positions(hits: list[Hit]) -> list[tuple[int, int]]:
    return sorted((hit.start, hit.end) for hit in hits)


def find_gi(sequence: str) -> tuple[int, int] | None:
    start = sequence.find("GI")
    if start == -1:
        return None
    return start, start + 2


def make_hsp(hit_id: str, query_id: str, *, query_coords: tuple[int, int],
             hit_coords: tuple[int, int], bitscore: float) -> HSP:
    fragment = HSPFragment(hit_id, query_id)
    fragment.query_start, fragment.query_end = query_coords
    fragment.hit_start, fragment.hit_end = hit_coords
    hsp = HSP([fragment])
    hsp.bitscore = bitscore
    return hsp


def fake_scan(fasta: str, hits: dict[str, list[tuple[int, int, float]]]) -> list[QueryResult]:
    """ Builds results as hmmscan and hmmpfam2 would: each sequence is a query,
        the profile is the hit, and sequence coordinates are query coordinates.

        Arguments:
            fasta: the fasta given to the runner
            hits: a mapping of sequence (not identifier) to (start, end, bitscore)
    """
    lines = fasta.strip().splitlines()
    results = []
    for header, sequence in zip(lines[::2], lines[1::2]):
        seq_id = header[1:].split()[0]
        search_hits = []
        if sequence in hits:
            hsps = [
                make_hsp("fake-motif", seq_id, query_coords=(start, end), hit_coords=(0, 20),
                         bitscore=score)
                for start, end, score in hits[sequence]
            ]
            search_hits.append(SearchHit(hsps))
        results.append(QueryResult(search_hits, id=seq_id))
    return results


class FakeHmmer:
    """ Replaces both HMMER runners with results shaped like the real thing.
        Set `found` to a mapping of sequence -> [(start, end, bitscore)] before searching.
    """
    def __init__(self) -> None:
        self.found: dict[str, list[tuple[int, int, float]]] = {}
        self.hmmscan = 0
        self.hmmpfam2 = 0

    def run_hmmscan(self, _profile, fasta, *_args, **_kwargs):
        self.hmmscan += 1
        return fake_scan(fasta, self.found)

    def run_hmmpfam2(self, _profile, fasta, *_args, **_kwargs):
        self.hmmpfam2 += 1
        return fake_scan(fasta, self.found)


def fake_hmmer(test: unittest.TestCase) -> FakeHmmer:
    """ Replaces the HMMER runners with a FakeHmmer for the duration of the given test """
    hmmer = FakeHmmer()
    for name in ["run_hmmscan", "run_hmmpfam2"]:
        patcher = patch.object(subprocessing, name, getattr(hmmer, name))
        patcher.start()
        test.addCleanup(patcher.stop)
    return hmmer


def write_profiles(test: unittest.TestCase) -> dict[str, Path]:
    """ Writes HMMER3 and HMMER2 profile stubs, removed when the given test finishes """
    temp_dir = tempfile.TemporaryDirectory()  # pylint: disable=consider-using-with
    test.addCleanup(temp_dir.cleanup)
    hmmer3 = Path(temp_dir.name) / "fake3.hmm"
    hmmer3.write_text("HMMER3/f [3.4 | Aug 2023]\nNAME  fake-motif\n")
    hmmer2 = Path(temp_dir.name) / "fake2.hmm"
    hmmer2.write_text("HMMER2.0  [2.3.2]\nNAME  fake-motif\n")
    return {"hmmscan": hmmer3, "hmmpfam2": hmmer2}


class TestHit(unittest.TestCase):
    def test_valid_coordinates(self):
        for start, end in [(0, 0), (0, 5), (3, 3)]:
            with self.subTest(start=start, end=end):
                hit = Hit(RegexRequirement("motif", "C"), start=start, end=end, raw_score=1.)
                assert (hit.start, hit.end) == (start, end)

    def test_invalid_coordinates(self):
        for start, end in [(-1, 5), (-2, -1), (5, 4)]:
            with self.subTest(start=start, end=end), self.assertRaises(ValueError):
                Hit(RegexRequirement("motif", "C"), start=start, end=end, raw_score=1.)


class TestRegexRequirement(unittest.TestCase):
    def test_full(self):
        req = RegexRequirement("motif", "CC", score=2.5)
        hits = req.find_hits([make_target(translation="ACCAAACC")])
        assert list(hits) == ["a"]
        assert positions(hits["a"]) == [(1, 3), (6, 8)]
        for hit in hits["a"]:
            assert hit.requirement is req
            assert hit.raw_score == 2.5

    def test_hit_covers_match(self):
        translation = "MKTAYIAKQR"
        req = RegexRequirement("motif", "YIA.Q", score=1.)
        hit = req.find_hits([make_target(translation=translation)])["a"][0]
        assert translation[hit.start:hit.end] == "YIAKQ"

    def test_no_match(self):
        req = RegexRequirement("motif", "W", score=1.)
        assert req.find_hits([make_target(translation="MAGIC")]) == {}

    def test_only_matching_targets(self):
        req = RegexRequirement("motif", "C", score=1.)
        targets = [
            make_target("with", "MAGIC"),
            make_target("without", "MAGI"),
        ]
        hits = req.find_hits(targets)
        assert list(hits) == ["with"]
        assert positions(hits["with"]) == [(4, 5)]

    def test_default_score_is_kept(self):
        # positioning-only regexes have a score of 0, but still have to produce hits
        req = RegexRequirement("site", "GG")
        hits = req.find_hits([make_target(translation="AAGGAA")])
        assert positions(hits["a"]) == [(2, 4)]
        assert hits["a"][0].raw_score == 0.

    def test_overlapping(self):
        # every possible start of a match has to be reported, not just non-overlapping ones
        req = RegexRequirement("motif", "[ST]..C", score=1.)
        hits = req.find_hits([make_target(translation="SSSSCAAA")])
        assert positions(hits["a"]) == [(1, 5)]

        req = RegexRequirement("motif", "[ST].{2,3}C", score=1.)
        hits = req.find_hits([make_target(translation="SSSSCAAA")])
        assert positions(hits["a"]) == [(0, 5), (1, 5)]

        req = RegexRequirement("motif", "AA", score=1.)
        hits = req.find_hits([make_target(translation="AAAA")])
        assert positions(hits["a"]) == [(0, 2), (1, 3), (2, 4)]

    def test_zero_length_at_end(self):
        # a zero-length match at the very end must be reported once, without looping forever
        for pattern, expected in [
            ("$", [(5, 5)]),
            ("C*$", [(4, 5), (5, 5)]),
            ("(?=X)|$", [(5, 5)]),
        ]:
            with self.subTest(pattern=pattern):
                req = RegexRequirement("end", pattern, score=1., region=RegexMatchRegion.C_TERMINAL)
                hits = req.find_hits([make_target(translation="MAGIC")])
                assert positions(hits["a"]) == expected

    def test_regions(self):
        # 10 residues, split into halves of 0..5 and 5..10
        for region, expected in [
            (RegexMatchRegion.FULL, [(0, 1), (2, 3), (5, 6), (8, 9)]),
            (RegexMatchRegion.N_TERMINAL, [(0, 1), (2, 3)]),
            (RegexMatchRegion.C_TERMINAL, [(5, 6), (8, 9)]),
        ]:
            with self.subTest(region=region):
                req = RegexRequirement("motif", "C", score=1., region=region)
                hits = req.find_hits([make_target(translation="CACAACAACA")])
                assert positions(hits["a"]) == expected

    def test_regions_odd_length(self):
        # with an odd length, the extra residue is part of the C-terminal half
        for region, expected in [
            (RegexMatchRegion.N_TERMINAL, [(0, 1)]),
            (RegexMatchRegion.C_TERMINAL, [(2, 3), (4, 5)]),
        ]:
            with self.subTest(region=region):
                req = RegexRequirement("motif", "C", score=1., region=region)
                hits = req.find_hits([make_target(translation="CACAC")])
                assert positions(hits["a"]) == expected

    def test_regions_no_match_across_halves(self):
        # the motif spans the middle, so neither half contains it
        for region in [RegexMatchRegion.N_TERMINAL, RegexMatchRegion.C_TERMINAL]:
            with self.subTest(region=region):
                req = RegexRequirement("motif", "CC", score=1., region=region)
                assert req.find_hits([make_target(translation="AAACCAAA")]) == {}

    def test_c_terminal_anchor(self):
        # anchors apply to the region searched, positions are still relative to the full sequence
        req = RegexRequirement("motif", "^A", score=1., region=RegexMatchRegion.C_TERMINAL)
        hits = req.find_hits([make_target(translation="MMMMAAAA")])
        assert positions(hits["a"]) == [(4, 5)]

    def test_no_targets(self):
        assert RegexRequirement("motif", "C", score=1.).find_hits([]) == {}


class TestDynamicRequirement(unittest.TestCase):
    def test_multiple_targets(self):
        req = DynamicRequirement("dynamic", find_gi, score=3.)
        targets = [
            make_target("one", "MAGIC"),
            make_target("two", "MAGA"),
            make_target("three", "GIAGI"),
        ]
        hits = req.find_hits(targets)
        assert hits == {
            "one": [Hit(req, start=2, end=4, raw_score=3.)],
            "three": [Hit(req, start=0, end=2, raw_score=3.)],
        }
        assert hits["one"][0].requirement is req

    def test_no_hit(self):
        req = DynamicRequirement("dynamic", find_gi, score=3.)
        assert req.find_hits([make_target(translation="MAGA")]) == {}

    def test_no_targets(self):
        assert DynamicRequirement("dynamic", find_gi, score=1.).find_hits([]) == {}


class TestProfileRequirement(unittest.TestCase):
    PROFILE_TARGETS: ClassVar[list[Target]] = [
        Target("first gene", "MAAAAKCHWGCRLHHAAAA", frozenset()),
        Target("second", "MGGGGGGGGGGGG", frozenset()),
        Target("third", "MKCHWGCRLHHGGGGKCHWGCRLHH", frozenset()),
    ]

    def setUp(self):
        self.hmmer = fake_hmmer(self)
        self.profiles = write_profiles(self)

    def test_uses_engine_of_profile(self):
        for runner, profile in self.profiles.items():
            with self.subTest(runner=runner):
                self.hmmer.hmmscan = self.hmmer.hmmpfam2 = 0
                ProfileRequirement("prof", profile, threshold=10.).find_hits(self.PROFILE_TARGETS)
                assert getattr(self.hmmer, runner) == 1
                other = "hmmpfam2" if runner == "hmmscan" else "hmmscan"
                assert getattr(self.hmmer, other) == 0

    def test_hits(self):
        self.hmmer.found = {
            "MAAAAKCHWGCRLHHAAAA": [(5, 15, 30.5)],
            "MKCHWGCRLHHGGGGKCHWGCRLHH": [(1, 11, 25.), (15, 25, 24.)],
        }
        for runner, profile in self.profiles.items():
            with self.subTest(runner=runner):
                req = ProfileRequirement("prof", profile, threshold=10.)
                hits = req.find_hits(self.PROFILE_TARGETS)

                # names are mapped back, even with whitespace in them
                assert sorted(hits) == ["first gene", "third"]
                assert positions(hits["first gene"]) == [(5, 15)]
                assert positions(hits["third"]) == [(1, 11), (15, 25)]
                # scores are the raw bitscores, not weighted
                assert hits["first gene"][0].raw_score == 30.5
                assert sorted(hit.raw_score for hit in hits["third"]) == [24., 25.]
                for hit_list in hits.values():
                    for hit in hit_list:
                        assert hit.requirement is req

    def test_threshold(self):
        self.hmmer.found = {
            "MAAAAKCHWGCRLHHAAAA": [(5, 15, 9.99)],
            "MKCHWGCRLHHGGGGKCHWGCRLHH": [(1, 11, 25.), (15, 25, 10.)],
        }
        for runner, profile in self.profiles.items():
            with self.subTest(runner=runner):
                hits = ProfileRequirement("prof", profile, threshold=10.).find_hits(self.PROFILE_TARGETS)
                # hits exactly at the threshold count, those below don't
                assert list(hits) == ["third"]
                assert positions(hits["third"]) == [(1, 11), (15, 25)]

    def test_no_hits(self):
        for runner, profile in self.profiles.items():
            with self.subTest(runner=runner):
                req = ProfileRequirement("prof", profile, threshold=10.)
                assert req.find_hits(self.PROFILE_TARGETS) == {}

    def test_duplicate_sequences(self):
        # different targets can share a translation, e.g. multiple copies of a precursor
        targets = [
            Target("a", "MAAAAKCHWGCRLHHAAAA", frozenset()),
            Target("b", "MGGGGG", frozenset()),
            Target("c", "MAAAAKCHWGCRLHHAAAA", frozenset()),
        ]
        self.hmmer.found = {"MAAAAKCHWGCRLHHAAAA": [(5, 15, 30.)]}
        for runner, profile in self.profiles.items():
            with self.subTest(runner=runner):
                hits = ProfileRequirement("prof", profile, threshold=10.).find_hits(targets)
                assert sorted(hits) == ["a", "c"]
                assert positions(hits["a"]) == positions(hits["c"]) == [(5, 15)]

    def test_no_targets_runs_nothing(self):
        req = ProfileRequirement("prof", self.profiles["hmmscan"], threshold=10.)
        assert req.find_hits([]) == {}
        assert self.hmmer.hmmscan == 0
        assert self.hmmer.hmmpfam2 == 0


class TestGatherHits(unittest.TestCase):
    def setUp(self):
        self.hmmer = fake_hmmer(self)
        self.profile = write_profiles(self)["hmmscan"]

    def test_merges_requirement_types(self):
        regex = RegexRequirement("motif", "KCH", score=1.)
        dynamic = DynamicRequirement("dynamic", find_gi, score=2.)
        profile = ProfileRequirement("prof", self.profile, threshold=10., score=1.)
        target = make_target("a", "MAAAAKCHWGIRLHHAAAA")
        self.hmmer.found = {target.translation: [(5, 15, 30.)]}

        hits = gather_hits([regex, dynamic, profile], [target])

        assert list(hits) == ["a"]
        by_requirement = {(hit.requirement.id, hit.start, hit.end) for hit in hits["a"]}
        assert by_requirement == {("motif", 5, 8), ("dynamic", 9, 11), ("prof", 5, 15)}

    def test_matches_individual_results(self):
        requirements = [
            RegexRequirement("c", "C", score=1.),
            RegexRequirement("g", "G", score=1.),
            DynamicRequirement("dynamic", find_gi, score=2.),
        ]
        targets = [
            make_target("a", "MAGIC"),
            make_target("b", "CCGIC"),
        ]
        gathered = gather_hits(requirements, targets)
        for target in targets:
            individual = [
                hit
                for requirement in requirements
                for hit in requirement.find_hits(targets).get(target.name, [])
            ]
            assert sorted(gathered[target.name], key=repr) == sorted(individual, key=repr)

    def test_sorted_by_position(self):
        requirements = [
            DynamicRequirement("dynamic", find_gi, score=2.),
            RegexRequirement("late", "IC", score=1.),
            RegexRequirement("early", "AG", score=1.),
            RegexRequirement("short", "^M", score=1.),
            RegexRequirement("long", "^MAG", score=1.),
        ]
        hits = gather_hits(requirements, [make_target("a", "MAGIC")])
        # by start, then by end
        assert [(hit.requirement.id, hit.start, hit.end) for hit in hits["a"]] == [
            ("short", 0, 1),
            ("long", 0, 3),
            ("early", 1, 3),
            ("dynamic", 2, 4),
            ("late", 3, 5),
        ]

    def test_skips_targets_without_hits(self):
        requirements = [
            RegexRequirement("c", "C", score=1.),
            DynamicRequirement("dynamic", find_gi, score=2.),
        ]
        targets = [
            make_target("regex", "MAGAC"),
            make_target("none", "MAGA"),
            make_target("dynamic", "MAGI"),
        ]
        hits = gather_hits(requirements, targets)
        assert sorted(hits) == ["dynamic", "regex"]

    def test_no_hits(self):
        hits = gather_hits([RegexRequirement("c", "W", score=1.)], [make_target()])
        assert hits == {}

    def test_nothing_to_search(self):
        requirements = [
            RegexRequirement("c", "C", score=1.),
            ProfileRequirement("prof", self.profile, threshold=10., score=1.),
        ]
        assert gather_hits(requirements, []) == {}
        assert self.hmmer.hmmscan == 0

    def test_duplicate_target_names(self):
        # hits are keyed by name, so duplicates would silently merge hits from different targets
        targets = [
            make_target("a", "MAGIC"),
            make_target("b", "MAGIC"),
            make_target("a", "CCCCC"),
        ]
        with self.assertRaises(ValueError):
            gather_hits([RegexRequirement("c", "C", score=1.)], targets)
