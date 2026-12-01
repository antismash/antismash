# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import unittest
from itertools import pairwise

import pytest

from antismash.modules.ripps.cleavage import Segment, SegmentKind, find_segments
from antismash.modules.ripps.types import Hit
from antismash.modules.ripps.types._base import (
    CleavageAnchor,
    CleavageRule,
    LeaderTail,
    LengthFallback,
    MultiCore,
    NoCore,
    RegexRequirement,
    SnapToMotif,
)

LEADER, CORE, TAIL, SPACER = SegmentKind.LEADER, SegmentKind.CORE, SegmentKind.TAIL, SegmentKind.SPACER

# hits are built by hand, so the patterns never get run
LEADER_RE = RegexRequirement("leader-re", "LEAD")
OTHER_RE = RegexRequirement("other-re", "OTHER")
TAIL_RE = RegexRequirement("tail-re", "TAIL")
SNAP_RE = RegexRequirement("snap-re", "SNAP")
UNRELATED_RE = RegexRequirement("unrelated-re", "NOPE", score=10.)
START_RE = RegexRequirement("start-re", "START")
END_RE = RegexRequirement("end-re", "END")


def layout(segments: list[Segment]) -> list[tuple[SegmentKind, int, int]]:
    return [(segment.kind, segment.start, segment.end) for segment in segments]


def assert_tiles(segments: list[Segment], length: int) -> None:
    """ Segments are non-empty, in order, and cover the whole precursor without gaps """
    assert segments
    assert segments[0].start == 0
    assert segments[-1].end == length
    for previous, current in pairwise(segments):
        assert previous.end == current.start


def leader_tail(*leader: CleavageRule, **kwargs) -> LeaderTail:
    return LeaderTail(leader=leader, **kwargs)


@pytest.mark.parametrize("start, end", [(0, 1), (3, 10)])
def test_segment_valid(start, end):
    segment = Segment(CORE, start, end)
    assert (segment.start, segment.end) == (start, end)


@pytest.mark.parametrize("start, end", [(-1, 5), (5, 5), (6, 5)])
def test_segment_invalid(start, end):
    with pytest.raises(ValueError):
        Segment(CORE, start, end)


class TestLeader(unittest.TestCase):
    length = 30

    def find(self, core: LeaderTail, hits: list[Hit]) -> list[tuple[SegmentKind, int, int]]:
        segments = find_segments(core, self.length, hits)
        if segments:
            assert_tiles(segments, self.length)
        return layout(segments)

    def test_end_anchor(self):
        core = leader_tail(CleavageRule(LEADER_RE))
        assert self.find(core, [Hit(LEADER_RE, 5, 8)]) == [(LEADER, 0, 8), (CORE, 8, 30)]

    def test_start_anchor(self):
        core = leader_tail(CleavageRule(LEADER_RE, CleavageAnchor.START))
        assert self.find(core, [Hit(LEADER_RE, 5, 8)]) == [(LEADER, 0, 5), (CORE, 5, 30)]

    def test_offset(self):
        for anchor, offset, site in [
            (CleavageAnchor.END, 2, 10),
            (CleavageAnchor.END, -1, 7),
            (CleavageAnchor.START, 3, 8),
            (CleavageAnchor.START, -2, 3),
        ]:
            with self.subTest(anchor=anchor, offset=offset, site=site):
                core = leader_tail(CleavageRule(LEADER_RE, anchor, offset=offset))
                hits = [Hit(LEADER_RE, 5, 8)]
                assert self.find(core, hits) == [(LEADER, 0, site), (CORE, site, 30)]

    def test_initiator_methionine(self):
        # bottromycin style: the leader is only the initiator Met
        core = leader_tail(CleavageRule(LEADER_RE))
        assert self.find(core, [Hit(LEADER_RE, 0, 1)]) == [(LEADER, 0, 1), (CORE, 1, 30)]

    def test_rules_tried_in_order(self):
        core = leader_tail(CleavageRule(LEADER_RE), CleavageRule(OTHER_RE))
        # the first rule wins, even with a lower score
        hits = [Hit(OTHER_RE, 10, 12, raw_score=50.), Hit(LEADER_RE, 5, 8, raw_score=1.)]
        assert self.find(core, hits)[0] == (LEADER, 0, 8)

    def test_next_rule_if_no_hits(self):
        core = leader_tail(CleavageRule(LEADER_RE), CleavageRule(OTHER_RE))
        assert self.find(core, [Hit(OTHER_RE, 10, 12)])[0] == (LEADER, 0, 12)

    def test_next_rule_if_no_valid_site(self):
        core = leader_tail(CleavageRule(LEADER_RE, min_remaining=25), CleavageRule(OTHER_RE))
        hits = [Hit(LEADER_RE, 5, 8), Hit(OTHER_RE, 10, 12)]
        assert self.find(core, hits)[0] == (LEADER, 0, 12)

    def test_best_score_wins(self):
        core = leader_tail(CleavageRule(LEADER_RE))
        hits = [Hit(LEADER_RE, 2, 4, raw_score=1.), Hit(LEADER_RE, 10, 12, raw_score=5.),
                Hit(LEADER_RE, 15, 17, raw_score=3.)]
        assert self.find(core, hits)[0] == (LEADER, 0, 12)

    def test_tie_goes_to_earliest(self):
        for reverse in [False, True]:
            with self.subTest(reverse=reverse):
                core = leader_tail(CleavageRule(LEADER_RE))
                hits = [Hit(LEADER_RE, 5, 8), Hit(LEADER_RE, 10, 12), Hit(LEADER_RE, 15, 17)]
                if reverse:
                    hits.reverse()
                assert self.find(core, hits)[0] == (LEADER, 0, 8)

    def test_hits_of_other_requirements_ignored(self):
        core = leader_tail(CleavageRule(LEADER_RE), tail=(CleavageRule(TAIL_RE),))
        hits = [Hit(UNRELATED_RE, 3, 4, raw_score=10.), Hit(TAIL_RE, 6, 7, raw_score=10.),
                Hit(LEADER_RE, 10, 12)]
        assert self.find(core, hits)[0] == (LEADER, 0, 12)

    def test_only_unrelated_hits(self):
        core = leader_tail(CleavageRule(LEADER_RE))
        assert self.find(core, [Hit(UNRELATED_RE, 3, 4)]) == []

    def test_min_remaining(self):
        core = leader_tail(CleavageRule(LEADER_RE, min_remaining=10))
        # site 25 leaves only 5 residues, so the weaker hit is used
        hits = [Hit(LEADER_RE, 22, 25, raw_score=5.), Hit(LEADER_RE, 10, 12, raw_score=1.)]
        assert self.find(core, hits)[0] == (LEADER, 0, 12)
        # exactly at the limit is fine
        assert self.find(core, [Hit(LEADER_RE, 18, 20)])[0] == (LEADER, 0, 20)

    def test_max_remaining(self):
        core = leader_tail(CleavageRule(LEADER_RE, max_remaining=15))
        # site 5 leaves 25 residues, so the weaker hit is used
        hits = [Hit(LEADER_RE, 3, 5, raw_score=5.), Hit(LEADER_RE, 16, 18, raw_score=1.)]
        assert self.find(core, hits)[0] == (LEADER, 0, 18)
        # exactly at the limit is fine
        assert self.find(core, [Hit(LEADER_RE, 13, 15)])[0] == (LEADER, 0, 15)

    def test_no_valid_site(self):
        core = leader_tail(CleavageRule(LEADER_RE, max_remaining=15))
        assert self.find(core, [Hit(LEADER_RE, 3, 5)]) == []

    def test_leader_cannot_be_empty(self):
        core = leader_tail(CleavageRule(LEADER_RE, CleavageAnchor.START))
        assert self.find(core, [Hit(LEADER_RE, 0, 3)]) == []

    def test_core_cannot_be_empty(self):
        core = leader_tail(CleavageRule(LEADER_RE))
        assert self.find(core, [Hit(LEADER_RE, 26, 30)]) == []

    def test_offset_out_of_bounds(self):
        core = leader_tail(CleavageRule(LEADER_RE, offset=5))
        assert self.find(core, [Hit(LEADER_RE, 24, 26)]) == []
        core = leader_tail(CleavageRule(LEADER_RE, CleavageAnchor.START, offset=-5))
        assert self.find(core, [Hit(LEADER_RE, 3, 5)]) == []

    def test_no_hits(self):
        assert self.find(leader_tail(CleavageRule(LEADER_RE)), []) == []


class TestFallback(unittest.TestCase):
    length = 30

    def test_fallback_only(self):
        core = LeaderTail(fallback=LengthFallback(0.5))
        segments = find_segments(core, self.length, [])
        assert layout(segments) == [(LEADER, 0, 15), (CORE, 15, 30)]

    def test_fallback_offset(self):
        core = LeaderTail(fallback=LengthFallback(0.5, offset=-3))
        segments = find_segments(core, self.length, [])
        assert layout(segments) == [(LEADER, 0, 12), (CORE, 12, 30)]

    def test_fallback_not_used_if_rule_matches(self):
        core = leader_tail(CleavageRule(LEADER_RE), fallback=LengthFallback(0.5))
        segments = find_segments(core, self.length, [Hit(LEADER_RE, 5, 8)])
        assert layout(segments)[0] == (LEADER, 0, 8)

    def test_fallback_used_if_no_rule_matches(self):
        core = leader_tail(CleavageRule(LEADER_RE, max_remaining=15),
                           fallback=LengthFallback(0.5))
        segments = find_segments(core, self.length, [Hit(LEADER_RE, 3, 5)])
        assert layout(segments)[0] == (LEADER, 0, 15)

    def test_fallback_single_residue(self):
        # a single residue can't be split into a leader and a core
        for fraction in [0., 0.5, 1.]:
            with self.subTest(fraction=fraction):
                core = LeaderTail(fallback=LengthFallback(fraction))
                assert find_segments(core, 1, []) == []

    def test_fallback_two_residues(self):
        core = LeaderTail(fallback=LengthFallback(0.))
        assert layout(find_segments(core, 2, [])) == [(LEADER, 0, 1), (CORE, 1, 2)]

    def test_fallback_keeps_leader_and_core(self):
        for fraction, site in [(0., 1), (1., 29)]:
            with self.subTest(fraction=fraction, site=site):
                core = LeaderTail(fallback=LengthFallback(fraction))
                segments = find_segments(core, self.length, [])
                assert layout(segments) == [(LEADER, 0, site), (CORE, site, 30)]


class TestSnap(unittest.TestCase):
    length = 30

    def find(self, snap: SnapToMotif, hits: list[Hit],
             fallback: LengthFallback | None = None) -> list[tuple[SegmentKind, int, int]]:
        core = LeaderTail(leader=(CleavageRule(LEADER_RE),), fallback=fallback, snap=snap)
        segments = find_segments(core, self.length, hits)
        assert_tiles(segments, self.length)
        return layout(segments)

    def test_snap_within_limits(self):
        snap = SnapToMotif(SNAP_RE, min_remaining=10, max_remaining=25)
        hits = [Hit(LEADER_RE, 3, 5), Hit(SNAP_RE, 10, 12)]
        assert self.find(snap, hits) == [(LEADER, 0, 10), (CORE, 10, 30)]

    def test_snap_limits_inclusive(self):
        for snap_start, remaining in [(8, 22), (20, 10)]:
            with self.subTest(snap_start=snap_start, remaining=remaining):
                snap = SnapToMotif(SNAP_RE, min_remaining=10, max_remaining=22)
                hits = [Hit(LEADER_RE, 3, 5), Hit(SNAP_RE, snap_start, snap_start + 2)]
                assert self.length - snap_start == remaining
                assert self.find(snap, hits)[1] == (CORE, snap_start, 30)

    def test_snap_too_little_remaining(self):
        snap = SnapToMotif(SNAP_RE, min_remaining=10, max_remaining=25)
        hits = [Hit(LEADER_RE, 3, 5), Hit(SNAP_RE, 25, 27)]
        assert self.find(snap, hits) == [(LEADER, 0, 5), (CORE, 5, 30)]

    def test_snap_too_much_remaining(self):
        snap = SnapToMotif(SNAP_RE, min_remaining=5, max_remaining=15)
        hits = [Hit(LEADER_RE, 3, 5), Hit(SNAP_RE, 8, 10)]
        assert self.find(snap, hits) == [(LEADER, 0, 5), (CORE, 5, 30)]

    def test_snap_hit_before_site_ignored(self):
        snap = SnapToMotif(SNAP_RE, min_remaining=1, max_remaining=30)
        hits = [Hit(LEADER_RE, 8, 10), Hit(SNAP_RE, 3, 5)]
        assert self.find(snap, hits) == [(LEADER, 0, 10), (CORE, 10, 30)]

    def test_snap_hit_at_site(self):
        snap = SnapToMotif(SNAP_RE, min_remaining=1, max_remaining=30)
        hits = [Hit(LEADER_RE, 8, 10), Hit(SNAP_RE, 10, 12)]
        assert self.find(snap, hits) == [(LEADER, 0, 10), (CORE, 10, 30)]

    def test_snap_only_first_hit_considered(self):
        # the old thiopeptide behaviour: if the first motif after the site
        # doesn't fit, later ones aren't tried
        snap = SnapToMotif(SNAP_RE, min_remaining=10, max_remaining=20)
        hits = [Hit(LEADER_RE, 3, 5), Hit(SNAP_RE, 15, 17), Hit(SNAP_RE, 7, 9)]
        assert self.find(snap, hits) == [(LEADER, 0, 5), (CORE, 5, 30)]

    def test_snap_applies_to_fallback_site(self):
        snap = SnapToMotif(SNAP_RE, min_remaining=5, max_remaining=25)
        assert self.find(snap, [Hit(SNAP_RE, 18, 20)], fallback=LengthFallback(0.5)) == [
            (LEADER, 0, 18), (CORE, 18, 30)
        ]

    def test_no_snap_hits(self):
        snap = SnapToMotif(SNAP_RE, min_remaining=5, max_remaining=25)
        assert self.find(snap, [Hit(LEADER_RE, 3, 5)]) == [(LEADER, 0, 5), (CORE, 5, 30)]


class TestTail(unittest.TestCase):
    length = 30

    def find(self, hits: list[Hit], *tail: CleavageRule) -> list[tuple[SegmentKind, int, int]]:
        core = LeaderTail(leader=(CleavageRule(LEADER_RE),), tail=tail)
        segments = find_segments(core, self.length, hits)
        assert_tiles(segments, self.length)
        return layout(segments)

    def test_tail(self):
        hits = [Hit(LEADER_RE, 3, 5), Hit(TAIL_RE, 20, 22)]
        assert self.find(hits, CleavageRule(TAIL_RE, CleavageAnchor.START)) == [
            (LEADER, 0, 5), (CORE, 5, 20), (TAIL, 20, 30)
        ]

    def test_no_tail_site(self):
        assert self.find([Hit(LEADER_RE, 3, 5)], CleavageRule(TAIL_RE)) == [
            (LEADER, 0, 5), (CORE, 5, 30)
        ]

    def test_no_tail_rules(self):
        hits = [Hit(LEADER_RE, 3, 5), Hit(TAIL_RE, 20, 22)]
        assert self.find(hits) == [(LEADER, 0, 5), (CORE, 5, 30)]

    def test_tail_remaining_limits(self):
        # for tail rules, "remaining" is the length of the tail
        rule = CleavageRule(TAIL_RE, CleavageAnchor.START, min_remaining=5, max_remaining=10)
        hits = [Hit(LEADER_RE, 3, 5), Hit(TAIL_RE, 27, 28, raw_score=5.),
                Hit(TAIL_RE, 10, 12, raw_score=5.), Hit(TAIL_RE, 22, 24, raw_score=1.)]
        assert self.find(hits, rule)[-1] == (TAIL, 22, 30)

    def test_tail_not_before_core(self):
        hits = [Hit(LEADER_RE, 10, 12), Hit(TAIL_RE, 5, 7)]
        assert self.find(hits, CleavageRule(TAIL_RE, CleavageAnchor.START)) == [
            (LEADER, 0, 12), (CORE, 12, 30)
        ]

    def test_core_cannot_be_empty(self):
        hits = [Hit(LEADER_RE, 10, 12), Hit(TAIL_RE, 12, 14)]
        assert self.find(hits, CleavageRule(TAIL_RE, CleavageAnchor.START)) == [
            (LEADER, 0, 12), (CORE, 12, 30)
        ]

    def test_tail_cannot_be_empty(self):
        hits = [Hit(LEADER_RE, 3, 5), Hit(TAIL_RE, 27, 30)]
        assert self.find(hits, CleavageRule(TAIL_RE)) == [(LEADER, 0, 5), (CORE, 5, 30)]

    def test_tail_after_snapped_core_start(self):
        core = LeaderTail(leader=(CleavageRule(LEADER_RE),),
                          tail=(CleavageRule(TAIL_RE, CleavageAnchor.START),),
                          snap=SnapToMotif(SNAP_RE, min_remaining=1, max_remaining=30))
        # the tail hit is after the leader site, but before the snapped core start
        hits = [Hit(LEADER_RE, 3, 5), Hit(TAIL_RE, 8, 9), Hit(SNAP_RE, 10, 12)]
        segments = find_segments(core, self.length, hits)
        assert layout(segments) == [(LEADER, 0, 10), (CORE, 10, 30)]

    def test_tail_without_leader_site(self):
        hits = [Hit(TAIL_RE, 20, 22)]
        core = LeaderTail(leader=(CleavageRule(LEADER_RE),),
                          tail=(CleavageRule(TAIL_RE, CleavageAnchor.START),))
        assert find_segments(core, self.length, hits) == []


class TestMultiCore(unittest.TestCase):
    length = 40

    def find(self, hits: list[Hit], min_length: int = 1,
             max_length: int = 40) -> list[tuple[SegmentKind, int, int]]:
        core = MultiCore(start=START_RE, end=END_RE, min_length=min_length, max_length=max_length)
        segments = find_segments(core, self.length, hits)
        if segments:
            assert_tiles(segments, self.length)
        return layout(segments)

    def test_cores_with_spacer(self):
        hits = [Hit(START_RE, 2, 5), Hit(END_RE, 10, 13), Hit(START_RE, 15, 18),
                Hit(END_RE, 25, 28)]
        assert self.find(hits) == [
            (LEADER, 0, 5), (CORE, 5, 10), (SPACER, 10, 18), (CORE, 18, 25), (TAIL, 25, 40),
        ]

    def test_hit_order_irrelevant(self):
        hits = [Hit(START_RE, 2, 5), Hit(END_RE, 10, 13), Hit(START_RE, 15, 18),
                Hit(END_RE, 25, 28)]
        assert self.find(hits) == self.find(list(reversed(hits)))

    def test_core_ended_by_next_start(self):
        hits = [Hit(START_RE, 0, 3), Hit(START_RE, 10, 13), Hit(END_RE, 20, 22)]
        assert self.find(hits) == [
            (LEADER, 0, 3), (CORE, 3, 10), (SPACER, 10, 13), (CORE, 13, 20), (TAIL, 20, 40),
        ]

    def test_core_needs_an_end(self):
        hits = [Hit(START_RE, 2, 5), Hit(END_RE, 10, 13), Hit(START_RE, 15, 18)]
        assert self.find(hits) == [(LEADER, 0, 5), (CORE, 5, 10), (TAIL, 10, 40)]

    def test_out_of_range_cores_dropped(self):
        hits = [
            Hit(START_RE, 0, 2), Hit(END_RE, 4, 5),  # 2 long, too short
            Hit(START_RE, 6, 8), Hit(END_RE, 13, 14),  # 5 long
            Hit(START_RE, 15, 16), Hit(END_RE, 36, 37),  # 20 long, too long
        ]
        assert self.find(hits, min_length=3, max_length=10) == [
            (LEADER, 0, 8), (CORE, 8, 13), (TAIL, 13, 40),
        ]

    def test_length_limits_inclusive(self):
        hits = [Hit(START_RE, 0, 2), Hit(END_RE, 5, 6), Hit(START_RE, 10, 12), Hit(END_RE, 20, 21)]
        cores = [s for s in self.find(hits, min_length=3, max_length=8) if s[0] == CORE]
        assert cores == [(CORE, 2, 5), (CORE, 12, 20)]

    def test_all_cores_out_of_range(self):
        hits = [Hit(START_RE, 0, 2), Hit(END_RE, 4, 5)]
        assert self.find(hits, min_length=3) == []

    def test_no_start_hits(self):
        assert self.find([Hit(END_RE, 10, 13)]) == []

    def test_no_hits(self):
        assert self.find([]) == []

    def test_duplicate_hits_change_nothing(self):
        hits = [Hit(START_RE, 2, 5), Hit(END_RE, 10, 13)]
        assert self.find(hits + hits) == self.find(hits)

    def test_hits_of_other_requirements_ignored(self):
        hits = [Hit(START_RE, 2, 5), Hit(UNRELATED_RE, 7, 8), Hit(END_RE, 10, 13)]
        assert self.find(hits) == [(LEADER, 0, 5), (CORE, 5, 10), (TAIL, 10, 40)]

    def test_core_ending_at_precursor_end(self):
        # e.g. a zero-length end motif like "$", so there's no tail
        hits = [Hit(START_RE, 2, 5), Hit(END_RE, 39, 40)]
        assert self.find(hits) == [(LEADER, 0, 5), (CORE, 5, 39), (TAIL, 39, 40)]

    def test_last_core_at_precursor_end(self):
        hits = [Hit(START_RE, 2, 5), Hit(END_RE, 10, 13), Hit(START_RE, 15, 18),
                Hit(END_RE, 39, 40)]
        assert self.find(hits) == [
            (LEADER, 0, 5), (CORE, 5, 10), (SPACER, 10, 18), (CORE, 18, 39), (TAIL, 39, 40),
        ]

    def test_overlapping_starts_first_wins(self):
        # overlapping start motifs ending at different positions, with a shared end
        hits = [Hit(START_RE, 2, 6), Hit(START_RE, 3, 7), Hit(START_RE, 4, 8), Hit(END_RE, 20, 22)]
        assert self.find(hits) == [(LEADER, 0, 6), (CORE, 6, 20), (TAIL, 20, 40)]


def test_no_core():
    hits = [Hit(LEADER_RE, 3, 5), Hit(START_RE, 2, 5), Hit(END_RE, 10, 13)]
    assert find_segments(NoCore(), 30, hits) == []
