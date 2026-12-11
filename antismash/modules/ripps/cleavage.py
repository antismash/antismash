# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Calculate RiPP precursor peptide cleavage """

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass
from enum import StrEnum, auto
from typing import Any, Self, assert_never

from antismash.modules.ripps.types import Hit
from antismash.modules.ripps.types import (
    CleavageAnchor,
    CleavageRule,
    CoreFinder,
    LeaderTail,
    MultiCore,
    NoCore,
)


class SegmentKind(StrEnum):
    """ Segments can be leader, core or tail peptides, or spacers. """
    LEADER = auto()
    CORE = auto()
    TAIL = auto()
    SPACER = auto()


@dataclass(frozen=True)
class Segment:
    """ A segment of a RiPP precursor peptide. """
    kind: SegmentKind
    start: int
    end: int

    def __post_init__(self) -> None:
        if self.start < 0 or self.end < 0:
            raise ValueError("Start and end must be non-negative.")
        if self.start >= self.end:
            raise ValueError("Start must be less than end.")

    @classmethod
    def from_json(cls, json: dict[str, Any]) -> Self:
        """ Create a Segment object from JSON data. """
        return cls(
            kind=SegmentKind(json["kind"]),
            start=json["start"],
            end=json["end"],
        )

    def to_json(self) -> dict[str, Any]:
        """ Convert the segment to a JSON-serializable dictionary. """
        return {
            "kind": self.kind.value,
            "start": self.start,
            "end": self.end,
        }


def find_segments(core: CoreFinder, length: int, hits: Sequence[Hit]) -> list[Segment]:
    """ Find peptide segments in a precursor using the provided requirement hits.

        Attributes:
            core: The core finder to use for segmenting the precursor.
            length: The length of the precursor peptide.
            hits: The requirement hits to use for finding segments.
        Returns:
            A list of segments found in the precursor peptide.
    """
    segments: list[Segment] = []
    match core:
        case LeaderTail():
            core_start = find_cleavage_site(
                core.leader, hits, lower=1, upper=length - 1, length=length)
            if core_start is None and core.fallback:
                # can't do the fallback math on a single-AA length
                if length < 2:
                    return []
                core_start = core.fallback.get_site_idx(length)
            if core_start is None:
                return []

            # no RiPP type that uses SnapToMotif has a tail so far, so using the full length is safe
            if core.snap:
                first = min((hit.start for hit in hits
                    if hit.requirement.id == core.snap.requirement.id and
                    hit.start >= core_start
                ), default=None)
                if first is not None and \
                        core.snap.min_remaining <= length - first <= core.snap.max_remaining:
                    core_start = first
            segments.append(Segment(SegmentKind.LEADER, 0, core_start))

            tail_blocked = core.tail_blocker is not None and any(
                hit.requirement.id == core.tail_blocker.id and
                hit.end == length for hit in hits
            )

            tail_start = find_cleavage_site(
                core.tail, hits, lower=core_start + 1, upper=length - 1, length=length)
            if tail_start is not None and not tail_blocked:
                segments.append(Segment(SegmentKind.CORE, core_start, tail_start))
                segments.append(Segment(SegmentKind.TAIL, tail_start, length))
            else:
                segments.append(Segment(SegmentKind.CORE, core_start, length))
            return segments
        case MultiCore():
            return find_multi_cores(core, length, hits)
        case NoCore():
            return []
        case _:
            assert_never(core)


@dataclass(frozen=True)
class CleavageSite:
    """ Type helper for find_cleavage_site """
    position: int
    score: float


def find_cleavage_site(
    rules: Sequence[CleavageRule],
    hits: Sequence[Hit],
    *,
    lower: int,
    upper: int,
    length: int,
) -> int | None:
    """ Find a cleavage site using the first rule with a valid hit.

        If a rule generates multiple hits, use the best scoring one, and if that ties as well, use
        the earliest hit.

        Arguments:
            rules: The cleavage rules to apply, in order of preference.
            hits: The hits to consider in the precursor, ordered by position.
            lower: The lower bound of the search space.
            upper: The upper bound of the search space.
            length: The length of the peptide sequence remaining for rules enforcing
                    minimum core lengths

        Returns:
            The position of the first residue after the cleavage, or None if no rule gave a result
    """
    for rule in rules:
        sites: list[CleavageSite] = []
        for hit in hits:
            # are we looking at a hit relevant for this cleavage rule?
            if hit.requirement.id != rule.requirement.id:
                continue
            site = (hit.start if rule.anchor == CleavageAnchor.START else hit.end) + rule.offset
            if not lower <= site <= upper or not rule.allows_cleavage(site, length):
                continue
            sites.append(CleavageSite(site, hit.raw_score))

        # the best site is the one with the highest score, or the earliest position on a tie
        if sites:
            return min(sites, key=lambda s: (-s.score, s.position)).position
    return None


def find_multi_cores(rule: MultiCore, length: int, hits: Sequence[Hit]) -> list[Segment]:
    """ Finds cores of a multi-core precursor.

        Each core starts right after a hit of a start requirement and ends right before the first
        following hit of either an end requirement or a new start requirement.

        Arguments:
            rule: The multi-core rule to use for finding cores.
            length: The length of the precursor peptide.
            hits: The requirement hits to use for finding cores.
    """
    cores: list[Segment] = []
    accepted: list[tuple[int, int]] = []

    starts = sorted({hit.end for hit in hits if hit.requirement.id == rule.start.id})
    boundaries = sorted({hit.start for hit in hits
        if hit.requirement.id in (rule.start.id, rule.end.id)})

    for start in starts:
        end = next((boundary for boundary in boundaries if boundary >= start), None)
        if end is not None and rule.min_length <= end - start <= rule.max_length:
            accepted.append((start, end))

    pos = 0
    for start, end in accepted:
        if start < pos:
            # skip the overlap
            continue
        if start > pos:
            if pos == 0:
                cores.append(Segment(SegmentKind.LEADER, pos, start))
            else:
                cores.append(Segment(SegmentKind.SPACER, pos, start))
        cores.append(Segment(SegmentKind.CORE, start, end))
        pos = end
    if not cores:
        return []

    if pos < length:
        cores.append(Segment(SegmentKind.TAIL, pos, length))
    return cores
