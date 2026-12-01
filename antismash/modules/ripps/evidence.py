# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Find RiPP precursor requirement hits in sequences. """

import re
from collections import defaultdict
from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from typing import assert_never

from antismash.common import subprocessing
from antismash.modules.ripps.types._base import (
    AnyRequirement,
    DynamicRequirement,
    HMMEngine,
    ProfileRequirement,
    RegexMatchRegion,
    RegexRequirement,
    get_hmm_engine,
)


@dataclass(frozen=True)
class Target:
    """ A CDS or new ORF to investigate for RiPP precursor peptide hints """
    name: str
    translation: str
    domains: frozenset[str]


@dataclass(frozen=True)
class Hit:
    """ A requirement hit against a sequence """
    requirement: AnyRequirement
    start: int
    end: int
    score: float

    def __post_init__(self) -> None:
        if self.start < 0:
            raise ValueError(f"Hit start must be non-negative, got {self.start}")
        if self.start > self.end:
            raise ValueError(f"Hit start must be <= end, got {self.start} > {self.end}")


def find_hits(requirement: AnyRequirement, targets: Sequence[Target]) -> dict[str, list[Hit]]:
    """ Find the hits for a single requirement. """

    if not targets:
        return {}

    match requirement:
        case DynamicRequirement():
            hits = find_dynamic_hits(requirement, targets)
        case ProfileRequirement():
            hits = find_profile_hits(requirement, targets)
        case RegexRequirement():
            hits = find_regex_hits(requirement, targets)
        case _:
            assert_never(requirement)

    # don't return a defaultdict and hide key errors
    return dict(hits)


def find_dynamic_hits(requirement: DynamicRequirement, targets: Sequence[Target]) -> \
        dict[str, list[Hit]]:
    """ Find hits for a domain requirement. """
    hits: dict[str, list[Hit]] = defaultdict(list)
    for target in targets:
        coordinates = requirement.callback(target.translation)
        if coordinates is not None:
            start, end = coordinates
            hit = Hit(
                requirement=requirement,
                start=start,
                end=end,
                score=requirement.score,
            )
            hits[target.name].append(hit)

    return hits


def find_profile_hits(requirement: ProfileRequirement, targets: Sequence[Target]) -> \
        dict[str, list[Hit]]:
    """ Find hits for a profile requirement """
    hits: defaultdict[str, list[Hit]] = defaultdict(list)

    assert targets, "No targets provided to find_profile_hits"
    identifiers = dict(enumerate(targets))
    fasta = "\n".join(f">{i}\n{t.translation}" for i, t in identifiers.items())
    threshold = str(requirement.threshold)

    engine = get_hmm_engine(requirement.profile)
    match engine:
        case HMMEngine.HMMER2:
            query_results = _find_hmmer2_hits(str(requirement.profile), fasta, threshold)
        case HMMEngine.HMMER3:
            query_results = _find_hmmer3_hits(str(requirement.profile), fasta, threshold)
        case _:
            assert_never(engine)

    for result in query_results:
        for hit in result.hits:
            for hsp in hit:
                if hsp.bitscore >= requirement.threshold:
                    hits[identifiers[int(result.id)].name].append(
                        Hit(
                            requirement=requirement,
                            start=hsp.query_start,
                            end=hsp.query_end,
                            score=hsp.bitscore,
                        )
                    )
    return hits


def _find_hmmer2_hits(profile: str, fasta: str, threshold: str) -> list[subprocessing.QueryResult]:
    return subprocessing.run_hmmpfam2(profile, fasta, extra_args=["-T", threshold])


def _find_hmmer3_hits(profile: str, fasta: str, threshold: str) -> list[subprocessing.QueryResult]:
    opts = ["-T", threshold, "--domT", threshold]
    return subprocessing.run_hmmscan(profile, fasta, opts=opts)


def find_regex_hits(requirement: RegexRequirement, targets: Sequence[Target]) -> dict[str, list[Hit]]:
    """ Find hits for a regex requirement. """
    hits: dict[str, list[Hit]] = defaultdict(list)

    compiled = re.compile(requirement.pattern)

    for target in targets:
        offset = 0
        match requirement.region:
            case RegexMatchRegion.FULL:
                sequence = target.translation
            case RegexMatchRegion.N_TERMINAL:
                sequence = target.translation[:len(target.translation) // 2]
            case RegexMatchRegion.C_TERMINAL:
                offset = len(target.translation) // 2
                sequence = target.translation[offset:]
            case _:
                assert_never(requirement.region)

        pos = 0
        while (match := compiled.search(sequence, pos)) and pos <= len(sequence):
            hit = Hit(
                requirement=requirement,
                start=match.start() + offset,
                end=match.end() + offset,
                score=requirement.score,
            )
            hits[target.name].append(hit)
            pos = match.start() + 1

    return hits


def gather_hits(
    requirements: Iterable[AnyRequirement],
    targets: Sequence[Target],
) -> dict[str, list[Hit]]:
    """ Find all requirement hits for the given targets. """
    hits: dict[str, list[Hit]] = defaultdict(list)

    unique_targets = {t.name for t in targets}
    if len(unique_targets) != len(targets):
        raise ValueError(f"Duplicate target names found: {len(unique_targets)} unique names "
                         f"but {len(targets)} targets provided")

    for requirement in requirements:
        requirement_hits = find_hits(requirement, targets)
        for name, name_hits in requirement_hits.items():
            hits[name].extend(name_hits)

    return {
        name: sorted(name_hits, key=lambda h: (h.start, h.end))
        for name, name_hits in hits.items() if name_hits
    }
