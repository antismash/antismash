# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Figure out which RiPP precursor candidates are real RiPP precursors. """

from collections.abc import Iterable

from antismash.common.secmet.record import Record
from antismash.modules.ripps.candidates import (
    Candidate,
    StopCodonPosition,
    gather_candidates,
    get_stop_location,
)
from antismash.modules.ripps.cleavage import SegmentKind, find_segments
from antismash.modules.ripps.evidence import Hit, gather_hits
from antismash.modules.ripps.results import Core, Precursor
from antismash.modules.ripps.scoring import Score, score_candidate
from antismash.modules.ripps.types import RiPPType


def find_precursors(record: Record, ripp_types: Iterable[RiPPType]) -> list[Precursor]:
    """ Find the best precursor peptides in the record for all passed RiPP types. """
    precursors: list[Precursor] = []

    for ripp_type in ripp_types:
        precursors.extend(_find_precursors_by_type(record, ripp_type))

    return resolve_conflicts(precursors)


def _find_precursors_by_type(record: Record, ripp_type: RiPPType) -> list[Precursor]:
    """ Find all precursors for a given RiPPType in the record. """
    precursors: list[Precursor] = []

    protoclusters = [p for p in record.get_protoclusters() if p.product in ripp_type.products]
    if not protoclusters:
        return precursors

    candidates = gather_candidates(record, protoclusters, ripp_type.constraints)
    hits = gather_hits(ripp_type.get_all_requirements(), [c.target for c in candidates])

    score_by_candidate: dict[Candidate, Score] = {}
    best_candidates: dict[StopCodonPosition, Candidate] = {}

    for candidate in candidates:
        score = score_candidate(
            ripp_type, hits.get(candidate.target.name, []), candidate.context)
        if not score.passes(ripp_type.threshold):
            continue
        score_by_candidate[candidate] = score
        if candidate.stop_location not in best_candidates:
            best_candidates[candidate.stop_location] = candidate
            continue
        other_candidate = best_candidates[candidate.stop_location]
        other_score = score_by_candidate[other_candidate]

        if score.total > other_score.total:
            best_candidates[candidate.stop_location] = candidate
        elif score.total == other_score.total:
            keep = max(candidate, other_candidate, key=lambda c: len(c.cds.translation))
            best_candidates[candidate.stop_location] = keep

    for candidate in best_candidates.values():
        precursor = _build_precursor(
            ripp_type, candidate, hits.get(candidate.target.name, []),
            score_by_candidate[candidate],
        )
        if precursor is not None:
            precursors.append(precursor)

    return precursors


def _build_precursor(
        ripp_type: RiPPType,
        candidate: Candidate,
        hits: list[Hit],
        score: Score,
) -> Precursor | None:
    segments = find_segments(
        ripp_type.core, len(candidate.cds.translation), hits)

    # No segments means we can't figure out how to cut out the core, keep everything.
    if not segments:
        return Precursor(
            candidate.cds,
            ripp_type,
            candidate.protoclusters,
            (),
            (),
            score,
            new_orf=candidate.new_orf,
        )

    cores: list[Core] = []
    for segment in segments:
        if segment.kind != SegmentKind.CORE:
            continue
        sequence = candidate.cds.translation[segment.start:segment.end]
        product = ripp_type.model.analyse(sequence, candidate.context)
        if product is None:
            continue
        cores.append(Core(segment, sequence, product))

    # if we had segments but no valid cores, don't create a precursor
    if not cores:
        return None

    return Precursor(
        candidate.cds,
        ripp_type,
        candidate.protoclusters,
        tuple(segments),
        tuple(cores),
        score,
        new_orf=candidate.new_orf,
    )


def resolve_conflicts(precursors: list[Precursor]) -> list[Precursor]:
    """ Only keep the highest scoing Precursor per shared stop codon. """
    best: dict[StopCodonPosition, float] = {}
    for precursor in precursors:
        key = get_stop_location(precursor.cds)
        best[key] = max(best.get(key, precursor.score.specific), precursor.score.specific)

    return [p for p in precursors if p.score.specific == best[get_stop_location(p.cds)]]
