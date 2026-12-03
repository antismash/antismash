# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Scoring RiPP precursor peptide candidates. """

import itertools
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from enum import StrEnum
from typing import Any, Self

from antismash.modules.ripps.types import (
    ContextScoring,
    GenomicContext,
    Hit,
    Requirement,
    Scoring,
)


class ContextScoreComponent(StrEnum):
    """ A component of the context scoring.

        We track this for logging purposes.
    """
    ADJACENT = "context:adjacent-to-anchor"
    NEAR = "context:near-anchor"
    FAR = "context:far-from-anchor"
    SAME_STRAND = "context:same-strand-as-anchor"
    ALTERNATIVE_START = "context:alternative-start-codon"


@dataclass(frozen=True)
class Score:
    """ Score of a precursor peptide candidate. """
    evidence: Mapping[str, float]
    context: Mapping[ContextScoreComponent, float]
    specific: float

    @property
    def total(self) -> float:
        """ Total score. """
        return sum(itertools.chain(self.evidence.values(), self.context.values()))

    @property
    def has_evidence(self) -> bool:
        """ Whether any requirement contributed positive evidence.
            Penalties (negative score requirements) alone don't count as precursor evidence.
        """
        return any(score > 0 for score in self.evidence.values())

    def passes(self, threshold: float) -> bool:
        """ Require positive precursor evidence and a total at or above the threshold. """
        return self.has_evidence and self.total >= threshold

    @classmethod
    def from_json(cls, json: dict[str, Any]) -> Self:
        """ Create a Score object from JSON data. """
        return cls(
            evidence=json["evidence"],
            context={
                ContextScoreComponent(component): score
                for component, score in json["context"].items()
            },
            specific=json["specific"],
        )

    def to_json(self) -> dict[str, Any]:
        """ Convert to JSON. """
        return {
            "evidence": dict(self.evidence),
            "context": {component.value: score for component, score in self.context.items()},
            "specific": self.specific,
            "total": self.total,
        }


def score_evidence(requirements: Sequence[Requirement], hits: Sequence[Hit]) -> dict[str, float]:
    """ Calculate the score of a precursor candidate based on the requirement hits """
    components: dict[str, float] = {}
    for requirement in requirements:
        if any(hit.requirement.id == requirement.id for hit in hits):
            components[requirement.id] = requirement.score

    return components


def score_context(
    scoring: ContextScoring,
    context: GenomicContext,
) -> dict[ContextScoreComponent, float]:
    """ Calculate the score of a precursor candidate based on its genomic context """
    context_scores: dict[ContextScoreComponent, float] = {}

    if context.start_codon != "ATG":
        context_scores[ContextScoreComponent.ALTERNATIVE_START] = scoring.alternative_start_score

    if context.same_strand_as_anchor:
        context_scores[ContextScoreComponent.SAME_STRAND] = scoring.same_strand_score

    if context.anchor_distance is None or context.anchor_distance > scoring.far_distance:
        context_scores[ContextScoreComponent.FAR] = scoring.far_score
        return context_scores

    if context.anchor_distance < scoring.near_distance:
        context_scores[ContextScoreComponent.NEAR] = scoring.near_score

    if context.anchor_distance < scoring.adjacent_distance:
        context_scores[ContextScoreComponent.ADJACENT] = scoring.adjacent_score

    return context_scores


def score_candidate(scoring: Scoring, hits: Sequence[Hit], context: GenomicContext) -> Score:
    """ Score a precursor candidate for a specific RiPP type given its requirement hits
        and genomic context.
    """
    evidence_scores = score_evidence(scoring.requirements, hits)

    context_scores: dict[ContextScoreComponent, float] = {}
    if scoring.context is not None:
        context_scores = score_context(scoring.context, context)

    generic_requirements = {req.id for req in scoring.requirements if req.generic}
    specific_score = sum(score for id_, score in evidence_scores.items()
                         if id_ not in generic_requirements)

    return Score(evidence_scores, context_scores, specific_score)
