# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Get RiPP precursor candidates """

import itertools
from collections.abc import Sequence
from dataclasses import dataclass
from typing import Self

from antismash.common import all_orfs
from antismash.common.secmet import Record
from antismash.common.secmet.features import Protocluster
from antismash.common.secmet.features.cds_feature import CDSFeature

from .evidence import Target
from .types import (
    AnchorInfo,
    CandidateConstraints,
    DomainDistance,
    GenomicContext,
)


@dataclass(frozen=True, kw_only=True)
class StopCodonPosition:
    """ The position and strand of the stop codon for precursor candidate deduplication. """
    position: int
    strand: int

    def __post_init__(self) -> None:
        if self.position < 0:
            raise ValueError("Position must be non-negative")
        if self.strand not in (1, -1):
            raise ValueError("Strand must be 1 or -1")


@dataclass(frozen=True)
class Candidate:
    """ A RiPP precursor candidate. """
    cds: CDSFeature
    protoclusters: tuple[Protocluster, ...]
    record: Record
    new_orf: bool = False
    anchor: AnchorInfo | None = None

    @property
    def target(self) -> Target:
        """ A Target object for the requirements gathering. """
        return Target(
            name=self.cds.get_name(),
            translation=self.cds.translation,
            domains=frozenset(self.cds.sec_met.unique_domain_ids),
        )

    @property
    def context(self) -> GenomicContext:
        """ Extract the genomic context of the candidate. """

        domain_distances: list[DomainDistance] = []

        # if a Candidate has more than one protocluster, just iterating over protoclusters
        # would count the CDS twice, deduplicate.
        cdses = {cds.get_name(): cds for proto in self.protoclusters for cds in proto.cds_children}
        for cds in cdses.values():
            if not cds.sec_met or not cds.sec_met.unique_domain_ids:
                continue
            distance = self._calculate_distance(cds)
            for domain in cds.sec_met.unique_domain_ids:
                domain_distances.append(DomainDistance(name=domain, distance=distance))

        start_codon = str(self.cds.extract(self.record.seq)[:3])
        same_strand = None
        if self.anchor:
            same_strand = self.cds.strand == self.anchor.feature.strand

        return GenomicContext(
            domains=tuple(domain_distances),
            start_codon=start_codon,
            anchor_distance=self.anchor.distance if self.anchor else None,
            same_strand_as_anchor=same_strand,
        )

    @property
    def stop_location(self) -> StopCodonPosition:
        """ The strand- and circular-genome-aware stop codon position of the candidate. """
        return get_stop_location(self.cds)


    def merge(self, other: Self | None) -> Self:
        """ Create a new Candidate from two existing candidates. """
        if other is None:
            return self

        if self.cds.get_name() != other.cds.get_name():
            raise ValueError("Cannot merge candidates with different CDS features")
        if self.record != other.record:
            raise ValueError("Cannot merge candidates from different records")
        if self.new_orf != other.new_orf:
            raise ValueError("Cannot merge candidates with different new_orf values")

        merged_protos = sorted(set(self.protoclusters) | set(other.protoclusters),
            key=lambda p: p.get_protocluster_number())
        protoclusters = tuple(merged_protos)

        keep = self.anchor
        if other.anchor and other.anchor < self.anchor:
            keep = other.anchor

        return self.__class__(
            cds=self.cds,
            protoclusters=protoclusters,
            record=self.record,
            new_orf=self.new_orf,
            anchor=keep,
        )

    def _calculate_distance(self, cds: CDSFeature) -> int:
        """ Calculate the distance to the CDSFeature.

            If an anchor is available, calculate from there.
            If not, calculate from the precursor candidate.
        """
        if self.anchor:
            return self.record.get_distance_between_features(cds, self.anchor.feature)

        return self.record.get_distance_between_features(cds, self.cds)


def get_stop_location(cds: CDSFeature) -> StopCodonPosition:
    """ Get the strand- and circular-genome-aware stop codon position of a CDS feature. """
    last = cds.location.parts[-1]
    if cds.location.strand == 1:
        return StopCodonPosition(position=int(last.end), strand=1)
    return StopCodonPosition(position=int(last.start), strand=-1)


def gather_candidates(
        record: Record,
        protoclusters: Sequence[Protocluster],
        constraints: CandidateConstraints,
) -> list[Candidate]:
    """ Find all precursor candidates for a given set of constraints.

    This is looking at both existing CDS features and new ORFs.
    """
    candidates: dict[str, Candidate] = {}
    for protocluster in protoclusters:
        anchors = find_anchors(protocluster.cds_children, constraints.anchor_domains)

        new_orfs: dict[str, CDSFeature] = {}
        for orf in all_orfs.find_all_orfs(
            record, protocluster, min_length=constraints.min_length * 3
        ):
            for trimmed in all_orfs.get_all_trimmed_orfs(
                orf, record,
                min_length=constraints.min_length * 3,
                max_length=(constraints.max_length + 1) * 3,
            ):
                new_orfs[trimmed.get_name()] = trimmed

        for cds in itertools.chain(protocluster.cds_children, new_orfs.values()):
            if cds.get_name() in anchors:
                continue

            validation = constraints.is_valid_candidate(
                cds, anchors.values(), record.get_distance_between_features)

            if not validation:
                continue

            candidates[cds.get_name()] = Candidate(
                cds, (protocluster, ), record,
                anchor=validation.anchor_info,
                new_orf=cds.get_name() in new_orfs,
            ).merge(candidates.get(cds.get_name()))

    return list(candidates.values())


def find_anchors(
    area: Sequence[CDSFeature],
    domains: frozenset[str],
) -> dict[str, CDSFeature]:
    """ Find all CDS features containing the given domains.

        Arguments:
            area: The list of CDS features to search.
            domains: A set of domain IDs to look for.
        Returns:
            CDS features that contain any of the given domains.
    """
    return {cds.get_name(): cds for cds in area
        if cds.sec_met and domains.intersection(cds.sec_met.unique_domain_ids)}
