# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" The building blocks for defining a RiPP type. """

from __future__ import annotations

import re
from abc import ABC, abstractmethod
from collections import defaultdict
from collections.abc import Callable, Collection, Sequence
from dataclasses import dataclass, field
from enum import StrEnum, auto
from pathlib import Path
from typing import Any, assert_never

from antismash.common import subprocessing
from antismash.common.hmmer import ensure_database_pressed
from antismash.common.secmet import CDSFeature
from antismash.modules.ripps.chemistry import AMINO_ACIDS

from ._product import ProductModel


def get_data_path(*parts: Path | str) -> Path:
    """ Returns the path to the data directory for the RiPPs module """
    return Path(__file__).parent.parent / "data" / Path(*parts)


class HMMEngine(StrEnum):
    """ The HMM engine to use for profile searches """
    HMMER2 = auto()
    HMMER3 = auto()


def get_hmm_engine(profile: Path) -> HMMEngine:
    """ Returns the HMM engine to use for a profile """
    with profile.open("r", encoding="utf-8") as handle:
        header = handle.readline()
    return HMMEngine(header[:6].lower())


@dataclass(frozen=True)
class AnchorInfo:
    """ Information about the anchor CDSFeature """
    feature: CDSFeature
    distance: int

    def __post_init__(self) -> None:
        if self.distance < 0:
            raise ValueError(f"distance must be >= 0, got {self.distance}")

    def __lt__(self, other: Any) -> bool:
        if other is None:
            return True
        if not isinstance(other, AnchorInfo):
            raise TypeError(f"Cannot compare AnchorInfo to {type(other)}")
        return self.distance < other.distance


@dataclass(frozen=True, kw_only=True)
class CandidateValidation:
    """ Helper data structure for CandidateConstraints.is_valid_candidate. """
    valid: bool
    anchor_info: AnchorInfo | None = None

    def __bool__(self) -> bool:
        return self.valid


@dataclass(frozen=True)
class CandidateConstraints:
    """ Constraints on the properties of a candidate precursor peptide for a RiPP type.

    Attributes:
        min_length: The minimum length of a candidate precursor peptide.
        max_length: The maximum length of a candidate precursor peptide.
        anchor_domains: Profile names of the core enzyme domains that a candidate
                        must be in proximity to in order to be considered a candidate.
        max_distance_to_anchor: The maximum distance a candidate can be from an anchor domain.
        unanchored_candidate_domains: Domains that allow a CDS to be a candidate
                                      when the protocluster has no anchor.
    """
    min_length: int
    max_length: int
    anchor_domains: frozenset[str] = frozenset()
    max_distance_to_anchor: int = 10_000
    unanchored_candidate_domains: frozenset[str] = frozenset()

    def is_valid_candidate(
        self,
        cds: CDSFeature,
        anchors: Collection[CDSFeature],
        distance_callback: Callable[[CDSFeature, CDSFeature], int],
    ) -> CandidateValidation:
        """ Check if a candidate CDS fulfills all of the constraints. """
        if not self.min_length <= len(cds.translation) <= self.max_length:
            return CandidateValidation(valid=False)

        if not self.anchor_domains:
            return CandidateValidation(valid=True)

        if not anchors:
            return CandidateValidation(
                valid=bool(self.unanchored_candidate_domains.intersection(cds.sec_met.unique_domain_ids)),
            )

        info = find_closest_anchor(cds, anchors, distance_callback)
        if info.distance > self.max_distance_to_anchor:
            return CandidateValidation(valid=False)

        return CandidateValidation(valid=True, anchor_info=info)

    def validate(self) -> list[str]:
        """ Validates the candidate constraints and returns a list of errors. """
        errors: list[str] = []
        if self.min_length < 1:
            errors.append(f"min_length must be >= 1, got {self.min_length}")
        if self.max_length < self.min_length:
            errors.append(
                f"max_length ({self.max_length}) must be >= min_length ({self.min_length})"
            )
        if self.max_distance_to_anchor < 0:
            errors.append(
                f"max_distance_to_anchor must be >= 0, got {self.max_distance_to_anchor}"
            )
        return errors


def find_closest_anchor(
    cds: CDSFeature,
    anchors: Collection[CDSFeature],
    distance_callback: Callable[[CDSFeature, CDSFeature], int]
) -> AnchorInfo:
    """ Find the closest anchor CDS to a given CDS.

    Arguments:
        cds: The CDS feature to find the closest anchor to.
        anchors: An iterable of anchor CDS features.
    Returns:
        The closest anchor CDS feature and the distance to it.
    """
    if not anchors:
        raise ValueError("No anchors provided!")

    anchor_distances = (AnchorInfo(a, distance_callback(cds, a)) for a in anchors)
    return min(anchor_distances)


@dataclass(frozen=True)
class Target:
    """ A CDS or new ORF to investigate for RiPP precursor peptide hints """
    name: str
    translation: str
    domains: frozenset[str]


@dataclass(frozen=True)
class Hit:
    """ A requirement hit against a sequence.

    Attributes:
        requirement: The requirement that was hit.
        start: The start index of the hit in the sequence.
        end: The end index of the hit in the sequence.
        raw_score: The bitscore for a profile hit, the requirement score otherwise.
    """
    requirement: Requirement
    start: int
    end: int
    raw_score: float

    def __post_init__(self) -> None:
        if self.start < 0:
            raise ValueError(f"Hit start must be non-negative, got {self.start}")
        if self.start > self.end:
            raise ValueError(f"Hit start must be <= end, got {self.start} > {self.end}")


@dataclass(frozen=True)
class Requirement(ABC):
    """ The base class for a requirement for a candidate precursor peptide for a RiPP type.

    Attributes:
        id: The unique identifier for the requirement.
        score: The score given for a requirement hit, can be 0 if the requirement is used for
               cleavage site detection rather than scoring.
        generic: Whether the requirement is a generic requirement that can found in multiple
                 RiPP types, so can't be used to tell types apart.
    """
    id: str
    score: float = field(default=0.0, kw_only=True)
    generic: bool = field(default=False, kw_only=True)

    def prepare_data(self, *, logging_only: bool = False) -> list[str]:  # pylint: disable=unused-argument
        """ Prepares any data needed for the requirement and returns a list of warnings. """
        return []

    def validate(self) -> list[str]:
        """ Validates the requirement and returns a list of errors. """
        errors: list[str] = []
        if re.fullmatch(r"[a-z][a-z0-9-]*", self.id) is None:
            errors.append(f"id must be lowercase alphanumeric with dashes, got {self.id}")
        return errors

    def validate_scoring(self) -> list[str]:
        """ Validates the scoring parameters and returns a list of errors. """
        errors = []
        if self.score <= 0:
            errors.append(f"score must be > 0, got {self.score}")

        return errors

    def find_hits(self, targets: Sequence[Target]) -> dict[str, list[Hit]]:
        """ Find hits for the requirement in a list of targets.

        Arguments:
            targets: A list of targets to search for hits in.
        Returns:
            A dictionary mapping target names to lists of hits.
        """
        if not targets:
            return {}

        # downstream implementations use defaultdict, avoid quietly discarding KeyErrors
        return dict(self._find_hits(targets))

    @abstractmethod
    def _find_hits(self, targets: Sequence[Target]) -> dict[str, list[Hit]]:
        """ Find hits for the requirement in a list of targets.

        Arguments:
            targets: A list of targets to search for hits in.
        Returns:
            A dictionary mapping target names to lists of hits.
        """
        raise NotImplementedError


@dataclass(frozen=True)
class ProfileRequirement(Requirement):
    """ A requirement for a profile to be present in a candidate precursor peptide for a RiPP type.

    Attributes:
        profile: The path to the profile.
        threshold: The minimum bitscore for a hit to count.
    """
    profile: Path
    threshold: float

    def prepare_data(self, *, logging_only: bool = False) -> list[str]:
        """ Make sure the profile exists and is pressed. """
        errors: list[str] = []
        try:
            # only hmmer3 models need pressing
            if get_hmm_engine(self.profile) == HMMEngine.HMMER3:
                errors += ensure_database_pressed(str(self.profile), return_not_raise=logging_only)
        except (OSError, ValueError) as err:
            errors.append(f"failed to read profile {self.profile}: {err}")
            if not logging_only:
                raise
        return errors

    def validate(self) -> list[str]:
        errors = super().validate()

        if not (self.profile.exists() and self.profile.is_file()):
            errors.append(f"profile {self.profile} does not exist or is no file")
            return errors

        try:
            engine = get_hmm_engine(self.profile)
        except (OSError, ValueError) as err:
            errors.append(f"failed to read profile {self.profile}: {err}")
            return errors

        if engine == HMMEngine.HMMER3 and self.threshold < 0:
            errors.append(f"threshold must be >= 0 for HMMER3 profiles, got {self.threshold}")

        return errors

    def _find_hits(self, targets: Sequence[Target]) -> dict[str, list[Hit]]:
        hits: defaultdict[str, list[Hit]] = defaultdict(list)

        assert targets
        identifiers = dict(enumerate(targets))
        fasta = "\n".join(f">{i}\n{t.translation}" for i, t in identifiers.items())
        threshold = str(self.threshold)

        engine = get_hmm_engine(self.profile)
        match engine:
            case HMMEngine.HMMER2:
                query_results = _find_hmmer2_hits(str(self.profile), fasta, threshold)
            case HMMEngine.HMMER3:
                query_results = _find_hmmer3_hits(str(self.profile), fasta, threshold)
            case _:
                assert_never(engine)

        for result in query_results:
            for hit in result.hits:
                for hsp in hit:
                    if hsp.bitscore >= self.threshold:
                        hits[identifiers[int(result.id)].name].append(
                            Hit(
                                requirement=self,
                                start=hsp.query_start,
                                end=hsp.query_end,
                                raw_score=hsp.bitscore,
                            )
                        )
        return hits


def _find_hmmer2_hits(profile: str, fasta: str, threshold: str) -> list[subprocessing.QueryResult]:
    return subprocessing.run_hmmpfam2(profile, fasta, extra_args=["-T", threshold])


def _find_hmmer3_hits(profile: str, fasta: str, threshold: str) -> list[subprocessing.QueryResult]:
    opts = ["-T", threshold, "--domT", threshold]
    return subprocessing.run_hmmscan(profile, fasta, opts=opts)


class RegexMatchRegion(StrEnum):
    """ The region of a candidate precursor peptide to search for a regex match. """
    FULL = auto()
    N_TERMINAL = auto()
    C_TERMINAL = auto()


@dataclass(frozen=True)
class RegexRequirement(Requirement):
    """ A requirement for a regular expression match.

    Attributes:
        pattern: The regular expression pattern to match.
        region: The region of the candidate precursor peptide to search for a match.
    """
    pattern: str
    region: RegexMatchRegion = RegexMatchRegion.FULL

    def validate(self) -> list[str]:
        errors = super().validate()
        try:
            # this used to be a public function in 3.10, but is now private...
            min_width, _ = re._parser.parse(self.pattern).getwidth()  # type: ignore[attr-defined]  # pylint: disable=protected-access
        except re.error as err:
            errors.append(f"invalid regex pattern {self.pattern}: {err}")
        else:
            if min_width == 0:
                errors.append(f"regex pattern {self.pattern} can match an empty sequence")

        return errors

    def _find_hits(self, targets: Sequence[Target]) -> dict[str, list[Hit]]:
        hits: dict[str, list[Hit]] = defaultdict(list)

        compiled = re.compile(self.pattern)

        for target in targets:
            offset = 0
            match self.region:
                case RegexMatchRegion.FULL:
                    sequence = target.translation
                case RegexMatchRegion.N_TERMINAL:
                    sequence = target.translation[:len(target.translation) // 2]
                case RegexMatchRegion.C_TERMINAL:
                    offset = len(target.translation) // 2
                    sequence = target.translation[offset:]
                case _:
                    assert_never(self.region)

            pos = 0
            while (match := compiled.search(sequence, pos)) and pos <= len(sequence):
                hit = Hit(
                    requirement=self,
                    start=match.start() + offset,
                    end=match.end() + offset,
                    raw_score=self.score,
                )
                hits[target.name].append(hit)
                pos = match.start() + 1

        return hits


@dataclass(frozen=True)
class DynamicRequirement(Requirement):
    """ A requirement that can run a callback function on the core, returning start/end coordinates.

    Attributes:
        callback: A function that takes the core and returns hit coordinates (or None)
    """
    callback: Callable[[str], tuple[int, int] | None]

    def _find_hits(self, targets: Sequence[Target]) -> dict[str, list[Hit]]:
        hits: dict[str, list[Hit]] = defaultdict(list)
        for target in targets:
            coordinates = self.callback(target.translation)
            if coordinates is not None:
                start, end = coordinates
                hit = Hit(
                    requirement=self,
                    start=start,
                    end=end,
                    raw_score=self.score,
                )
                hits[target.name].append(hit)

        return hits


class CleavageAnchor(StrEnum):
    """ Which end of the requirements match the cleavage site is relative to."""
    START = auto()
    END = auto()


@dataclass(frozen=True)
class CleavageRule:
    """ Rule for locating cleavage sites from a requirements match in candidate precursor peptides

    For rules covering tail cleavage, "remaining" refers to the number of amino acids in the tail,
    not the core.

    Attributes:
        requirement: The requirement that must be met for the cleavage rule to apply.
        anchor: Is the cleavage site at the start or end of the requirement match.
        offset: The offset from the anchor point to the cleavage site.
        min_remaining: The minimum number of amino acids that must remain after the cleavage site.
        max_remaining: The maximum number of amino acids that can remain after the cleavage site,
                       or None if there is no limit.
    """
    requirement: Requirement
    anchor: CleavageAnchor = CleavageAnchor.END
    offset: int = 0
    min_remaining: int = 0
    max_remaining: int | None = None

    def allows_cleavage(self, site: int, length: int) -> bool:
        """ Check if the rule allows a cleavage site a the given position.

        Arguments:
            site: The index of the first residue after the cleavage.
            length: The length of the full precursor peptide sequence.
        """
        remaining = length - site
        if remaining < self.min_remaining:
            return False
        return self.max_remaining is None or remaining <= self.max_remaining

    def validate(self) -> list[str]:
        """ Validates the cleavage rule and returns a list of errors. """
        errors: list[str] = []
        if self.min_remaining < 0:
            errors.append(f"min_remaining must be >= 0, got {self.min_remaining}")
        if self.max_remaining is not None and self.max_remaining < max(1, self.min_remaining):
            errors.append(
                f"max_remaining must be >= {max(1, self.min_remaining)}, "
                f"got {self.max_remaining}"
            )
        return errors


@dataclass(frozen=True)
class LengthFallback:
    """ A best guess fallback for the leader peptide length when no cleavage site can be found.

    Attributes:
        fraction: The fraction of the precursor peptide length to use as the leader length.
        offset: An offset to add to the core length after applying the fraction.
    """
    fraction: float
    offset: int = 0

    def get_site_idx(self, length: int) -> int:
        """ Returns the index of the first residue after the cleavage site. """
        leader_length = int(length * self.fraction) + self.offset
        return max(1, min(length - 1, leader_length))

    def validate(self) -> list[str]:
        """ Validates the length fallback and returns a list of errors. """
        errors: list[str] = []
        if not 0 <= self.fraction <= 1:
            errors.append(f"fraction must be between 0 and 1, got {self.fraction}")
        return errors


@dataclass(frozen=True)
class SnapToMotif:
    """ Adjust start of the core to a conserved motif if that leaves enough amino acids in the core

    Attributes:
        requirement: The requirement that must be met for the snap to motif rule to apply.
        min_remaining: The minimum number of amino acids that must remain after the snap to motif.
        max_remaining: The maximum number of amino acids that can remain after the snap to motif.
    """
    requirement: Requirement
    min_remaining: int
    max_remaining: int

    def validate(self) -> list[str]:
        """ Validates the snap to motif rule and returns a list of errors. """
        errors: list[str] = []
        if self.min_remaining <= 0:
            errors.append(f"min_remaining must be >= 1, got {self.min_remaining}")
        if self.max_remaining < 0:
            errors.append(f"max_remaining must be >= 0, got {self.max_remaining}")
        if self.min_remaining > self.max_remaining:
            errors.append(
                f"min_remaining ({self.min_remaining}) must be "
                f"<= max_remaining ({self.max_remaining})"
            )
        return errors


@dataclass(frozen=True, kw_only=True)
class LeaderTail:
    """ Rules on how to find the leader and tail regions of a precursor peptide.

    At least one leader or fallback rule must be provided.
    So far, all "leaderless" RiPPs at least have a starting Methionine that gets cleaved off.

    Attributes:
        leader: A tuple of cleavage rules for the leader region.
        tail: A tuple of cleavage rules for the tail region.
        tail_blocker: A regex requirement that can block the creation of a tail.
        fallback: A fallback for the core length if no cleavage site can be found.
        snap: A rule for snapping the start of the core to a conserved motif.
    """
    leader: tuple[CleavageRule, ...] = ()
    tail: tuple[CleavageRule, ...] = ()
    tail_blocker: RegexRequirement | None = None
    fallback: LengthFallback | None = None
    snap: SnapToMotif | None = None

    def validate(self) -> list[str]:
        """ Validates the leader and tail rules and returns a list of errors. """
        errors: list[str] = []
        if not self.leader and self.fallback is None:
            errors.append("At least one leader rule or a fallback must be provided.")
        for rule in self.leader:
            errors.extend(_prefixed(f"leader rule {rule.requirement.id}", rule.validate()))
        for rule in self.tail:
            errors.extend(_prefixed(f"tail rule {rule.requirement.id}", rule.validate()))
        if self.tail_blocker is not None:
            errors.extend(_prefixed(f"tail blocker {self.tail_blocker.id}",
                                    self.tail_blocker.validate()))
        if self.fallback is not None:
            errors.extend(self.fallback.validate())
        if self.snap is not None:
            errors.extend(self.snap.validate())

        return errors


@dataclass(frozen=True)
class MultiCore:
    """ Handle precursor peptides with multiple cores.

    Examples include cyanobactins and fungal RiPPs.

    Attributes:
        start: The requirement that must be met for the start of a core.
        end: The requirement that must be met for the end of a core.
        min_length: The minimum length of a core.
        max_length: The maximum length of a core.
    """
    start: Requirement
    end: Requirement
    min_length: int
    max_length: int

    def validate(self) -> list[str]:
        """ Validates the multi-core rules and returns a list of errors. """
        errors: list[str] = []
        if self.min_length < 1:
            errors.append(f"min_length must be >= 1, got {self.min_length}")
        if self.max_length < self.min_length:
            errors.append(
                f"max_length ({self.max_length}) must be >= min_length ({self.min_length})")
        return errors


@dataclass(frozen=True)
class NoCore:
    """ Mark that no core detection rule exists for this RiPP type"""

    def validate(self) -> list[str]:
        """ Validates the no-core rule and returns a list of errors. """
        return []


# collect all the core detection rules into a single type for type checking
CoreFinder = LeaderTail | MultiCore | NoCore


@dataclass(frozen=True, kw_only=True)
class ContextScoring:  # pylint: disable=too-many-instance-attributes  # sod off, pylint
    """ Rules for setting distances between the core and anchor domains and associated scores.

    Attributes:
        far_distance: The distance in base pairs for a "far" anchor domain.
        near_distance: The distance in base pairs for a "near" anchor domain.
        adjacent_distance: The distance in base pairs for an "adjacent" anchor domain.
        far_score: The score for a "far" anchor domain.
        near_score: The score for a "near" anchor domain.
        adjacent_score: The score for an "adjacent" anchor domain.
        same_strand_score: The score for an anchor domain on the same strand as the core.
        alternative_start_score: The score for a core peptide using an alternative start codon
    """
    # Distances in base pairs
    far_distance: int = 1000
    near_distance: int = 500
    adjacent_distance: int = 150

    # scores
    far_score: float = -2.0
    near_score: float = 1.0
    adjacent_score: float = 1.0
    same_strand_score: float = 0.0
    alternative_start_score: float = 0.0

    def validate(self) -> list[str]:
        """ Validates the context scoring rules and returns a list of errors. """
        errors: list[str] = []
        if self.far_distance < 0:
            errors.append(f"far_distance must be >= 0, got {self.far_distance}")
        if self.near_distance < 0:
            errors.append(f"near_distance must be >= 0, got {self.near_distance}")
        if self.adjacent_distance < 0:
            errors.append(f"adjacent_distance must be >= 0, got {self.adjacent_distance}")
        if self.far_distance < self.near_distance:
            errors.append(
                f"far_distance ({self.far_distance}) must be >= "
                f"near_distance ({self.near_distance})"
            )
        if self.near_distance < self.adjacent_distance:
            errors.append(
                f"near_distance ({self.near_distance}) must be >= "
                f"adjacent_distance ({self.adjacent_distance})"
            )
        return errors


@dataclass(frozen=True)
class Scoring:
    """ All the information for scoring a RiPP candidate.

    Attributes:
        requirements: A tuple of all the requirements for the RiPP type.
        threshold: The minimum score for a candidate to be considered a hit.
        context: Optional context scoring rules for the RiPP type.
    """
    requirements: tuple[Requirement, ...]
    threshold: float
    context: ContextScoring | None = None

    def validate(self) -> list[str]:
        """ Validates the scoring rules and returns a list of errors. """
        errors: list[str] = []
        if self.threshold <= 0:
            errors.append(f"threshold must be > 0, got {self.threshold}")
        if not self.requirements:
            errors.append("at least one requirement must be provided")
        specific_found = False
        for requirement in self.requirements:
            if not requirement.generic:
                specific_found = True
            errors.extend(_prefixed(
                f"requirement {requirement.id}", requirement.validate_scoring()))
        if not specific_found:
            errors.append("at least one specific requirement must be provided")
        if self.context is not None:
            errors.extend(_prefixed("context", self.context.validate()))
        return errors


@dataclass(frozen=True)
class Substitution:
    """ A residue substituion in a RiPP.

    e.g. S -> Dha in lanthipeptides

    Attributes:
        residue: The character representing the residue.
        display: The display string for the substitution.
        label: The label for the substitution.
    """
    residue: str
    display: str
    label: str

    def validate(self) -> list[str]:
        """ Validates the substitution and returns a list of errors. """
        errors: list[str] = []
        if len(self.residue) != 1:
            errors.append(f"residue must be a single character, got {self.residue}")
        elif self.residue not in AMINO_ACIDS:
            errors.append(f"residue must be one of {AMINO_ACIDS}, got {self.residue}")
        if not self.display:
            errors.append("display must be non-empty")
        if not self.label:
            errors.append("label must be non-empty")
        return errors


@dataclass(frozen=True)
class AlternativeView:
    """ Configure an alternative view for RiPP outputs.

    e.g. "Core with dehydrations" in lanthipeptides

    Attributes:
        label: The label for the alternative view.
        substitutions: A tuple of substitutions for the alternative view.
    """
    label: str
    substitutions: tuple[Substitution, ...]

    def validate(self) -> list[str]:
        """ Validates the alternative view and returns a list of errors. """
        errors: list[str] = []
        if not self.label:
            errors.append("label must be non-empty")
        seen_residues: set[str] = set()
        for substitution in self.substitutions:
            if substitution.residue in seen_residues:
                errors.append(f"duplicate substitution {substitution.residue}")
            else:
                seen_residues.add(substitution.residue)
            errors.extend(
                _prefixed(f"substitution {substitution.residue}", substitution.validate()))
        return errors


@dataclass(frozen=True)
class ColouredResidue:
    """ A residue in the RiPP output to colour differently.

    Attributes:
        residue: The character representing the residue.
        colour: The colour to use for the residue, in HTML #RRGGBB format
        label: The label for the coloured residue, for the legend.
    """
    residue: str
    colour: str
    label: str

    def validate(self) -> list[str]:
        """ Validates the coloured residue and returns a list of errors"""
        errors: list[str] = []
        if len(self.residue) != 1:
            errors.append(f"residue must be a single character, got {self.residue}")
        elif self.residue not in AMINO_ACIDS:
            errors.append(f"residue must be one of {AMINO_ACIDS}, got {self.residue}")
        if not re.fullmatch(r"#[0-9a-fA-F]{6}", self.colour):
            errors.append(f"colour must be in HTML #RRGGBB format, got {self.colour}")
        if not self.label:
            errors.append("label must be non-empty")
        return errors


@dataclass(frozen=True, kw_only=True)
class DisplayModifier:
    """ Modifiers for changes in the RiPP output"""
    coloured_residues: tuple[ColouredResidue, ...] = ()
    alternative_views: tuple[AlternativeView, ...] = ()

    def validate(self) -> list[str]:
        """ Validates the display modifiers and returns a list of errors"""
        errors: list[str] = []

        seen_residues: set[str] = set()
        for coloured_residue in self.coloured_residues:
            if coloured_residue.residue in seen_residues:
                errors.append(f"duplicate coloured residue {coloured_residue.residue}")
            else:
                seen_residues.add(coloured_residue.residue)
            errors.extend(
                _prefixed(f"coloured residue {coloured_residue.residue}",
                          coloured_residue.validate()))

        for alternative_view in self.alternative_views:
            errors.extend(
                _prefixed(f"alternative view {alternative_view.label}",
                          alternative_view.validate()))

        return errors


@dataclass(frozen=True, kw_only=True)
class RiPPType:  # pylint: disable=too-many-instance-attributes  # sod off, pylint
    """ The base class for all RiPP types"""
    name: str
    description: str
    constraints: CandidateConstraints
    scoring: Scoring
    products: frozenset[str]

    model: ProductModel = ProductModel()
    core: CoreFinder = NoCore()
    display: DisplayModifier = DisplayModifier()

    def get_all_requirements(self) -> list[Requirement]:
        """ Get all requirements for the RiPP type, including those in the core finder. """
        requirements: list[Requirement] = list(self.scoring.requirements)
        match self.core:
            case LeaderTail():
                requirements.extend(rule.requirement for rule in self.core.leader)
                requirements.extend(rule.requirement for rule in self.core.tail)
                requirements.extend([self.core.tail_blocker] if self.core.tail_blocker else [])
                requirements.extend([self.core.snap.requirement] if self.core.snap else [])
            case MultiCore():
                requirements.append(self.core.start)
                requirements.append(self.core.end)
            case NoCore():
                pass
            case _:
                assert_never(self.core)
        ret: list[Requirement] = []
        for req in requirements:
            if req not in ret:
                ret.append(req)
        return ret

    def find_hits(self, targets: Sequence[Target]) -> dict[str, list[Hit]]:
        """ Find hits for all requirements in a list of targets.

        Arguments:
            targets: A list of targets to search for hits in.
        Returns:
            A dictionary mapping target names to lists of hits.
        """
        hits: dict[str, list[Hit]] = defaultdict(list)

        unique_targets = {t.name for t in targets}
        if len(unique_targets) != len(targets):
            raise ValueError(f"Duplicate target names found: {len(unique_targets)} unique names "
                            f"but {len(targets)} targets provided")

        for requirement in self.get_all_requirements():
            requirement_hits = requirement.find_hits(targets)
            for name, name_hits in requirement_hits.items():
                hits[name].extend(name_hits)

        return {
            name: sorted(name_hits, key=lambda h: (h.start, h.end))
            for name, name_hits in hits.items() if name_hits
        }

    def prepare_data(self, *, logging_only: bool = False) -> list[str]:
        """ Prepare the data for the RiPP type, return a list of errors. """
        errors: list[str] = []
        for requirement in self.get_all_requirements():
            errors.extend(_prefixed(f"requirement: {requirement.id}",
                requirement.prepare_data(logging_only=logging_only)))

        return errors

    def validate(self) -> list[str]:
        """ Validates the RiPP type and returns a list of errors. """
        errors: list[str] = []
        if not re.fullmatch(r"[a-z][a-z0-9-]*", self.name):
            errors.append("name must be lowercase alphanumeric with dashes")
        if not self.description:
            errors.append("description must be non-empty")

        errors.extend(_prefixed("constraints", self.constraints.validate()))
        if not self.products:
            errors.append("at least one product must be provided")

        errors.extend(_prefixed("core", self.core.validate()))

        errors.extend(_prefixed("scoring", self.scoring.validate()))
        requirements = self.get_all_requirements()
        requirement_by_id: dict[str, Requirement] = {}
        for requirement in requirements:
            errors.extend(_prefixed(f"requirement: {requirement.id}",
                requirement.validate()))
            if requirement.id in requirement_by_id and \
                    requirement_by_id[requirement.id] is not requirement:
                errors.append(
                    f"requirement {requirement.id} is not unique, "
                    f"already used by {requirement_by_id[requirement.id]}"
                )
                continue

            requirement_by_id[requirement.id] = requirement

        if self.scoring.context is not None and not self.constraints.anchor_domains:
            errors.append("context scoring requires at least one anchor domain")

        errors.extend(_prefixed("display", self.display.validate()))

        return errors


def _prefixed(prefix: str, errors: list[str]) -> list[str]:
    """ Prefixes each error message with the given prefix. """
    return [f"{prefix}: {error}" for error in errors]
