# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" The product model base class for RiPP types """

from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Any, Self

from antismash.common.secmet.qualifiers.prepeptide_qualifiers import (
    DetailValue,
    check_details,
)
from antismash.modules.ripps.chemistry import Masses, calculate_base_masses


@dataclass(frozen=True)
class DomainDistance:
    """ The distance of a domain to a precursor peptide candidate, in bp.

        Attributes:
            name: The name of the domain.
            distance: The distance of the domain to the precursor peptide candidate, in bp.
    """
    name: str
    distance: int

    def __post_init__(self) -> None:
        """ Make sure the distance is non-negative. """
        if self.distance < 0:
            raise ValueError(f"Distance must be non-negative, got {self.distance}")


@dataclass(frozen=True, kw_only=True)
class GenomicContext:
    """ The genomic context describes the surroundings of a precursor peptide candidate.

        Attributes:
            domains: A tuple of DomainDistance objects describing the distances of
                     domains to the anchor domain or precursor peptide candidate
            start_codon: The start codon of the precursor peptide candidate.
            anchor_distance: The distance of the anchor to the precursor peptide
                             candidate, in bp.
            same_strand_as_anchor: Whether the precursor peptide candidate is on the
                                   same strand as the anchor.
    """
    domains: tuple[DomainDistance, ...]
    start_codon: str
    anchor_distance: int | None = None
    same_strand_as_anchor: bool | None = None

    def __post_init__(self) -> None:
        object.__setattr__(self, "start_codon", self.start_codon.upper())
        if len(self.start_codon) != 3:
            raise ValueError(
                f"Start codon must be 3 nucleotides long, got {self.start_codon}"
            )
        if (self.anchor_distance is None) != \
           (self.same_strand_as_anchor is None):
            raise ValueError(
                "If either anchor_distance or same_strand_as_anchor is set, "
                "the other one should be as well"
            )
        if self.anchor_distance is not None and self.anchor_distance < 0:
            raise ValueError(
                f"Anchor distance must be non-negative, got {self.anchor_distance}"
            )

    def get_domains_within(self, distance: int) -> list[DomainDistance]:
        """ Get the domains that are within a certain distance of the precursor peptide candidate.

            Arguments:
                distance: The distance in bp.

            Returns:
                A list of DomainDistance objects that are within the specified distance.
        """
        if distance < 0:
            raise ValueError(f"Distance must be non-negative, got {distance}")
        return [dom for dom in self.domains if dom.distance <= distance]


@dataclass(frozen=True)
class Product:
    """ A peptide product of a RiPP biosynthetic pathway.

        Attributes:
            masses: The masses of the product.
            details: A mapping containing details about the product.
            subclass: The subclass of the product, if any.
    """
    masses: Masses
    # Mapping should tell mypy that this should be static
    # once we can use 3.15, maybe use a frozendict
    details: Mapping[str, DetailValue] = field(default_factory=dict)
    subclass: str | None = None

    def __post_init__(self) -> None:
        """ Make sure the details are valid. """
        check_details(dict(self.details))

    @classmethod
    def from_json(cls, json: dict[str, Any]) -> Self:
        """ Create a Product object from JSON data. """
        return cls(
            masses=Masses.from_json(json["masses"]),
            details=json.get("details", {}),
            subclass=json.get("subclass"),
        )

    def to_json(self) -> dict[str, Any]:
        """ Serialise to JSON """
        return {
            "masses": self.masses.to_json(),
            "details": dict(self.details),
            "subclass": self.subclass,
        }


@dataclass(frozen=True)
class ProductModel:
    """ Base class for the different RiPP products. """

    # provide basic masses for types where we don't know how to find the core
    # subclasses should override this method to provide more specific masses
    def analyse(self, core: str, context: GenomicContext) -> Product | None:  # pylint: disable=unused-argument
        """ Analyse the core peptide and its genomic context to produce a product.

            Arguments:
                core: The core peptide sequence.
                context: The genomic context of the precursor peptide candidate.

            Returns:
                A Product object if a product could be produced, or None otherwise.
        """
        return Product(calculate_base_masses(core))
