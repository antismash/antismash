# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" A class for representing the cores of RiPP prepeptides """

from collections import OrderedDict
from collections.abc import Iterable
from typing import Any, Self

from Bio.SeqFeature import SeqFeature

from ..errors import SecmetInvalidInputError
from .cds_motif import CDSMotif
from .domain import generate_protein_location_from_qualifiers
from .feature import Feature, FeatureLocation, Location, pop_locus_qualifier
from ..qualifiers.prepeptide_qualifiers import (
    DetailValue,
    check_details,
    details_from_qualifiers,
    details_to_qualifiers,
)


class PrepeptideCore(CDSMotif):
    """ The core of a RiPP precursor, i.e. the part that becomes the mature product.

        The precursor itself is the CDS feature named by the locus tag, which
        also carries the rest of the precursor (leader, spacers, and tail) in
        its RiPPQualifier. A precursor with multiple cores has a PrepeptideCore
        for each of them.
    """
    __slots__ = ["alternative_weights", "details", "molecular_weight",
                 "monoisotopic_mass", "peptide_class", "peptide_subclass"]

    def __init__(self, location: Location, *, name: str, locus_tag: str,
                 protein_location: FeatureLocation, peptide_class: str, core: str, tool: str,
                 peptide_subclass: str | None = None, score: float = 0.,
                 monoisotopic_mass: float = 0., molecular_weight: float = 0.,
                 alternative_weights: Iterable[float] = (),
                 details: dict[str, DetailValue] | None = None,
                 ) -> None:
        """
            Arguments:
                location: the location of the core
                name: the name of the core, e.g. 'nisA_lanthipeptide'
                locus_tag: the name of the precursor CDS feature
                protein_location: the location of the core within the precursor translation
                peptide_class: the kind of prepeptide, e.g. 'lanthipeptide', 'thiopeptide'
                core: the sequence of the core
                tool: the name of the tool responsible for creating the core
                peptide_subclass: the subclass of the prepeptide, e.g. 'Type II'
                score: the precursor score
                monoisotopic_mass: the monoisotopic mass of the mature core
                molecular_weight: the molecular weight of the mature core
                alternative_weights: alternative weights for the mature core
                details: type-specific details of the core, e.g. the number of bridges
        """
        if not tool:
            raise ValueError("tool must not be empty or None")
        super().__init__(location, locus_tag, protein_location=protein_location, tool=tool)
        if not name:
            raise ValueError("prepeptide cores must have a name")
        if not peptide_class:
            raise ValueError("prepeptide cores must have a peptide class")
        if len(protein_location) != len(core):
            raise ValueError(f"protein location {protein_location} doesn't match core length {len(core)}")
        self.domain_id = name
        self.translation = core
        self.score = score
        self.peptide_class = peptide_class
        if peptide_subclass:
            peptide_subclass = peptide_subclass.replace("-", " ")  # "Type-II" > "Type II"
        self.peptide_subclass = peptide_subclass
        self.monoisotopic_mass = float(monoisotopic_mass)
        self.molecular_weight = float(molecular_weight)
        self.alternative_weights = [float(weight) for weight in alternative_weights]

        self.details = dict(details or {})
        check_details(self.details)

    @property
    def core(self) -> str:
        """ The core sequence """
        return self.translation

    def to_biopython(self, qualifiers: dict[str, list[str]] | None = None) -> list[SeqFeature]:
        mine: dict[str, list[str]] = OrderedDict()
        mine["prepeptide"] = ["core"]
        mine["peptide"] = [self.peptide_class]
        if self.peptide_subclass:
            mine["predicted_class"] = [self.peptide_subclass]
        mine["molecular_weight"] = [f"{self.molecular_weight:.1f}"]
        mine["monoisotopic_mass"] = [f"{self.monoisotopic_mass:.1f}"]
        if self.alternative_weights:
            mine["alternative_weights"] = [f"{weight:.1f}" for weight in self.alternative_weights]
        mine.update(details_to_qualifiers(self.details))
        if qualifiers:
            mine.update(qualifiers)
        return super().to_biopython(mine)

    @classmethod
    def from_biopython(cls, bio_feature: SeqFeature, feature: Self | None = None,
                       leftovers: dict[str, list[str]] | None = None, record: Any = None) -> Self:
        if leftovers is None:
            leftovers = Feature.make_qualifiers_copy(bio_feature)

        if leftovers.pop("prepeptide", [""])[0] != "core":
            raise SecmetInvalidInputError(f"not a prepeptide core feature: {bio_feature}")
        try:
            # the parent classes take care of the name and translation qualifiers
            name = leftovers["domain_id"][0].replace(" ", "")
            core = leftovers["translation"][0]
            protein_location = generate_protein_location_from_qualifiers(leftovers, record)
            locus_tag = pop_locus_qualifier(leftovers)
            assert locus_tag
            new = cls(
                bio_feature.location,
                name=name,
                locus_tag=locus_tag,
                protein_location=protein_location,
                peptide_class=leftovers.pop("peptide")[0],
                core=core,
                tool=leftovers.pop("aSTool")[0],
                peptide_subclass=leftovers.pop("predicted_class", [None])[0],
                monoisotopic_mass=float(leftovers.pop("monoisotopic_mass")[0]),
                molecular_weight=float(leftovers.pop("molecular_weight")[0]),
                alternative_weights=map(float, leftovers.pop("alternative_weights", [])),
                details=details_from_qualifiers(leftovers),
            )
        except KeyError as err:
            raise SecmetInvalidInputError(f"prepeptide core missing qualifier {err}: {bio_feature}")
        updated = super().from_biopython(bio_feature, new, leftovers, record=record)
        assert isinstance(updated, cls)
        return updated
