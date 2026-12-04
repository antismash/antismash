# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Mass calculation for RiPP precursor peptide cores. """

from collections.abc import Iterable
from dataclasses import dataclass
from typing import Any, Self

from antismash.common.utils import RobustProteinAnalysis

# masses in Daltons of common changes from modifications
# Water lost in dehydrations and condensations
WATER = 18.02
WATER_MONOISOTOPIC = 18.010565
# two hydrogens lost in cyclizations, crosslinks, and other oxidations
DIHYDROGEN = 2.02
DIHYDROGEN_MONOISOTOPIC = 2.01565
# carbon dioxide lost in decarboxylations
CARBON_DIOXIDE = 44.01
CARBON_DIOXIDE_MONOISOTOPIC = 43.98983
# oxygen gained in oxidations
OXYGEN = 15.99
OXYGEN_MONOISOTOPIC = 15.994915
# methyl group added in methylations
METHYL = 14.03
METHYL_MONOISOTOPIC = 14.01565
# aminovinyl-cysteine formation
AMINOVINYL_CYSTEINE = -46.03
AMINOVINYL_CYSTEINE_MONOISOTOPIC = -46.00548
# chlorine gained in halogenation
CHLORINATION = 34.45
CHLORINATION_MONOISOTOPIC = 33.96103


# All proteinogenic amino acids
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


@dataclass(frozen=True, kw_only=True)
class MassChange:
    """ Keeping a Tailoring mass change in both average and monoisotopic masses. """
    average: float
    monoisotopic: float


@dataclass(frozen=True)
class Masses:
    """ The masses of a mature peptide product.

        Attributes:
            monoisotopic: The monoisotopic mass of the product.
            average: The average mass of the product.
            alternatives: Alternative average molecular weights, e.g. for
                          products with different numbers of modifications.
    """
    monoisotopic: float
    average: float
    alternatives: tuple[float, ...] = ()

    def __post_init__(self) -> None:
        object.__setattr__(self, "monoisotopic", round(self.monoisotopic, 6))
        object.__setattr__(self, "average", round(self.average, 2))
        object.__setattr__(self, "alternatives", tuple(round(alt, 2) for alt in self.alternatives))


    @classmethod
    def from_json(cls, json: dict[str, Any]) -> Self:
        """ Create a Masses object from JSON data. """
        return cls(
            monoisotopic=json["monoisotopic"],
            average=json["average"],
            alternatives=tuple(json.get("alternatives", [])),
        )

    def to_json(self) -> dict[str, Any]:
        """ Convert the Masses object to a JSON-serializable dictionary. """
        return {
            "monoisotopic": self.monoisotopic,
            "average": self.average,
            "alternatives": list(self.alternatives),
        }

def calculate_base_masses(
        sequence: str,
        *,
        delta: float = 0.0,
        monoisotopic_delta: float = 0.0,
        alternative_deltas: Iterable[float] = (),
) -> Masses:
    """ Calculates the base masses of a peptide sequence.

        Arguments:
            sequence: The amino acid sequence of the peptide.
            delta: A delta to add to the average mass.
            monoisotopic_delta: A delta to add to the monoisotopic mass.
            alternative_deltas: A list of deltas to add to the average mass to calculate alternative
                                masses, e.g. for products with different numbers of modifications.

        Returns:
            The base masses of the peptide.
    """
    if not sequence:
        raise ValueError("Cannot calculate masses for an empty sequence")

    analysis = RobustProteinAnalysis(sequence, ignore_invalid=False)
    monoisotopic = analysis.molecular_weight(monoisotopic=True) + monoisotopic_delta
    average = analysis.molecular_weight(monoisotopic=False) + delta

    alternative_masses = tuple(average + alternative for alternative in alternative_deltas)

    return Masses(monoisotopic=monoisotopic, average=average, alternatives=alternative_masses)
