# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Precursor and product prediction for bottromycins. """

from dataclasses import dataclass

from antismash.modules.ripps import chemistry as chem
from antismash.modules.ripps.types._base import (
    CandidateConstraints,
    CleavageAnchor,
    CleavageRule,
    ContextScoring,
    LeaderTail,
    RegexRequirement,
    RiPPType,
    Scoring,
)
from antismash.modules.ripps.types._product import GenomicContext, Product, ProductModel

CORE_MOTIF = RegexRequirement("bottromycin-core", r"^MGP[AVIT][AVIT][VI]FDC", score=6.0)
FOLLOWER_MOTIF = RegexRequirement("bottromycin-follower", r"DFL[NSD]DDP", score=3.0)


@dataclass(frozen=True)
class BottromycinModel(ProductModel):
    """ Estimate the mature core mass and alternatives for variable methylation. """

    def analyse(self, core: str, context: GenomicContext) -> Product:
        # Five methylations, two dehydrations, one oxidation, and one decarboxylation.
        masses = chem.calculate_base_masses(
            core,
            delta=5 * chem.METHYL - 2 * chem.WATER - chem.DIHYDROGEN - chem.CARBON_DIOXIDE,
            monoisotopic_delta=(
                5 * chem.METHYL_MONOISOTOPIC - 2 * chem.WATER_MONOISOTOPIC
                - chem.DIHYDROGEN_MONOISOTOPIC - chem.CARBON_DIOXIDE_MONOISOTOPIC
            ),
            alternative_deltas=(-chem.METHYL, chem.METHYL),
        )
        return Product(masses)


BOTTRO = RiPPType(
    name="bottromycin",
    description="Bottromycin",
    products=frozenset({"bottromycin"}),
    constraints=CandidateConstraints(
        min_length=30,
        max_length=80,
        anchor_domains=frozenset({"YcaO", "botH"}),
    ),
    scoring=Scoring(
        requirements=(CORE_MOTIF, FOLLOWER_MOTIF),
        threshold=6.0,
        context=ContextScoring(far_distance=10_000),
    ),
    core=LeaderTail(
        leader=(CleavageRule(CORE_MOTIF, anchor=CleavageAnchor.START, offset=1),),
        tail=(CleavageRule(CORE_MOTIF),),
    ),
    model=BottromycinModel(),
)
