# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Precursor and product prediction for darobactins. """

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

CORE_PATTERN = r"W.W.K.."
CORE_MOTIF = RegexRequirement("daro-core-motif", CORE_PATTERN, score=3.0)
# Both cleavage rules use a seven-residue hit with a leader and up to six trailing residues.
TERMINAL_CORE_MOTIF = RegexRequirement(
    "daro-terminal-core-motif", rf"(?<=.){CORE_PATTERN}(?=.{{0,6}}\Z)", score=4.0,
)


@dataclass(frozen=True)
class DarobactinModel(ProductModel):
    """ Estimate the mass of the bicyclic core. """

    def analyse(self, core: str, context: GenomicContext) -> Product:
        # Together, the two crosslinks add one oxygen and remove four hydrogens.
        return Product(chem.calculate_base_masses(
            core,
            delta=chem.OXYGEN - 2 * chem.DIHYDROGEN,
            monoisotopic_delta=chem.OXYGEN_MONOISOTOPIC - 2 * chem.DIHYDROGEN_MONOISOTOPIC,
        ))


DARO = RiPPType(
    name="darobactin",
    description="Darobactin",
    products=frozenset({"darobactin"}),
    constraints=CandidateConstraints(
        min_length=10,
        max_length=80,
        anchor_domains=frozenset({"PF04055", "darobactin_rSAM"}),
    ),
    scoring=Scoring(
        requirements=(CORE_MOTIF, TERMINAL_CORE_MOTIF),
        threshold=6.0,
        context=ContextScoring(far_distance=10_000),
    ),
    core=LeaderTail(
        leader=(CleavageRule(TERMINAL_CORE_MOTIF, anchor=CleavageAnchor.START, min_remaining=7),),
        tail=(CleavageRule(TERMINAL_CORE_MOTIF),),
    ),
    model=DarobactinModel(),
)
