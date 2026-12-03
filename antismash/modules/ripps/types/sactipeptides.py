# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Precursor and product prediction for sactipeptides. """

import re
from dataclasses import dataclass

from antismash.modules.ripps import chemistry as chem
from antismash.modules.ripps.types._base import (
    CandidateConstraints,
    ColouredResidue,
    ContextScoring,
    DisplayModifier,
    LeaderTail,
    LengthFallback,
    ProfileRequirement,
    RegexRequirement,
    RiPPType,
    Scoring,
    get_data_path,
)
from antismash.modules.ripps.types._product import GenomicContext, Product, ProductModel

# Count each cysteine with a possible partner three to seven residues downstream.
CROSSLINK_CYSTEINE = re.compile(r"C(?=.{2,6}[A-Z])")


@dataclass(frozen=True)
class SactipeptideModel(ProductModel):
    """ Estimate the number of crosslinks and the core mass. """

    def analyse(self, core: str, context: GenomicContext) -> Product | None:
        crosslinks = len(CROSSLINK_CYSTEINE.findall(core))
        if not crosslinks:
            return None

        masses = chem.calculate_base_masses(
            core,
            delta=-chem.DIHYDROGEN * crosslinks,
            monoisotopic_delta=-chem.DIHYDROGEN_MONOISOTOPIC * crosslinks,
        )
        return Product(masses, details={"crosslink_cysteines": crosslinks})


SACTI = RiPPType(
    name="sactipeptide",
    description="Sactipeptide",
    products=frozenset({"sactipeptide"}),
    constraints=CandidateConstraints(
        min_length=20,
        max_length=100,
        anchor_domains=frozenset({
            "PF04055", "subtilosin", "skfc", "Subtilosin_rSAM_RRE",
            "Thurincin_rSAM_RRE", "Thuricin_rSAM_RRE", "Other_Sactipeptide_rSAM_RRE",
        }),
        unanchored_candidate_domains=frozenset({"Subtilosin_A", "TIGR04404", "thuricin"}),
    ),
    scoring=Scoring(
        requirements=(
            ProfileRequirement(
                "sacti-subtilosin-hmm", get_data_path("sactipeptides", "Subtilosin_A.hmm"),
                threshold=68., score=13.5,
            ),
            ProfileRequirement(
                "sacti-skfa-hmm", get_data_path("sactipeptides", "TIGR04404.hmm"),
                threshold=45., score=9.0,
            ),
            ProfileRequirement(
                "sacti-thuricin-hmm", get_data_path("sactipeptides", "thuricin.hmm"),
                threshold=30., score=9.0,
            ),
            RegexRequirement("sacti-three-cysteines", r"C.*C.*C", score=4., generic=True),
            RegexRequirement("sacti-cysteine-gap-five", r"C.{5}C", score=2., generic=True),
            RegexRequirement("sacti-cysteine-gap-three", r"C.{3}C", score=1., generic=True),
            RegexRequirement("sacti-cysteine-gap-two", r"C.{2}C", score=1., generic=True),
            RegexRequirement("sacti-cysteine-gap-one", r"C.C", score=1., generic=True),
            RegexRequirement("sacti-adjacent-cysteines", r"CC", score=-2., generic=True),
        ),
        threshold=8.,
        context=ContextScoring(far_distance=10_000),
    ),
    core=LeaderTail(fallback=LengthFallback(0.25)),
    model=SactipeptideModel(),
    display=DisplayModifier(coloured_residues=(ColouredResidue("C", "#4169E1", "Cysteine"),)),
)
