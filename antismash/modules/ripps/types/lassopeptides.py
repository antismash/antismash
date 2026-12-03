# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Precursor and product prediction for lasso peptides. """

from dataclasses import dataclass

from antismash.modules.ripps import chemistry as chem
from antismash.modules.ripps.types._base import (
    CandidateConstraints,
    CleavageAnchor,
    CleavageRule,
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


@dataclass(frozen=True)
class LassopeptideModel(ProductModel):
    """ Predict the ring, disulfide bridges, and mass of a lasso peptide core. """

    def analyse(self, core: str, context: GenomicContext) -> Product | None:
        # The last Asp or Glu at positions 7–9 closes the macrolactam.
        for index in reversed(range(6, min(len(core), 9))):
            if core[index] in "DE":
                ring = core[:index + 1]
                break
        else:
            return None

        bridges = min(core.count("C") // 2, 2)
        masses = chem.calculate_base_masses(
            core,
            delta=-chem.WATER - chem.DIHYDROGEN * bridges,
            monoisotopic_delta=-chem.WATER_MONOISOTOPIC - chem.DIHYDROGEN_MONOISOTOPIC * bridges,
        )
        return Product(
            masses,
            details={"macrolactam": ring, "disulfide_bridges": bridges},
            subclass=("Class II", "Class III", "Class I")[bridges],
        )


PRECURSOR_PROFILE = get_data_path("lassopeptides", "precursor_2637.hmm")
PRECURSOR_HMM = ProfileRequirement(
    "lasso-precursor-hmm", PRECURSOR_PROFILE, threshold=0.0, score=5.0
)
LEADER_HMM = ProfileRequirement("lasso-leader-cleavage", PRECURSOR_PROFILE, threshold=-20.0)
TAIL_HMM = ProfileRequirement(
    "lasso-tail-cleavage", get_data_path("lassopeptides", "tail_cut.hmm"), threshold=-7.5,
)
MICJ25_HMM = ProfileRequirement(
    "lasso-micj25-hmm", get_data_path("lassopeptides", "micJ25.hmm"),
    threshold=60., score=10.,
)

FULL_LEADER_MOTIF = RegexRequirement("lasso-full-leader-motif", r"Y..P.L...G.....T", score=4.)
SHORT_LEADER_MOTIF = RegexRequirement("lasso-short-leader-motif", r"G.....T", score=3.)
YXXPXL_MOTIF = RegexRequirement("lasso-yxxpxl-cleavage", r"Y..P.L")
YXXP_MOTIF = RegexRequirement("lasso-yxxp-cleavage", r"Y..P")

LASSO = RiPPType(
    name="lassopeptide",
    description="Lasso peptide",
    products=frozenset({"lassopeptide"}),
    constraints=CandidateConstraints(
        min_length=21,
        max_length=99,
        anchor_domains=frozenset({
            "PF13471", "Asn_synthase", "mcjC", "lasso", "PF05402",
            "Lasso_Fused_RRE", "Stand_Alone_Lasso_RRE",
        }),
        unanchored_candidate_domains=frozenset({"micJ25"}),
    ),
    scoring=Scoring(
        requirements=(PRECURSOR_HMM, FULL_LEADER_MOTIF, SHORT_LEADER_MOTIF, MICJ25_HMM),
        threshold=5.0,
        context=ContextScoring(same_strand_score=1., alternative_start_score=-1.),
    ),
    core=LeaderTail(
        leader=(
            CleavageRule(LEADER_HMM, offset=-1),
            CleavageRule(FULL_LEADER_MOTIF, offset=1, min_remaining=14),
            CleavageRule(SHORT_LEADER_MOTIF, offset=1, min_remaining=14),
            CleavageRule(YXXPXL_MOTIF, offset=11, min_remaining=4),
            CleavageRule(YXXP_MOTIF, offset=13, min_remaining=2),
        ),
        tail=(CleavageRule(TAIL_HMM, anchor=CleavageAnchor.START, offset=1,
                           min_remaining=1, max_remaining=12),),
        fallback=LengthFallback(0.5, offset=-5),
    ),
    model=LassopeptideModel(),
    display=DisplayModifier(coloured_residues=(ColouredResidue("C", "#4169E1", "Cysteine"),)),
)
