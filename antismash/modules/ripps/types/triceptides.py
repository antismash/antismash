# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Precursor prediction for triceptides. """

from antismash.modules.ripps.types._base import (
    CandidateConstraints,
    ContextScoring,
    NoCore,
    RegexRequirement,
    RiPPType,
    Scoring,
)

TRICE = RiPPType(
    name="triceptide",
    description="Triceptide",
    products=frozenset({"triceptide"}),
    constraints=CandidateConstraints(
        min_length=10,
        max_length=150,
        anchor_domains=frozenset({
            "PF04055", "triceptide_rSAM", "SAM_SPASM_FxsB",
            "rSAM_GlyRichRpt", "rSAM_XyeB", "PTHR43273",
        }),
        max_distance_to_anchor=1_000,
    ),
    scoring=Scoring(
        requirements=(
            RegexRequirement("trice-yxd-motif", r"A.Y.D.P", score=6.0),
            RegexRequirement("trice-haa-motif", r"HAASL", score=6.0),
            RegexRequirement("trice-yrd-motif", r"Y.R.H..H.R", score=6.0),
            # A single WDN is short enough to occur by chance; repeats add support.
            RegexRequirement("trice-wdn-motif", r"WDN", score=3.0),
            RegexRequirement("trice-wdn-repeat", r"WDN.+WDN", score=3.0),
        ),
        threshold=5.0,
        context=ContextScoring(),
    ),
    core=NoCore(),
)
