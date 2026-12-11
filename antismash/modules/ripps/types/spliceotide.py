# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Precursor prediction for the spliceotide RiPP type. """

from antismash.modules.ripps.types._base import CandidateConstraints, RiPPType, Scoring
from antismash.modules.ripps.types._detection import (
    DETECTION_PROFILE_SCORE,
    detection_profile,
)

SPLICEOTIDE = RiPPType(
    name="spliceotide",
    description="Spliceotide",
    products=frozenset({"spliceotide"}),
    constraints=CandidateConstraints(
        min_length=40,
        max_length=150,
        anchor_domains=frozenset({"TIGR04103"}),
    ),
    scoring=Scoring(
        requirements=(
            detection_profile("TIGR03798"),
        ),
        threshold=DETECTION_PROFILE_SCORE,
    ),
)
