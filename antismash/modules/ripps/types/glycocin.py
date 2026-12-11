# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Precursor prediction for the glycocin RiPP type. """

from antismash.modules.ripps.types._base import CandidateConstraints, RiPPType, Scoring
from antismash.modules.ripps.types._detection import (
    DETECTION_PROFILE_SCORE,
    detection_profile,
)

GLYCOCIN = RiPPType(
    name="glycocin",
    description="Glycocin",
    products=frozenset({"glycocin"}),
    constraints=CandidateConstraints(min_length=30, max_length=120),
    scoring=Scoring(
        requirements=(
            detection_profile("glycocin"),
            detection_profile("sublancin"),
        ),
        threshold=DETECTION_PROFILE_SCORE,
    ),
)
