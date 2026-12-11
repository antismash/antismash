# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Precursor prediction for the microviridin RiPP type. """

from antismash.modules.ripps.types._base import (
    CandidateConstraints,
    RegexRequirement,
    RiPPType,
    Scoring,
)
from antismash.modules.ripps.types._detection import (
    DETECTION_PROFILE_SCORE,
    detection_profile,
)

MICROVIRIDIN = RiPPType(
    name="microviridin",
    description="Microviridin",
    products=frozenset({"microviridin"}),
    constraints=CandidateConstraints(min_length=30, max_length=150),
    scoring=Scoring(
        requirements=(
            detection_profile("mvd"),
            detection_profile("mvnA"),
            RegexRequirement("microviridin-leader", r"PFFARFL", score=DETECTION_PROFILE_SCORE),
        ),
        threshold=DETECTION_PROFILE_SCORE,
    ),
)
