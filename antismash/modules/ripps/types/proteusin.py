# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Precursor prediction for the proteusin RiPP type. """

from antismash.modules.ripps.types._base import CandidateConstraints, RiPPType, Scoring
from antismash.modules.ripps.types._detection import (
    DETECTION_PROFILE_SCORE,
    detection_profile,
)

PROTEUSIN = RiPPType(
    name="proteusin",
    description="Proteusin",
    products=frozenset({"proteusin"}),
    constraints=CandidateConstraints(min_length=40, max_length=200),
    scoring=Scoring(
        requirements=(
            detection_profile("TIGR03793"),
        ),
        threshold=DETECTION_PROFILE_SCORE,
    ),
)
