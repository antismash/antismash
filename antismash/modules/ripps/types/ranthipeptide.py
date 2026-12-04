# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Precursor prediction for the ranthipeptide RiPP type. """

from antismash.modules.ripps.types._base import CandidateConstraints, RiPPType, Scoring
from antismash.modules.ripps.types._detection import (
    DETECTION_PROFILE_SCORE,
    detection_profile,
)

RANTHIPEPTIDE = RiPPType(
    name="ranthipeptide",
    description="Ranthipeptide",
    products=frozenset({"ranthipeptide"}),
    constraints=CandidateConstraints(min_length=30, max_length=100),
    scoring=Scoring(
        requirements=(
            detection_profile("TIGR03973"),
            detection_profile("SCIFF"),
        ),
        threshold=DETECTION_PROFILE_SCORE,
    ),
)
