# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Precursor prediction for the cyclic-lactone-autoinducer RiPP type. """

from antismash.modules.ripps.types._base import CandidateConstraints, RiPPType, Scoring
from antismash.modules.ripps.types._detection import (
    DETECTION_PROFILE_SCORE,
    detection_profile,
)

AUTOINDUCER = RiPPType(
    name="cyclic-lactone-autoinducer",
    description="Cyclic lactone autoinducer",
    products=frozenset({"cyclic-lactone-autoinducer"}),
    constraints=CandidateConstraints(min_length=25, max_length=80),
    scoring=Scoring(
        requirements=(
            detection_profile("TIGR04223"),
        ),
        threshold=DETECTION_PROFILE_SCORE,
    ),
)
