# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Precursor prediction for archaeal RiPPs. """

from antismash.modules.ripps.types._base import CandidateConstraints, RiPPType, Scoring
from antismash.modules.ripps.types._detection import (
    DETECTION_PROFILE_SCORE,
    detection_profile,
)

ARCHAEAL = RiPPType(
    name="archaeal-ripp",
    description="Archaeal RiPP",
    products=frozenset({"archaeal-RiPP"}),
    constraints=CandidateConstraints(
        min_length=30,
        max_length=120,
        anchor_domains=frozenset({"rSAM_pep_methan"}),
    ),
    scoring=Scoring(
        requirements=(detection_profile("methano_modCys"),),
        threshold=DETECTION_PROFILE_SCORE,
    ),
)
