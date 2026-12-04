# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Build RiPP precursor requirements from cluster detection profiles. """

import math
from pathlib import Path

from antismash.detection.hmm_detection.signatures import get_signature_profiles
from antismash.modules.ripps.types._base import ProfileRequirement, get_data_path


DETECTION_PROFILE_SCORE = 5.0


def detection_profile(name: str) -> ProfileRequirement:
    """ Use the detection cutoff and normalize the score at that cutoff. """
    for signature in get_signature_profiles():
        if signature.name != name:
            continue

        cutoff = float(signature.cutoff)
        if cutoff <= 0:
            raise ValueError(f"Detection profile {name!r} has no positive cutoff")

        profile = get_data_path("detection", Path(signature.hmm_file).name)
        requirement_id = f"detection-{name.lower().replace('_', '-')}"
        # Round up so a hit at the cutoff clears the threshold.
        weight = math.nextafter(DETECTION_PROFILE_SCORE / cutoff, math.inf)
        return ProfileRequirement(
            requirement_id, profile, threshold=cutoff, weight=weight,
        )

    raise ValueError(f"Unknown detection profile: {name!r}")
