# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Precursor and core cassette prediction for cyanobactins. """

from antismash.modules.ripps.types._base import (
    CandidateConstraints,
    MultiCore,
    RegexRequirement,
    RiPPType,
    Scoring,
)

LEADER_MOTIF = ("K", "K", "N", "[IL]", ".", "P", ".", ".", ".", ".", "P", "V", ".", "R")
LEADER_PREFIX = r"^.{2,51}"
EXACT_LEADER = "".join(LEADER_MOTIF)
# Replace one constrained position at a time. Each variant still accepts the exact motif.
RELAXED_LEADERS = "|".join(
    "".join(LEADER_MOTIF[:index]) + "." + "".join(LEADER_MOTIF[index + 1:])
    for index, position in enumerate(LEADER_MOTIF) if position != "."
)

CYANO = RiPPType(
    name="cyanobactin",
    description="Cyanobactin",
    products=frozenset({"cyanobactin"}),
    # A precursor alone can trigger detection, so an enzyme anchor is optional.
    constraints=CandidateConstraints(min_length=16, max_length=150),
    scoring=Scoring(
        requirements=(
            RegexRequirement("cyano-leader", rf"{LEADER_PREFIX}(?:{RELAXED_LEADERS})", score=5.0),
            RegexRequirement("cyano-exact-leader", rf"{LEADER_PREFIX}{EXACT_LEADER}", score=2.0),
            RegexRequirement("cyano-terminal-recognition", r"FAGDDA.{0,2}\Z", score=5.0),
        ),
        threshold=5.0,
    ),
    core=MultiCore(
        start=RegexRequirement("cyano-cassette-start", r"[LVAG][EDG][AP]S"),
        end=RegexRequirement("cyano-cassette-end", r"[AS][YF][DE]"),
        min_length=5,
        max_length=20,
    ),
)
