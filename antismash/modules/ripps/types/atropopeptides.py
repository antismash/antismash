# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Precursor and core prediction for atropopeptides. """

from antismash.modules.ripps.types._base import (
    CandidateConstraints,
    CleavageRule,
    ContextScoring,
    LeaderTail,
    RegexRequirement,
    RiPPType,
    Scoring,
)

MAX_ANCHOR_DISTANCE = 3_000
MIN_CORE_LENGTH = 5
MAX_CORE_LENGTH = 7
MOTIF_TO_CORE_OFFSET = 2
RECOGNITION_PATTERN = r"(?:[KREQP]S|KP)LK"
RECOGNITION_MOTIF = RegexRequirement("atropo-recognition-motif", RECOGNITION_PATTERN, score=3.0)
TERMINAL_RECOGNITION_MOTIF = RegexRequirement(
    "atropo-terminal-recognition-motif",
    rf"{RECOGNITION_PATTERN}.{{{MIN_CORE_LENGTH + MOTIF_TO_CORE_OFFSET},"
    rf"{MAX_CORE_LENGTH + MOTIF_TO_CORE_OFFSET}}}$",
    score=3.0,
)
AROMATIC_RESIDUES = RegexRequirement(
    "atropo-terminal-aromatics", r"[WYF].{0,3}[WYF].{0,5}$", score=2.0, generic=True,
)

ATROPO = RiPPType(
    name="atropopeptide",
    description="Atropopeptide",
    products=frozenset({"atropopeptide"}),
    constraints=CandidateConstraints(
        min_length=12,
        max_length=80,
        anchor_domains=frozenset({"atropopeptide_p450", "p450"}),
        max_distance_to_anchor=MAX_ANCHOR_DISTANCE,
    ),
    scoring=Scoring(
        requirements=(RECOGNITION_MOTIF, TERMINAL_RECOGNITION_MOTIF, AROMATIC_RESIDUES),
        threshold=6.0,
        context=ContextScoring(far_distance=MAX_ANCHOR_DISTANCE),
    ),
    core=LeaderTail(leader=(
        CleavageRule(
            RECOGNITION_MOTIF,
            offset=MOTIF_TO_CORE_OFFSET,
            min_remaining=MIN_CORE_LENGTH,
            max_remaining=MAX_CORE_LENGTH,
        ),
    )),
)
