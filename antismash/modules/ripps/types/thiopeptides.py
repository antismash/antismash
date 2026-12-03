# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Thiopeptides and linear (thi-/ox-)azole containing peptides: peptides with
    azole, thiazole, or oxazole rings, and potential sulfur bridges.
"""

import re
from dataclasses import dataclass

from antismash.common.secmet.qualifiers.prepeptide_qualifiers import DetailValue
from antismash.modules.ripps import chemistry as chem
from antismash.modules.ripps.types._base import (
    AlternativeView,
    CandidateConstraints,
    CleavageRule,
    ColouredResidue,
    ContextScoring,
    DisplayModifier,
    DynamicRequirement,
    LeaderTail,
    LengthFallback,
    ProfileRequirement,
    RegexRequirement,
    RiPPType,
    Scoring,
    SnapToMotif,
    Substitution,
    get_data_path,
)
from antismash.modules.ripps.types._product import GenomicContext, Product, ProductModel

# precursor size restrictions in amino acids
MIN_PRECURSOR_LENGTH = 40
MAX_PRECURSOR_LENGTH = 200

THIO_CORE_START = r"[ISTV][SACNTW][STNCVG][ATCSGM][SVTFC][CGSTEAV][TCGVY]"
THIO_CORE_START_PATTERN = re.compile(THIO_CORE_START)

MATURE_FEATURES = {
    "Type I": (
        "Central ring: pyridine tetrasubstituted (hydroxyl group present); "
        "second macrocycle"
    ),
    "Type II": (
        "Central ring: piperidine; "
        "second macrocycle containing a quinaldic acid moiety"
    ),
    "Type III": "Central ring: pyridine trisubstituted",
}

@dataclass(frozen=True)
class ThiopeptideModel(ProductModel):
    """ Describe the product of an accepted azole-containing precursor."""

    def analyse(self, core: str, context: GenomicContext) -> Product:
        if not THIO_CORE_START_PATTERN.match(core):
            return Product(
                chem.calculate_base_masses(core),
                details={"mass_basis": "Unmodified core"},
            )

        domains = {domain.name for domain in context.domains}
        subclass = predict_thiopeptide_subclass(domains)
        amidated = "thio_amide" in domains
        details: dict[str, DetailValue] = {
            "amidated": amidated,
            "mature_features": MATURE_FEATURES[subclass],
        }
        if macrocycle := predict_macrocycle(core):
            details["macrocycle"] = macrocycle

        return Product(
            calculate_thiopeptide_masses(core, subclass, amidated),
            details=details,
            subclass=f"Thiopeptide {subclass}",
        )

def predict_thiopeptide_subclass(domains: set[str]) -> str:
    """ Infer the legacy subclass for a putative thiopeptide."""
    if "PF06968" in domains:
        return "Type I"
    if domains & {"PF04055", "Asn_synthase"}:
        return "Type II"
    return "Type III"

def predict_macrocycle(core: str) -> str:
    """ Return the predicted macrocycle size, or an empty string if unknown."""
    if len(core) == 17 and core[0] in "TIV":
        core = core[4:]

    if not core.startswith("S"):
        return ""

    if len(core) >= 13 and core[12] == "S" and "SSSSSS" in core[len(core) // 2:]:
        return "35-member"
    if core[10:12] == "SC":
        return "29-member"
    if core[9:11] == "SC":
        return "26-member"
    return ""

def calculate_thiopeptide_masses(
    core: str, subclass: str, amidated: bool,
) -> chem.Masses:
    """ Estimate mature masses using the legacy thiopeptide heuristic."""
    delta = 0.0
    dehydrations = 0

    if subclass in ("Type I", "Type II"):
        dehydrations = max(core.count("S") + core.count("T") - 1, 0)
        delta -= chem.WATER * dehydrations
        delta -= 20.0 * max(core.count("C") - 1, 0)  # Azole formation
        delta -= 35.0  # Central ring formation
        delta += 169.0 if subclass == "Type I" else 215.0
        delta += 2 * chem.OXYGEN  # Two oxidations

    if amidated:
        delta -= 70.0  # Legacy amidation adjustment

    return chem.calculate_base_masses(
        core,
        delta=delta,
        monoisotopic_delta=delta,
        alternative_deltas=(
            chem.WATER * count for count in range(1, dehydrations + 1)
        ),
    )

AZOLE_RIPP_DISPLAY = DisplayModifier(
    coloured_residues=(
        ColouredResidue("S", "#3CB371", "Serine"),
        ColouredResidue("T", "#BA55D3", "Threonine"),
        ColouredResidue("C", "#4169E1", "Cysteine"),
    ),
    alternative_views=(
            AlternativeView("Dehydrated", (
                Substitution("S", "Dha", "Dehydroalanine"),
                Substitution("T", "Dhb", "Dehydrobutyrine"),
            )),
        ),
)

THIOSTREPTON_PROFILE = get_data_path("thiopeptides", "thiostrepton.hmm")
THIOSTREPTON_HMM = ProfileRequirement(
    "thio-thiostrepton-motif", THIOSTREPTON_PROFILE, threshold=10.0, score=10.0)
STREPTOLYSIN_PROFILE = get_data_path("thiopeptides", "TIGR03602.hmm")
STREPTOLYSIN_HMM = ProfileRequirement(
    "thio-streptolysin-motif", STREPTOLYSIN_PROFILE, threshold=50.0, score=10.0)

THIOPEPTIDE_PROFILE = get_data_path("thiopeptides", "thiopep2.hmm")
THIOPEPTIDE_HMM = ProfileRequirement(
    "thio-thiopeptide-motif", THIOPEPTIDE_PROFILE, threshold=-2.0, score=6.0)

RADAMYCIN_PROFILE = get_data_path("thiopeptides", "PF19409.hmm")
RADAMYCIN_HMM = ProfileRequirement(
    "thio-radamcyin-motif", RADAMYCIN_PROFILE, threshold=23.5, score=10.0)

def find_cst_enrichment(sequence: str) -> tuple[int, int] | None:
    """ Check if there is a seven AA window containing three of C/S/T. """
    for start in range(len(sequence) - 6):
        end = start + 7
        if sum(residue in "CST" for residue in sequence[start:end]) >= 3:
            return start, end
    return None

THREE_CST_IN_SEVEN = DynamicRequirement(
    "thio-three-cst-in-seven", find_cst_enrichment, score=1.0, generic=True,
)

THIO_LEADER_HMM = ProfileRequirement(
    "thio-leader-hmm",
    get_data_path("thiopeptides", "thio_cleave.hmm"),
    threshold=-3.0,
    score=6.0,
)
THIO_LEADER_MOTIF = RegexRequirement(
    "thio-leader-motif",
    r"^(?:.*?[IVGAS]AS)++(?=.{11})",
)
THIO_CORE_START_SNAP = RegexRequirement(
    "thio-core-start-snap",
    THIO_CORE_START,
)

THIO_TAIL_PROFILE = get_data_path("thiopeptides", "thio_tail.hmm")
THIO_TAIL_HMM = ProfileRequirement(
    "thio-tail-cleavage", THIO_TAIL_PROFILE, threshold=-9.0)
THIO_TAIL_BLOCKER = RegexRequirement("thio-tail-blocker", r"[CST]\Z")

THIO = RiPPType(
    name="thiopeptide",
    description="Azole-containing RiPPs",
    products=frozenset({"azole-containing-RiPP"}),
    constraints=CandidateConstraints(
        min_length=MIN_PRECURSOR_LENGTH,
        max_length=MAX_PRECURSOR_LENGTH,
        anchor_domains=frozenset({"YcaO", "TIGR03604"}),
        max_distance_to_anchor=20_000,
    ),
    scoring=Scoring(
        requirements=(
            THIOSTREPTON_HMM,
            STREPTOLYSIN_HMM,
            RADAMYCIN_HMM,
            THIOPEPTIDE_HMM,
            THIO_LEADER_HMM,
            THREE_CST_IN_SEVEN,
        ),
        threshold=10.0,
        context=ContextScoring(
            adjacent_distance=6_500,
            near_distance=8_000,
            far_distance=10_000,
        ),
    ),
    core=LeaderTail(
        leader=(
            CleavageRule(THIO_LEADER_HMM, offset=-14),
            CleavageRule(THIO_LEADER_MOTIF, offset=-5)
        ),
        tail=(
            CleavageRule(THIO_TAIL_HMM, offset=-1, min_remaining=1, max_remaining=10),
        ),
        tail_blocker=THIO_TAIL_BLOCKER,
        fallback=LengthFallback(0.60, offset=-14),
        snap=SnapToMotif(THIO_CORE_START_SNAP, min_remaining=11, max_remaining=19)
    ),
    model=ThiopeptideModel(),
    display=AZOLE_RIPP_DISPLAY,
)
