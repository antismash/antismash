# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Lanthipeptides: peptides with lanthionine or methyllanthionine bridges,
    formed by dehydration of Ser/Thr residues and addition of Cys thiols.
"""

from dataclasses import dataclass
from typing import Self

from antismash.modules.ripps import chemistry as chem
from antismash.modules.ripps.types import GenomicContext, Product, ProductModel
from antismash.modules.ripps.types._base import (
    AlternativeView,
    CandidateConstraints,
    CleavageAnchor,
    CleavageRule,
    ColouredResidue,
    ContextScoring,
    DisplayModifier,
    LeaderTail,
    ProfileRequirement,
    RegexMatchRegion,
    RegexRequirement,
    RiPPType,
    Substitution,
    get_data_path,
)

# maximum distance in bp of tailoring enzymes from the precursor
TAILORING_DISTANCE = 10_000


def count_lanthionine_bridges(core: str, aminovinyl: bool = False) -> int:
    """ Count the number of possible (methyl-)lanthionine bridges in the core. """
    bridges = min(core.count("C"), core.count("S") + core.count("T"))
    # forming an aminovinyl uses up one potential lanthionine bridge pair
    if aminovinyl:
        bridges -= 1
    return max(0, bridges)


@dataclass(frozen=True, kw_only=True)
class Tailoring:
    """ Tailoring modifications predicted from enzymes near the precursor. """
    aminovinyl: bool
    chlorinated: bool
    oxygenated: bool
    lactonated: bool

    @classmethod
    def from_context(cls, core: str, context: GenomicContext) -> Self:
        """ Create the tailoring info from the genomic context. """
        domains = {dom.name for dom in context.get_domains_within(TAILORING_DISTANCE)}
        return cls(
            aminovinyl="Flavoprotein" in domains,
            chlorinated="Trp_halogenase" in domains,
            oxygenated="p450" in domains,
            lactonated=bool({"adh_short", "adh_short_C2"} & domains) and core.startswith("S"),
        )

    @property
    def mass_change(self) -> chem.MassChange:
        """ Calculate the mass change from the tailoring. """
        average = 0.0
        monoisotopic = 0.0
        if self.aminovinyl:
            average += chem.AMINOVINYL_CYSTEINE
            monoisotopic += chem.AMINOVINYL_CYSTEINE_MONOISOTOPIC
        if self.chlorinated:
            average += chem.CHLORINATION
            monoisotopic += chem.CHLORINATION_MONOISOTOPIC
        if self.oxygenated:
            average += chem.OXYGEN
            monoisotopic += chem.OXYGEN_MONOISOTOPIC
        if self.lactonated:
            average += chem.DIHYDROGEN
            monoisotopic += chem.DIHYDROGEN_MONOISOTOPIC
        return chem.MassChange(average=average, monoisotopic=monoisotopic)


@dataclass(frozen=True)
class LanthipeptideModel(ProductModel):
    """ (Methyl-)lanthionine-bridged peptides. """
    subclass: str

    def analyse(self, core: str, context: GenomicContext) -> Product | None:
        """ Get the lanthipeptide core products. """

        # bail if no lanthionine bridges can form
        if not count_lanthionine_bridges(core):
            return None

        tailoring = Tailoring.from_context(core, context)

        ser_thr = core.count("S") + core.count("T")
        unbridged = max(ser_thr - core.count("C"), 0)
        change = tailoring.mass_change
        masses = chem.calculate_base_masses(
            core,
            delta=change.average - chem.WATER * ser_thr,
            monoisotopic_delta=change.monoisotopic - chem.WATER_MONOISOTOPIC * ser_thr,
            alternative_deltas=(chem.WATER * i for i in range(1, unbridged + 1)),
        )
        details = {
            "lanthionine_bridges": count_lanthionine_bridges(core, tailoring.aminovinyl),
        }
        if tailoring.aminovinyl:
            details["aminovinyl_cysteine"] = True
        if tailoring.chlorinated:
            details["chlorinated"] = True
        if tailoring.oxygenated:
            details["oxygenated"] = True
        if tailoring.lactonated:
            details["lactonated"] = True
        return Product(
            masses,
            details=details,
            subclass=self.subclass,
        )



LANTHIPEPTIDE_CORE_REQUIREMENTS = (
    RegexRequirement(
        "lanti-core-composition",
        r"^(?=.*C)(?:.*:?[ST]){3}",
        score=2.0,
        region=RegexMatchRegion.C_TERMINAL,
        generic=True,
    ),
    RegexRequirement(
        "lanthi-ring-spacing-3", r"[ST]...C", score=1.,
        region=RegexMatchRegion.C_TERMINAL, generic=True,
    ),
    RegexRequirement(
        "lanthi-ring-spacing-4", r"[ST]....C", score=1.,
        region=RegexMatchRegion.C_TERMINAL, generic=True,
    ),
    RegexRequirement(
        "lanthi-ring-spacing-5", r"[ST].....C", score=1.,
        region=RegexMatchRegion.C_TERMINAL, generic=True,
    ),
)

LANTHIPEPTIDE_DISPLAY = DisplayModifier(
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

CLASS_I_PROFILE = get_data_path("lanthipeptide", "class1.hmm")

CLASS_I = RiPPType(
    name="lanthipeptide-class-i",
    description="Lanthipeptide class I",
    products=frozenset({"lanthipeptide-class-i"}),
    constraints=CandidateConstraints(
        min_length=20,
        max_length=100,
        anchor_domains=frozenset({"Lant_dehydr_N", "Lant_dehydr_C"}),
    ),
    requirements=(
        ProfileRequirement("lanthi-i-leader-hmm", CLASS_I_PROFILE, threshold=0.),
        RegexRequirement(
            "lanthi-i-leader-motif", r"F[NDE]L[DN]", score=3.,
            region=RegexMatchRegion.N_TERMINAL,
        ),
        *LANTHIPEPTIDE_CORE_REQUIREMENTS,
    ),
    threshold=10.,
    context=ContextScoring(),
    model=LanthipeptideModel(subclass="Class I"),
    core=LeaderTail(leader=(
        CleavageRule(
            ProfileRequirement(
                "lanthi-i-cleavage-hmm", CLASS_I_PROFILE, threshold=-15.,
            ),
            min_remaining=8,
        ),
        CleavageRule(
            RegexRequirement("lanthi-i-cleavage-ld", r"F?LD"),
            offset=14,
            min_remaining=8,
        ),
        CleavageRule(
            RegexRequirement("lanthi-i-cleavage-lq", r"[LF]?LQ"),
            offset=14,
            min_remaining=8,
        ),
    )),
    display=LANTHIPEPTIDE_DISPLAY,
)

CLASS_II_PROFILE = get_data_path("lanthipeptide", "class2.hmm")

CLASS_II = RiPPType(
    name="lanthipeptide-class-ii",
    description="Lanthipeptide class II",
    products=frozenset({"lanthipeptide-class-ii"}),
    constraints=CandidateConstraints(
        min_length=20,
        max_length=100,
        anchor_domains=frozenset({"DUF4135"}),
    ),
    requirements=(
        ProfileRequirement("lanthi-ii-leader-hmm", CLASS_II_PROFILE, threshold=0.),
        RegexRequirement(
            "lanthi-ii-leader-elxxlxxd",
            r"E[LIVM]..[LIVM]...[DE]",
            score=2.0,
            region=RegexMatchRegion.N_TERMINAL,
        ),
        RegexRequirement(
            "lanthi-ii-leader-gg",
            r"[DE][LIVM].{1,4}[AG]G[GAS]",
            score=3.0,
        ),
        RegexRequirement(
            "lanthi-ii-leader-cinnamycin",
            r"D.[DE]FR..L[LI]",
            score=3.0,
            region=RegexMatchRegion.N_TERMINAL,
        ),
        *LANTHIPEPTIDE_CORE_REQUIREMENTS,
    ),
    threshold=5.0,
    context=ContextScoring(),
    model=LanthipeptideModel(subclass="Class II"),
    core=LeaderTail(leader=(
        CleavageRule(
            ProfileRequirement(
                "lanthi-ii-cleavage-hmm",
                CLASS_II_PROFILE,
                threshold=-7.4,
            )
        ),
    )),
    display=LANTHIPEPTIDE_DISPLAY
)

CLASS_III_PROFILE = get_data_path("lanthipeptide", "class3.hmm")
CLASS_III_HMM = ProfileRequirement(
    "lanti-iii-leader-hmm", CLASS_III_PROFILE, threshold=-5.0,
)
CLASS_III_CLEAVAGE = ProfileRequirement(
    "lanthi-iii-cleavage-hmm", CLASS_III_PROFILE, threshold=-4.0
)

CLASS_III = RiPPType(
    name="lanthipeptide-class-iii",
    description="Lanthipeptide class III",
    products=frozenset({"lanthipeptide-class-iii"}),
    constraints=CandidateConstraints(
        min_length=20,
        max_length=100,
        anchor_domains=frozenset({"micKC"}),
    ),
    requirements=(
        CLASS_III_HMM,
        RegexRequirement(
            "lanthi-iii-leader-motif",
            r"[IL][LIVM][ED]L[QN]",
            score=3.0,
        ),
        *LANTHIPEPTIDE_CORE_REQUIREMENTS,
    ),
    threshold=5.0,
    context=ContextScoring(),
    model=LanthipeptideModel(subclass="Class III"),
    core=LeaderTail(leader=(
        CleavageRule(CLASS_III_CLEAVAGE, min_remaining=8),
    )),
    display=LANTHIPEPTIDE_DISPLAY,
)

CLASS_IV = RiPPType(
    name="lanthipeptide-class-iv",
    description="Lanthipeptide class IV",
    products=frozenset({"lanthipeptide-class-iv"}),
    constraints=CandidateConstraints(
        min_length=20,
        max_length=100,
        anchor_domains=frozenset({"LANC_like", "Pkinase"}),
    ),
    requirements=(
        CLASS_III_HMM,  # class IV can use the class III HMM
        RegexRequirement(
            "lanthi-iv-leader-motif",
            r"LL[AS]HL[HQ][AG]LP",
            score=3.0,
        ),
        *LANTHIPEPTIDE_CORE_REQUIREMENTS,
    ),
    threshold=6.0,
    context=ContextScoring(),
    model=LanthipeptideModel(subclass="Class IV"),
    core=LeaderTail(leader=(
        # we can recycle the class III cleavage as well
        CleavageRule(CLASS_III_CLEAVAGE, min_remaining=8),
    )),
    display=LANTHIPEPTIDE_DISPLAY,
)

CLASS_V_PROFILE = get_data_path("lanthipeptide", "PF28162.hmm")
CLASS_V_HMM = ProfileRequirement(
    "lanthi-v-leader-hmm", CLASS_V_PROFILE, threshold=27.0, weight=0.5,
)
CLASS_V_CLEAVAGE = RegexRequirement("lanthi-v-cacaoidin-cleavage", r"SS[AQ][AP]C", score=4.0,)

CLASS_V = RiPPType(
    name="lanthipeptide-class-v",
    description="Lanthipeptide class V",
    products=frozenset({"lanthipeptide-class-v"}),
    constraints=CandidateConstraints(
        min_length=20,
        max_length=100,
        anchor_domains=frozenset({"APH", "HopA1"}),
        max_distance_to_anchor=20_000,
    ),
    requirements=(
        CLASS_V_HMM,
        RegexRequirement(
            "lanthi-v-leader-motif",
            r"Y[AS]D[AV][DE][ED]L[NV]",
            score=4.0,
            region=RegexMatchRegion.N_TERMINAL,
        ),
        CLASS_V_CLEAVAGE,
    ),
    threshold=6.0,
    context=ContextScoring(),
    model=LanthipeptideModel(subclass="Class V"),
    core=LeaderTail(leader=(
        CleavageRule(CLASS_V_CLEAVAGE, anchor=CleavageAnchor.START, min_remaining=20),
    )),
    display=LANTHIPEPTIDE_DISPLAY,
)

LIPOLANTHINE_CORE = RegexRequirement(
    "lipolanthine-leader-motif",
    r"E..AS..S..C",
    score=5.0,
)

LIPOLANTHINE = RiPPType(
    name="lipolanthine",
    description="Lipolanthine",
    products=frozenset({"lipolanthine"}),
    constraints=CandidateConstraints(
        min_length=20,
        max_length=100,
        anchor_domains=frozenset({"micKC"}),
    ),
    requirements=(
        LIPOLANTHINE_CORE,
        *LANTHIPEPTIDE_CORE_REQUIREMENTS,
    ),
    threshold=5.0,
    context=ContextScoring(),
    model=LanthipeptideModel(subclass="Lipolanthine"),
    core=LeaderTail(leader=(
        CleavageRule(
            LIPOLANTHINE_CORE,
            anchor=CleavageAnchor.START,
            offset=3,
            min_remaining=8,
        ),
    )),
    display=LANTHIPEPTIDE_DISPLAY,
)
