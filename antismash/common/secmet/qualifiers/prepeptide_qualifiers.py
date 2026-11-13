# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Qualifiers to contain extra annotations for RiPP prepeptides
"""

import json
import string
from typing import Dict, List, Optional, Type
from urllib.parse import quote, unquote

DetailScalar = str | int | float | bool
DetailValue = DetailScalar | list[DetailScalar]

RIPP_DETAIL_QUALIFIER = "ripp_detail"
# printable ASCII other than whitespace and the escape character itself
_SAFE_CHARACTERS = string.punctuation.replace("%", "")


def check_details(details: dict[str, DetailValue]) -> None:
    """ Checks that the given type-specific RiPP details, e.g. the number of
        bridges or a macrocycle size, can be stored as qualifiers.
        Values must be simple scalars or lists of simple scalars.

        Arguments:
            details: a dictionary mapping detail name to value

        Raises:
            ValueError: if a name is empty or contains '=' or whitespace
            TypeError: if a value is of an unsupported type
    """
    for key, value in details.items():
        if not key or "=" in key or any(char.isspace() for char in key):
            raise ValueError(f"RiPP detail names must be non-empty, without '=' or whitespace: {key!r}")
        for item in value if isinstance(value, list) else [value]:
            if not isinstance(item, (str, int, float, bool)):
                raise TypeError(f"invalid type for RiPP detail {key!r}: {type(item)}")


def _encode_detail_value(value: DetailValue) -> str:
    """ Encodes a detail value as text, in a way that can be decoded back to
        the same value and type. Strings are kept as they are for readability,
        unless they would otherwise be decoded as a different type.

        The result never contains whitespace, as GenBank writers insert
        whitespace when wrapping long lines, which then has to be stripped
        when reading. Whitespace, '%', and non-ASCII characters are
        percent-encoded.
    """
    text = None
    if isinstance(value, str):
        try:
            json.loads(value)
        except ValueError:
            text = value
    if text is None:
        text = json.dumps(value, separators=(",", ":"))
    return quote(text, safe=_SAFE_CHARACTERS)


def _decode_detail_value(text: str) -> DetailValue:
    """ Decodes a detail value as encoded by _encode_detail_value() """
    text = unquote(text)
    try:
        return json.loads(text)
    except ValueError:
        return text


def details_to_qualifiers(details: dict[str, DetailValue]) -> dict[str, list[str]]:
    """ Builds biopython-style qualifiers from the given RiPP details

        Arguments:
            details: a dictionary mapping detail name to value

        Returns:
            a dictionary of qualifiers, empty if there are no details
    """
    if not details:
        return {}
    return {RIPP_DETAIL_QUALIFIER: [f"{key}={_encode_detail_value(value)}" for key, value in details.items()]}


def details_from_qualifiers(qualifiers: dict[str, list[str]]) -> dict[str, DetailValue]:
    """ Rebuilds RiPP details from biopython-style qualifiers, as built by
        details_to_qualifiers(). The relevant qualifiers are removed.

        Arguments:
            qualifiers: the qualifiers to rebuild from

        Returns:
            a dictionary mapping detail name to value
    """
    details = {}
    for text in qualifiers.pop(RIPP_DETAIL_QUALIFIER, []):
        # names and encoded values never contain whitespace, so any present
        # was added by line wrapping
        text = "".join(text.split())
        if "=" not in text:
            raise ValueError(f"invalid {RIPP_DETAIL_QUALIFIER} qualifier value: {text!r}")
        key, value = text.split("=", 1)
        details[key] = _decode_detail_value(value)
    return details


class RiPPQualifier:
    """ A generic qualifier for RiPP annotations """
    __slots__ = ["rodeo_score"]

    def __init__(self, rodeo_score: int = 0) -> None:
        if not isinstance(rodeo_score, int):
            raise TypeError(f"RODEO score must be an int, not {type(rodeo_score)}")
        self.rodeo_score = rodeo_score

    def to_biopython_qualifiers(self) -> Dict[str, List[str]]:
        """ Generate a biopython-like dictionary of qualifiers containing the
            information from this qualifier
        """
        return {"RODEO_score": [str(self.rodeo_score)]}

    @classmethod
    def from_biopython_qualifiers(cls, qualifiers: Dict[str, List[str]]) -> "RiPPQualifier":
        """ Rebuilds an instance of this qualifier from a biopython-like dictionary
            of qualifiers. Removes the relevant sections of the qualifiers. """
        return cls(int(qualifiers.pop("RODEO_score")[0]))


class LanthiQualifier(RiPPQualifier):
    """ A qualifier for lanthipeptide-specific annotations """
    __slots__ = ["lan_bridges", "aminovinyl_group", "chlorinated", "oxygenated", "lactonated"]

    def __init__(self, lan_bridges: int, rodeo_score: int,
                 aminovinyl_group: bool, chlorinated: bool, oxygenated: bool,
                 lactonated: bool) -> None:
        super().__init__(rodeo_score)
        self.lan_bridges = lan_bridges
        self.aminovinyl_group = aminovinyl_group
        self.chlorinated = chlorinated
        self.oxygenated = oxygenated
        self.lactonated = lactonated

    def get_modifications(self) -> List[str]:
        """ Returns the various modifications of the lanthipeptide
        """
        mods = []
        if self.aminovinyl_group:
            mods.append("AviCys")
        if self.chlorinated:
            mods.append("Cl")
        if self.oxygenated:
            mods.append("OH")
        if self.lactonated:
            mods.append("Lac")
        return mods

    def to_biopython_qualifiers(self) -> Dict[str, List[str]]:
        qualifiers = super().to_biopython_qualifiers()
        qualifiers["number_of_bridges"] = [str(self.lan_bridges)]
        mods = self.get_modifications()
        if mods:
            qualifiers["predicted_additional_modifications"] = mods
        return qualifiers

    @classmethod
    def from_biopython_qualifiers(cls, qualifiers: Dict[str, List[str]]) -> "LanthiQualifier":
        mods = qualifiers.pop("predicted_additional_modifications", [])
        aminovinyl = "AviCys" in mods
        chlorinated = "Cl" in mods
        oxygenated = "OH" in mods
        lactonated = "Lac" in mods
        return cls(int(qualifiers.pop("number_of_bridges")[0]),
                   int(qualifiers.pop("RODEO_score")[0]),
                   aminovinyl, chlorinated, oxygenated, lactonated)


class ThioQualifier(RiPPQualifier):
    """ A qualifier for thiopeptide-specific annotations """
    __slots__ = ["amidation", "macrocycle", "core_features", "mature_weights"]

    def __init__(self, rodeo_score: int, amidation: bool, macrocycle: str,
                 core_features: str, mature_weights: List[float]) -> None:
        super().__init__(rodeo_score)
        self.amidation = amidation
        self.macrocycle = macrocycle
        self.core_features = core_features
        self.mature_weights = mature_weights

    @property
    def tail_reaction(self) -> str:
        """ The tail reaction of a thiopeptide if present """
        if self.amidation:
            return "dealkylation of C-Terminal residue; amidation"
        return ''

    def to_biopython_qualifiers(self) -> Dict[str, List[str]]:
        qualifiers = super().to_biopython_qualifiers()
        qualifiers.update({
            "macrocycle": [self.macrocycle],
            "core_features": [self.core_features],
            "mature_weights": [str(weight) for weight in self.mature_weights],
        })
        if self.amidation:
            qualifiers["tail_reaction"] = [self.tail_reaction]
        return qualifiers

    @classmethod
    def from_biopython_qualifiers(cls, qualifiers: Dict[str, List[str]]) -> "ThioQualifier":
        weights = [float(weight) for weight in qualifiers.pop("mature_weights")]
        return cls(int(qualifiers.pop("RODEO_score")[0]),
                   qualifiers.pop("tail_reaction", [""])[0].endswith("amidation"),
                   qualifiers.pop("macrocycle")[0],
                   qualifiers.pop("core_features")[0],
                   weights)


class LassoQualifier(RiPPQualifier):
    """ A qualifier for lassopeptide-specific annotations """
    def __init__(self, rodeo_score: int, num_bridges: int,
                 macrolactam: str, cut_mass: float, cut_weight: float) -> None:
        super().__init__(rodeo_score)
        self.num_bridges = num_bridges
        self.macrolactam = macrolactam
        self.cut_mass = cut_mass
        self.cut_weight = cut_weight

    def to_biopython_qualifiers(self) -> Dict[str, List[str]]:
        qualifiers = super().to_biopython_qualifiers()
        qualifiers.update({
            "number_of_bridges": [str(self.num_bridges)],
            "macrolactam": [self.macrolactam],
            "cut_mass": [str(self.cut_mass)],
            "cut_weight": [str(self.cut_weight)],
        })
        return qualifiers

    @classmethod
    def from_biopython_qualifiers(cls, qualifiers: Dict[str, List[str]]) -> "LassoQualifier":
        return cls(int(qualifiers.pop("RODEO_score")[0]),
                   int(qualifiers.pop("number_of_bridges")[0]),
                   qualifiers.pop("macrolactam")[0],
                   float(qualifiers.pop("cut_mass")[0]),
                   float(qualifiers.pop("cut_weight")[0]))


def rebuild_qualifier(data: Dict[str, List[str]], kind: str) -> Optional[RiPPQualifier]:
    """ Rebuilds a relevant RiPPQualifier for the given kind from the provided
        biopython qualifiers.

        Removes used portions the qualifiers.

        Arguments:
            data: the qualifiers in biopython format
            kind: the peptide class

        Returns:
            a RiPPQualifier subclass matching the peptide class provided
    """
    if not data or "RODEO_score" not in data:
        return None
    classes: Dict[str, Type[RiPPQualifier]] = {
        "lanthipeptide": LanthiQualifier,
        "thiopeptide": ThioQualifier,
        "lassopeptide": LassoQualifier,
    }
    if kind not in classes:
        raise ValueError(f"no known qualifier builder for prepeptide kind: {kind}")
    return classes[kind].from_biopython_qualifiers(data)
