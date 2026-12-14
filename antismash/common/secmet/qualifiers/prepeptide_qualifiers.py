# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Qualifiers to contain extra annotations for RiPP prepeptides
"""

from collections.abc import Iterable, Iterator
from dataclasses import dataclass
import json
import string
from typing import Self
from urllib.parse import quote, unquote

from ..errors import SecmetInvalidInputError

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


@dataclass(frozen=True)
class RiPPAnnotation:
    """ The parts of a RiPP precursor, as predicted for a single RiPP type,
        that aren't cores. The cores are PrepeptideCore features, and the
        locations of these parts follow from the locations of those cores.

        Attributes:
            ripp_class: the RiPP type the precursor was predicted for
            score: the precursor score
            leader: the sequence before the first core, if any
            spacers: the sequences between cores, in order
            tail: the sequence after the last core, if any
    """
    ripp_class: str
    score: float
    leader: str = ""
    spacers: tuple[str, ...] = ()
    tail: str = ""

    def __post_init__(self) -> None:
        if not self.ripp_class or ":" in self.ripp_class or any(c.isspace() for c in self.ripp_class):
            raise ValueError(f"invalid RiPP class: {self.ripp_class!r}")
        if not all(self.spacers):
            raise ValueError("RiPP spacers cannot be empty")

    @classmethod
    def from_cores(cls, ripp_class: str, score: float, translation: str,
                   cores: Iterable[tuple[int, int]]) -> Self:
        """ Builds an annotation from the parts of the translation not covered by cores.

            Arguments:
                ripp_class: the RiPP type the precursor was predicted for
                score: the precursor score
                translation: the translation of the precursor CDS
                cores: the start and end of each core within the translation

            Returns:
                the annotation, with only the class and score if there are no cores
        """
        ordered = sorted(cores)
        if not ordered:
            return cls(ripp_class, score)
        spacers = []
        position = 0
        for start, end in ordered:
            if not 0 <= start < end <= len(translation):
                raise ValueError(f"core ({start}, {end}) outside translation of length {len(translation)}")
            if start < position:
                raise ValueError(f"core ({start}, {end}) overlaps the previous core")
            if position and start > position:
                spacers.append(translation[position:start])
            position = end
        return cls(
            ripp_class,
            score,
            leader=translation[:ordered[0][0]],
            spacers=tuple(spacers),
            tail=translation[position:],
        )

    def to_qualifiers(self, prefix: str = "") -> dict[str, list[str]]:
        """ Builds biopython-style qualifiers for the annotation.

            Arguments:
                prefix: a prefix for every value, e.g. to label the RiPP type

            Returns:
                a dictionary of qualifiers, without empty parts
        """
        qualifiers = {
            "ripp_class": [self.ripp_class],
            "ripp_score": [f"{prefix}{self.score:.2f}"],
        }
        if self.leader:
            qualifiers["ripp_leader"] = [f"{prefix}{self.leader}"]
        if self.spacers:
            qualifiers["ripp_spacer"] = [f"{prefix}{spacer}" for spacer in self.spacers]
        if self.tail:
            qualifiers["ripp_tail"] = [f"{prefix}{self.tail}"]
        return qualifiers


class RiPPAnnotations:
    """ The RiPP precursor annotations for a CDS feature, one per RiPP type.

        The qualifier values are prefixed with the RiPP type only when there
        is more than one type, since that is both rare and otherwise ambiguous.
    """
    QUALIFIERS = ("ripp_class", "ripp_score", "ripp_leader", "ripp_spacer", "ripp_tail")

    def __init__(self, annotations: Iterable[RiPPAnnotation] = ()) -> None:
        self._annotations: dict[str, RiPPAnnotation] = {}
        for annotation in annotations:
            self.add(annotation)

    def add(self, annotation: RiPPAnnotation) -> None:
        """ Adds an annotation for a RiPP type not yet annotated """
        if not isinstance(annotation, RiPPAnnotation):
            raise TypeError(f"expected {type(self)}, not {type(annotation)}")
        if annotation.ripp_class in self._annotations:
            raise ValueError(f"RiPP class already annotated: {annotation.ripp_class}")
        self._annotations[annotation.ripp_class] = annotation

    def __iter__(self) -> Iterator[RiPPAnnotation]:
        return iter(self._annotations.values())

    def __len__(self) -> int:
        return len(self._annotations)

    def to_qualifiers(self) -> dict[str, list[str]]:
        """ Builds biopython-style qualifiers for all annotations

            Returns:
                a dictionary of qualifiers, empty if there are no annotations
        """
        qualifiers: dict[str, list[str]] = {}
        multiple = len(self) > 1
        for annotation in self:
            prefix = f"{annotation.ripp_class}: " if multiple else ""
            for key, values in annotation.to_qualifiers(prefix).items():
                qualifiers.setdefault(key, []).extend(values)
        return qualifiers

    @classmethod
    def from_qualifiers(cls, qualifiers: dict[str, list[str]]) -> Self:
        """ Rebuilds the annotations from biopython-style qualifiers, as built by
            to_qualifiers(). The relevant qualifiers are removed.

            Arguments:
                qualifiers: the qualifiers to rebuild from

            Returns:
                the rebuilt qualifier, empty if there were no RiPP qualifiers
        """
        raw = {key: qualifiers.pop(key, []) for key in cls.QUALIFIERS}
        classes = raw["ripp_class"]
        if not classes:
            if any(raw.values()):
                raise SecmetInvalidInputError("RiPP qualifiers present without a ripp_class")
            return cls()

        # values never contain whitespace, so any present was added by line wrapping
        classes = ["".join(name.split()) for name in classes]
        if len(set(classes)) != len(classes):
            raise SecmetInvalidInputError(f"duplicate ripp_class qualifier values: {classes}")
        parts: dict[str, dict[str, list[str]]] = {name: {} for name in classes}
        for key in cls.QUALIFIERS[1:]:
            for text in raw[key]:
                name, value = classes[0], "".join(text.split())
                if len(classes) > 1:
                    name, sep, value = value.partition(":")
                    if not sep or name not in parts:
                        raise SecmetInvalidInputError(f"invalid {key} qualifier value: {text!r}")
                parts[name].setdefault(key, []).append(value)

        annotations = []
        for name, values in parts.items():
            if len(values.get("ripp_score", [])) != 1:
                raise SecmetInvalidInputError(f"RiPP class {name} requires exactly one ripp_score")
            for key in ["ripp_leader", "ripp_tail"]:
                if len(values.get(key, [])) > 1:
                    raise SecmetInvalidInputError(f"RiPP class {name} has multiple {key} qualifiers")
            annotations.append(RiPPAnnotation(
                name,
                float(values["ripp_score"][0]),
                leader=values.get("ripp_leader", [""])[0],
                spacers=tuple(values.get("ripp_spacer", [])),
                tail=values.get("ripp_tail", [""])[0],
            ))
        return cls(annotations)
