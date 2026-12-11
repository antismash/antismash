# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Qualifiers to contain extra annotations for RiPP prepeptides
"""

import json
import string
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
