# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Compound metadata for the subcluster detection module """

from dataclasses import dataclass
from typing import Optional

from antismash.common import json

from .signatures import _get_db_path


@dataclass(frozen=True)
class CompoundInfo:
    """ Chemical metadata associated with a subcluster rule

        Attributes:
            name: the name of the compound
            smiles: the SMILES string of the compound, if one is known
            classification: the chemical classes the compound belongs to
    """
    name: str
    smiles: Optional[str]
    classification: list[str]


_COMPOUND_CACHE: dict[str, CompoundInfo] = {}


def _ensure_compounds_loaded() -> None:
    """ Loads the compound details from disk into the cache, if not already loaded """
    if _COMPOUND_CACHE:
        return
    _COMPOUND_CACHE.update(_read_compounds())


def get_compound(rule_name: str) -> CompoundInfo:
    """ Returns the compound metadata for a single rule, loading the details
        from disk on the first call

        Every rule is expected to have a matching entry in the details file.

        Arguments:
            rule_name: the name of the detection rule

        Returns:
            the compound associated with the rule
    """
    _ensure_compounds_loaded()
    return _COMPOUND_CACHE[rule_name]


def _read_compounds(detail_file: str = "") -> dict[str, CompoundInfo]:
    """ Parses a compound details file into a mapping of rule name to compound

        The file is expected to be tab separated, each row being a single
        compound with the columns: rule name, compound name, SMILES string, and
        a semicolon separated classification. Lines starting with '#' are
        treated as comments and ignored.

        Arguments:
            detail_file: the path of the file to parse, if not the default

        Returns:
            a dictionary mapping rule name to the relevant compound
    """
    if not detail_file:
        detail_file = _get_db_path("compounds.json")
    with open(detail_file, encoding="utf-8") as handle:
        data = json.load(handle)
    return {key: CompoundInfo(**val) for key, val in data.items()}
