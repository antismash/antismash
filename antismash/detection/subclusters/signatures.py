# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" HMM signatures for the subcluster detection module """

import os
from typing import Any, Optional

from antismash.common import json, path
from antismash.common.signature import HmmSignature
from antismash.config import get_config

DETAILS_FILE = "profiles.json"
AGGREGATE_HMM_FILE = "seeds.hmm"

_SIGNATURE_CACHE: dict[str, "SubclusterHmmSignature"] = {}


class SubclusterHmmSignature(HmmSignature):
    """ An HMM signature, extended with the accession of the source profile, if it has one """

    def __init__(self, name: str, description: str, cutoff: int,
                 hmm_path: str, seed_count: int = 0, *,
                 accession: Optional[str] = None) -> None:
        super().__init__(name, description, cutoff, hmm_path, seed_count)
        self.accession = accession

    def to_json(self) -> dict[str, Any]:
        """ Serialises the signature into JSON """
        data = {
            "name": self.name,
            "description": self.description,
            "cutoff": self.cutoff,
            "hmm_path": self.path,
        }
        if self.seed_count:
            data["seed_count"] = self.seed_count
        if self.accession:
            data["accession"] = self.accession
        return data


def _get_db_path(*additional: str) -> str:
    config = get_config()
    version = config.subclusters_version
    db_dir = path.find_versioned_database(config.database_dir, "subclusters", version=version)
    return os.path.join(db_dir, *additional)


def _ensure_signatures_loaded() -> None:
    """ Loads the subcluster HMM signatures from disk into the cache, if not
        already loaded
    """
    if _SIGNATURE_CACHE:
        return
    details_path = get_details_file()
    signatures = _read_signatures(details_path)
    _SIGNATURE_CACHE.update((signature.name, signature) for signature in signatures)
    if len(_SIGNATURE_CACHE) != len(signatures):
        raise ValueError(f"Duplicate signature names in {details_path}")


def get_details_file() -> str:
    """ Returns the expected path to the profile details file, using the current settings
    """
    return _get_db_path(DETAILS_FILE)


def get_aggregate_hmm_file() -> str:
    """ Returns the expected path to the aggregated profiles file, using the current settings
    """
    return _get_db_path(AGGREGATE_HMM_FILE)


def get_signatures() -> dict[str, SubclusterHmmSignature]:
    """ Returns all subcluster HMM signatures, loading them from disk on the
        first call

        Returns:
            a dictionary mapping signature name to the relevant signature
    """
    _ensure_signatures_loaded()
    return _SIGNATURE_CACHE


def _read_signatures(detail_file: str) -> list[SubclusterHmmSignature]:
    """ Reads subcluster HMM signatures from a file

        Arguments:
            detail_file: the path of the file to parse

        Returns:
            a list of SubclusterHmmSignatures
    """
    data_base_dir = os.path.dirname(detail_file)
    signatures = []
    with open(detail_file, encoding="utf-8") as handle:
        data: list[dict[str, Any]] = json.load(handle)  # type: ignore  # JSON can also be a list
    for entry in data:
        entry["hmm_path"] = os.path.join(data_base_dir, entry["hmm_path"])
        signatures.append(SubclusterHmmSignature(**entry))
    return signatures
