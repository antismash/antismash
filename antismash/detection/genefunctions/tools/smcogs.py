# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" The classification section of the smCOG module. Categorises gene function
    according to a curated set of HMM profiles.
"""

from dataclasses import dataclass
import os
from typing import Any, Iterable, Optional, Self

from antismash.common import hmmer, json, path
from antismash.common.secmet import CDSFeature, ECGroup, GeneFunction
from antismash.config import ConfigType, get_config
from antismash.config.args import ModuleArgs

from .core import HMMFunctionResults as Results, HMMHit, Tool, scan_profiles_for_functions

DATABASE_NAME = "smcogs.hmm"
METADATA_NAME = "cog_annotations.json"
TOOL_NAME = "smcogs"


@dataclass
class SmcogProfile:
    """ A container for all information regarding a profile """
    id: str
    description: str
    function: GeneFunction
    groups: list[ECGroup]
    subfunctions: list[str]

    @classmethod
    def from_json(cls, data: dict[str, Any]) -> Self:
        """ Reconstructs an instance from JSON """
        return cls(
            id=data["id"],
            description=data["description"],
            function=GeneFunction(data["function"]),
            groups=[ECGroup(g) for g in data["groups"]],
            subfunctions=data["subfunctions"],
        )


@dataclass
class SmcogMetadata:
    """ A container for SMCoG data """
    version: str
    profiles: list[SmcogProfile]

    @classmethod
    def from_json(cls, data: dict[str, Any]) -> Self:
        """ Reconstructs an instance from JSON """
        return cls(
            version=data["version"],
            profiles=[SmcogProfile.from_json(p) for p in data["profiles"]],
        )


def _load_profiles(database_dir: str) -> dict[str, SmcogProfile]:
    """ Load the smCOG metadata from a file.

        Arguments:
            database_dir: the database directory containing the metadata

        Returns:
             a dictionary mapping smCOG id to its matching SmcogProfile
    """
    mapping = {}
    with open(os.path.join(database_dir, METADATA_NAME), "rb") as handle:
        data = json.loads(handle.read())
    metadata = SmcogMetadata.from_json(data)

    for profile in metadata.profiles:
        mapping[profile.id] = profile

    return mapping


def add_arguments(args: ModuleArgs) -> None:
    """ Adds additional command-line arguments to the given argument group """
    args.add_option(
        "smcogs-version",
        dest="smcogs_version",
        type=str,
        default="latest",
        help="SMCoGs database version to use (e.g. 2.0) (default: %(default)s)."
    )


def check_prereqs(options: ConfigType) -> list[str]:
    """ Check all prerequisites are satisfied
    """
    failure_messages = []

    for binary_name in ['hmmscan', 'hmmpress']:
        if binary_name not in options.executables:
            failure_messages.append(f"Failed to locate file: {binary_name!r}")
    failure_messages.extend(prepare_data(logging_only=True))
    return failure_messages


def classify(cds_features: Iterable[CDSFeature],
             options: ConfigType) -> Results:  # pylint: disable=unused-argument  # classify() is an API
    """ Finds possible classifications for the provided CDS features.

        Arguments:
            cds_features: a list of CDSFeatures to classify
            options: the current run options

        Returns:
            a results instance with best hits and classification for each CDS
    """
    database_dir = os.path.join(get_database_dir(options))
    hmm = os.path.join(database_dir, DATABASE_NAME)
    hits: dict[str, HMMHit] = scan_profiles_for_functions(cds_features, hmm,
                                                          hmmscan_opts=["-E", "1E-16"])
    profiles = _load_profiles(database_dir)
    function_mapping = {}
    group_mapping = {}
    subfunction_mapping = {}
    for cds_name, hit in hits.items():
        # pull out the identifier by itself
        smcog_id = hit.reference_id.split(":", 1)[0]
        hit.reference_id = smcog_id
        profile = profiles[smcog_id]
        hit.description = profile.description
        hit.subfunctions = profile.subfunctions
        function_mapping[cds_name] = profile.function
        group_mapping[cds_name] = profile.groups
        subfunction_mapping[cds_name] = profile.subfunctions

    return Results(tool=TOOL_NAME, best_hits=hits, function_mapping=function_mapping,
                   group_mapping=group_mapping, subfunction_mapping=subfunction_mapping)


def get_database_dir(options: ConfigType) -> str:
    """ Finds the latest SMCoGs database directory.

        Arguments:
            options: the global options

        Returns:
            the path to the directory of the requested or latest version
    """
    return path.find_versioned_database(options.database_dir, "smcogs",
                                        version=options.genefunctions_smcogs_version,
                                        required_file_pattern="smcogs.hmm")


def prepare_data(logging_only: bool = False) -> list[str]:
    """ Ensures tool data is fully prepared

        Arguments:
            logging_only: whether to return error messages instead of raising exceptions

        Returns:
            a list of error messages (only if logging_only is True)
    """
    failures: list[str] = []
    config = get_config()
    if "mounted_at_runtime" in config.database_dir:
        return failures
    try:
        hmm = os.path.join(get_database_dir(config), DATABASE_NAME)
    except FileNotFoundError as err:
        failures.append(str(err))
        return failures
    failures.extend(hmmer.ensure_database_pressed(hmm, return_not_raise=logging_only))
    metadata = os.path.join(get_database_dir(config), METADATA_NAME)
    if not os.path.isfile(metadata) and os.access(metadata, os.R_OK):
        failures.append(f"Could not open metadata file for reading: {metadata}")
    return failures


def regenerate_results(data: Optional[dict[str, Any]]) -> Optional[Results]:
    """ Regenerates the tool's results from the given data """
    if not data:
        return None
    return Results.from_json(data)


TOOL = Tool(
    name=TOOL_NAME,
    check_prereqs=check_prereqs,
    classify=classify,
    prepare_data=prepare_data,
    add_arguments=add_arguments,
)
