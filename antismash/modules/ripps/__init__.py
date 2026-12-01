# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Precursor peptide prediction for all supported RiPP types """

from typing import Any

from antismash.common import comparippson
from antismash.common.errors import ResultsUnusableError
from antismash.common.secmet.record import Record
from antismash.config import ConfigType
from antismash.config.args import ModuleArgs
from antismash.modules.ripps.analysis import find_precursors
from antismash.modules.ripps.html_output import generate_html, will_handle
from antismash.modules.ripps.results import RiPPResults, get_comparippson_queries

from .types import ALL_RIPPS

NAME = "ripps"
SHORT_DESCRIPTION = "RiPP precursor peptide prediction"


def get_arguments() -> ModuleArgs:
    """ Build the args for the RiPPs module """
    args = ModuleArgs("Advanced options", "ripps", enabled_by_default=True)
    return args


def check_options(_options: ConfigType) -> list[str]:
    """ The RiPPs module currently has no options """
    return []


def prepare_data(logging_only: bool = False) -> list[str]:
    """ Ensures packaged data is fully prepared

        Arguments:
            logging_only: If True, only log the preparation steps, don't actually prepare the data.

        Returns:
            A list of warnings encountered during preparation.
    """
    warnings = comparippson.prepare_data(logging_only=logging_only)
    for ripp_type in ALL_RIPPS.values():
        warnings.extend(ripp_type.prepare_data(logging_only=logging_only))
    return warnings


def check_prereqs(options: ConfigType) -> list[str]:
    """ Checks the prereqs for the RiPPs module.
    """
    failure_messages = []

    binaries = ('hmmpfam2', "hmmscan", "hmmpress")
    for binary_name in binaries:
        if binary_name not in options.executables:
            failure_messages.append(f"Failed to locate executable for {binary_name!r}")

    failure_messages.extend(prepare_data(logging_only=True))
    failure_messages.extend(comparippson.check_prereqs(options))

    return failure_messages


def is_enabled(options: ConfigType) -> bool:
    """ Returns True if the RiPPs module is enabled """
    return options.ripps_enabled and not options.is_module_excluded(NAME)


def regenerate_previous_results(previous: dict[str, Any], record: Record,
                                _options: ConfigType) -> RiPPResults | None:
    """ Rebuild the previous run results from a JSON object. """
    new_cds = previous.get("new_cds_features", {})
    added_orfs = any(new_cds.values())

    results = RiPPResults.from_json(previous, record)
    if results is None:
        if added_orfs:
            raise ResultsUnusableError(
                "The RiPPs module has changed and cannot regenerate previous results "
                "with ORFs detected by the RiPPs module."
            )
        return None

    orphaned = {
        name: features for name, features in new_cds.items()
        if name not in ALL_RIPPS and features
    }
    if orphaned:
        raise ResultsUnusableError(
            "The RiPPs module has changed and cannot regenerate previous results "
            f"with ORFs of type {sorted(orphaned.keys())} left behind."
        )

    if ALL_RIPPS.keys() - results.ripp_types:
        if added_orfs:
            raise ResultsUnusableError(
                "The RiPPs module has changed and cannot regenerate previous results "
                f"with new RiPP types {sorted(ALL_RIPPS.keys() - results.ripp_types)} added "
                "and ORFs detected by the RiPPs module"
            )
        return None

    return results


def run_on_record(record: Record, results: RiPPResults | None, options: ConfigType) -> RiPPResults:
    """ Runs the RiPP analysis over the given record unless there are existing results """
    if isinstance(results, RiPPResults):
        return results

    precursors = find_precursors(record, ALL_RIPPS.values())
    queries = get_comparippson_queries(precursors)
    comparippson_results = comparippson.compare_precursor_cores(queries, options)
    return RiPPResults(record.id, precursors, comparippson_results)


__all__ = [
    "NAME",
    "SHORT_DESCRIPTION",
    "check_options",
    "check_prereqs",
    "generate_html",
    "get_arguments",
    "is_enabled",
    "regenerate_previous_results",
    "run_on_record",
    "will_handle",
]
