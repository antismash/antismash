# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Detection of subclusters, i.e. sets of genes responsible for producing a
    specific chemical moiety
"""
from typing import Any, Iterable, Optional

from antismash.common import hmmer, path
from antismash.common.errors import RegionRegenerationError
from antismash.common.hmm_rule_parser.cluster_prediction import detect_protoclusters_and_signatures
from antismash.common.secmet import Record
from antismash.config import ConfigType, get_config
from antismash.config.args import ModuleArgs
from antismash.detection import DetectionStage

from .predictions import build_predictions
from .results import SubclusterDetectionResults
from .ruleset import get_ruleset
from .signatures import get_aggregate_hmm_file, get_details_file, get_signatures
from .subregions import SubRegionMode, build_subregions
from .html_output import generate_html, will_handle, generate_javascript_data  # noqa: F401

NAME = "subclusters"
SHORT_DESCRIPTION = "Detects subclusters for specific chemical moieties, e.g. precursor molecules."
DETECTION_STAGE = DetectionStage.AREA_FORMATION


def get_arguments() -> ModuleArgs:
    """ Constructs commandline arguments and options for this module

        Returns:
            an empty or populated set of module arguments
    """
    args = ModuleArgs("Subcluster detection options", "subclusters")

    args.add_analysis_toggle(
        "--subclusters",
        dest="subclusters",
        default=False,
        action="store_true",
        help="Run Subcluster detection.",
    )
    args.add_option(
        "version",
        dest="version",
        type=str,
        default="latest",
        help="Subclusters database version to use (e.g. 2.0) (default: %(default)s)."
    )
    args.add_option(
        "region-mode",
        dest="subregion_mode",
        type=SubRegionMode,
        choices=list(SubRegionMode),
        default=SubRegionMode.CLIP,
        help=(
            "How far detected subclusters may influence region formation. "
            "The 'clip' option keeps only the part of a subcluster "
            "overlapping an area found by another detection module, "
            "truncated to that area, so regions can never grow. The "
            "'extend' option keeps overlapping subclusters in full, so "
            "they can extend an existing region. The 'create' option keeps "
            "every subcluster in full, so they can also create "
            "standalone regions. (default: %(default)s)."
        )
    )
    return args


def check_options(options: ConfigType) -> list[str]:
    """ Checks the options to see if there are any issues before
        running any analyses
    """
    errors = []
    try:
        SubRegionMode(options.subclusters_subregion_mode)
    except ValueError:
        errors.append(f"Unknown subcluster region mode: {options.subclusters_subregion_mode}")
    try:
        path.find_versioned_database(options.database_dir, "subclusters",
                                     version=options.subclusters_version)
    except FileNotFoundError as err:
        errors.append(str(err))

    return errors


def is_enabled(options: ConfigType) -> bool:
    """ Uses the supplied options to determine if the module should be run """
    return options.subclusters and not options.is_module_excluded(NAME)


def prepare_data(logging_only: bool = False) -> list[str]:
    """ Ensures packaged data is fully prepared

        Aggregates the individual subcluster HMM signatures into a single
        combined profile database and presses it with hmmpress, regenerating
        whenever it is missing or out of date.

        Arguments:
            logging_only: whether to return error messages instead of raising exceptions

        Returns:
            a list of error messages (only if logging_only is True)
    """
    failure_messages: list[str] = []

    if "mounted_at_runtime" in get_config().database_dir:
        return failure_messages

    # check that the signature details are readable and well-formatted
    try:
        signatures = get_signatures()
    except ValueError as err:
        if not logging_only:
            raise
        return [str(err)]
    hmm_files = [signature.hmm_file for signature in signatures.values()]
    details_file = get_details_file()
    aggregate_file = get_aggregate_hmm_file()

    # aggregate_profiles only compares the aggregate against the profiles it was built
    # from, so changes to the details describing them have to be caught here instead
    force_replace = path.is_outdated([aggregate_file], [details_file])

    failure_messages.extend(hmmer.aggregate_profiles(
        aggregate_file, hmm_files, force_replace=force_replace, return_not_raise=logging_only)
        )

    return failure_messages


def check_prereqs(options: ConfigType) -> list[str]:
    """ Checks that the required executables are available and that the
        packaged data is prepared
    """
    failure_messages = []
    for binary_name in ["hmmsearch", "hmmpress"]:
        if binary_name not in options.executables:
            failure_messages.append(f"Failed to locate executable for {binary_name!r}")

    # no point checking the data if we can't use it
    if failure_messages:
        return failure_messages

    failure_messages.extend(prepare_data(logging_only=True))

    return failure_messages


def _do_rules_match_current(rule_names: Iterable[str]) -> bool:
    """ A small abstraction to allow for easier testing without loading rules
        from disk.
    """
    return set(rule_names) == get_ruleset().get_rule_names()


def regenerate_previous_results(results: dict[str, Any], record: Record,
                                options: ConfigType) -> Optional[SubclusterDetectionResults]:
    """ Regenerates previous results, if they are still compatible with the
        current options

        Since regions are rebuilt from scratch when reusing results, any change
        that could alter region formation would leave other modules' results
        incompatible.

        Arguments:
            results: the JSON representation of the previous results
            record: the record the results were generated for
            options: the current antiSMASH config

        Returns:
            the regenerated results, or None if there are no previous results
            and they were discarded so that detection is rerun
    """
    if not results:
        return None

    mode = options.subclusters_subregion_mode

    regenerated = SubclusterDetectionResults.from_json(results, record)
    # the only valid case for discarding results is if they were in clip mode
    if regenerated is None:
        if results.get("subregion_mode") == SubRegionMode.CLIP:
            return None
        raise RegionRegenerationError(
            "Subcluster results invalid"
        )

    # if not explicitly enabled for this run, then it's fine for modes and rules to differ
    if not is_enabled(options):
        return regenerated

    if regenerated.subregion_mode != mode:
        raise RegionRegenerationError(
            f"Subcluster region mode changed from {regenerated} to {mode}"
        )

    if not _do_rules_match_current(regenerated.rule_names):
        raise RegionRegenerationError(
            "Subcluster rules changed"
        )

    return regenerated


def run_on_record(record: Record, previous_results: Optional[SubclusterDetectionResults],
                  options: ConfigType) -> SubclusterDetectionResults:
    """ Runs subcluster detection over the given record """
    if previous_results:
        return previous_results

    ruleset = get_ruleset()
    rule_results = detect_protoclusters_and_signatures(record, ruleset)
    # the shared detection labels protoclusters as "rule-based-clusters", so use this module's name
    for protocluster in rule_results.protoclusters:
        protocluster.tool = rule_results.tool

    predictions = build_predictions(rule_results)

    subregion_mode = SubRegionMode(options.subclusters_subregion_mode)
    subregions = build_subregions(record, rule_results.protoclusters,
                                  tool=rule_results.tool, mode=subregion_mode)

    return SubclusterDetectionResults(
        record_id=record.id,
        rule_results=rule_results,
        rule_names=ruleset.get_rule_names(),
        subregion_mode=subregion_mode,
        predictions=predictions,
        subregions=subregions,
    )
