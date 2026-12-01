# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

""" Checks that all discovered RiPP types are valid and, together, consistent
    with the RiPP detection rules of hmm_detection.
"""

from functools import cache

import pytest

from antismash.detection import hmm_detection
from antismash.modules.ripps.types import ALL_RIPPS

# RiPP detection rules without a RiPP type, so no precursor prediction.
# Remove entries from this set as types are added for them.
NO_PREDICTION_YET = frozenset({
    "RaS-RiPP",
    "archaeal-RiPP",
    "atropopeptide",
    "azole-containing-RiPP",
    "bottromycin",
    "crocagin",
    "cyanobactin",
    "cyclic-lactone-autoinducer",
    "darobactin",
    "epipeptide",
    "fungal-RiPP",
    "glycocin",
    "guanidinotides",
    "lanthipeptide-class-i",
    "lanthipeptide-class-ii",
    "lanthipeptide-class-iii",
    "lanthipeptide-class-iv",
    "lanthipeptide-class-v",
    "lassopeptide",
    "linaridin",
    "lipolanthine",
    "methanobactin",
    "microviridin",
    "proteusin",
    "ranthipeptide",
    "redox-cofactor",
    "sactipeptide",
    "spliceotide",
    "thioamitides",
    "triceptide",
})

NOT_APPLICCABLE = frozenset({
    "RRE-containing",
    "RiPP-like",
    "fungal-RiPP-like",
})


@cache
def get_ripp_rule_names() -> frozenset[str]:
    """ The names of all RiPP detection rules, at any strictness """
    return frozenset(rule.name for rule in hmm_detection._get_rules("loose") if rule.category == "RiPP")


def get_predicted_products() -> frozenset[str]:
    return frozenset(product for ripp_type in ALL_RIPPS.values() for product in ripp_type.products)


@pytest.mark.xfail(strict=True, reason="test is expected to fail until some RiPP types are implemented.")
def test_ripps_exist():
    assert ALL_RIPPS


@pytest.mark.parametrize("ripp_type", ALL_RIPPS.values(), ids=list(ALL_RIPPS))
def test_type_is_valid(ripp_type):
    assert ripp_type.validate() == []


@pytest.mark.parametrize("ripp_type", ALL_RIPPS.values(), ids=list(ALL_RIPPS))
def test_products_are_ripp_rules(ripp_type):
    unknown = ripp_type.products - get_ripp_rule_names()
    assert not unknown, f"products of {ripp_type.name} aren't RiPP detection rules: {sorted(unknown)}"


def test_ripp_rules_found():
    # guards against the coverage checks below passing because no rules were found
    assert get_ripp_rule_names()


def test_all_ripp_rules_covered():
    missing = get_ripp_rule_names() - get_predicted_products() - NO_PREDICTION_YET - NOT_APPLICCABLE
    assert not missing, f"RiPP rules without a type, add one or list them in NO_PREDICTION_YET: {sorted(missing)}"


def test_unpredicted_have_no_type():
    stale = (NO_PREDICTION_YET | NOT_APPLICCABLE) & get_predicted_products()
    assert not stale, f"remove these from NO_PREDICTION_YET, as they now have a type: {sorted(stale)}"


def test_unpredicted_are_ripp_rules():
    unknown = NO_PREDICTION_YET - get_ripp_rule_names()
    assert not unknown, f"remove these from NO_PREDICTION_YET, as they aren't RiPP rules: {sorted(unknown)}"
