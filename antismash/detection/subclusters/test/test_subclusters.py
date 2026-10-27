# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import unittest
from unittest.mock import Mock, patch

from antismash.config import build_config, destroy_config, update_config
from antismash.common.errors import RegionRegenerationError
from antismash.common.secmet.test.helpers import DummyRecord
from antismash.detection import subclusters
from antismash.detection.subclusters import SubRegionMode as Mode
from antismash.detection.subclusters.results import (
    RuleDetectionResults,
    SubclusterDetectionResults,
)
from antismash.detection.subclusters.ruleset import get_ruleset


def build_options(mode=Mode.CLIP):
    return build_config(["--subclusters", "--subclusters-region-mode", str(mode)],
                        isolated=True, modules=[subclusters])


def build_results(mode=Mode.CLIP, rule_names=None, **kwargs):
    if rule_names is None:
        rule_names = sorted(get_ruleset().get_rule_names())
    result = {
        "schema_version": SubclusterDetectionResults.schema_version,
        "subregion_mode": str(mode),
        "rule_names": rule_names,
        "rule_results": Mock(),
    }
    result.update(kwargs)
    return result


class TestCheckOptions(unittest.TestCase):
    def setUp(self):
        self.options = build_config(["--subclusters"], isolated=True, modules=[subclusters])

    def tearDown(self):
        destroy_config()

    def test_valid(self):
        for mode in subclusters.SubRegionMode:
            update_config({"subclusters_subregion_mode": str(mode)})
            assert subclusters.check_options(self.options) == []

    def test_unknown_mode(self):
        update_config({"subclusters_subregion_mode": "unknown"})
        errors = subclusters.check_options(self.options)
        assert errors == ["Unknown subcluster region mode: unknown"]


class TestRegenerate(unittest.TestCase):
    def setUp(self):
        self.options = build_config([], isolated=True, modules=[subclusters])
        self.record = DummyRecord()

    def tearDown(self):
        destroy_config()

    def regenerate(self, results, options, record=None):
        if record is None:
            record = self.record
        return subclusters.regenerate_previous_results(results, record, options)

    def test_empty(self):
        assert self.regenerate({}, self.options) is None

    def test_mode_changes(self):
        def run_modes(previous, current):
            update_config({"subclusters": False, "subclusters_subregion_mode": current})
            results = build_results(mode=previous, record_id=self.record.id)
            # since it's explicitly disabled during reuse, all previous results are fine
            assert self.regenerate(results, self.options)

            # but if it's enabled, then they must match
            update_config({"subclusters": True})
            results = build_results(mode=previous, record_id=self.record.id)
            with self.assertRaises(RegionRegenerationError):
                subclusters.regenerate_previous_results(results, self.record, self.options)

        for current in Mode:
            for previous in Mode:
                if current == previous:
                    continue
                mock = Mock(spec=SubclusterDetectionResults)
                mock.subregion_mode = previous
                mock.rule_names = []
                with patch.object(SubclusterDetectionResults, "from_json", return_value=mock):
                    with patch.object(subclusters, "_do_rules_match_current", return_value=True):
                        run_modes(previous, current)

    def test_rule_results_schema_changed(self):
        with patch.object(RuleDetectionResults, "from_json", return_value=None):
            assert SubclusterDetectionResults.from_json(build_results(mode=Mode.CLIP),
                                                        build_options(mode=Mode.CLIP)) is None

    def test_rules_changed(self):
        self.options = build_options(mode=Mode.EXTEND)
        results = build_results(mode=Mode.EXTEND, rule_names=["not-a-rule"])
        with patch.object(RuleDetectionResults, "from_json", return_value=None):
            assert SubclusterDetectionResults.from_json(results, self.options) is None

        faked = Mock(spec=SubclusterDetectionResults,
                     rule_names=["different"], subregion_mode=Mode.EXTEND)
        with patch.object(RuleDetectionResults, "from_json", return_value=Mock()):
            with patch.object(SubclusterDetectionResults, "from_json", return_value=faked):
                with patch.object(subclusters, "_do_rules_match_current", return_value=False):
                    with self.assertRaisesRegex(RegionRegenerationError, "rules changed"):
                        self.regenerate(results, self.options)

    def test_regeneration_failure_recovery(self):
        results = build_results(mode=Mode.CLIP, rule_names=["dummy"])
        update_config({"subclusters_region_mode": Mode.CLIP})
        with patch.object(SubclusterDetectionResults, "from_json", return_value=None):
            for mode in [Mode.CREATE, Mode.EXTEND]:
                results["subregion_mode"] = str(mode)
                with self.assertRaises(RegionRegenerationError):
                    self.regenerate(results, build_options(mode=mode))
