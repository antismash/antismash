# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import json
import unittest
from unittest.mock import patch

import pytest

from antismash.common import comparippson
from antismash.common.comparippson.analysis import MultiDBResults
from antismash.common.errors import ResultsUnusableError
from antismash.config import build_config, destroy_config
from antismash.modules import ripps
from antismash.modules.ripps.results import RiPPResults
from antismash.modules.ripps.types import (
    ALL_RIPPS,
    CandidateConstraints,
    LeaderTail,
    RegexRequirement,
    RiPPType,
    Scoring,
)
from antismash.modules.ripps.types._base import LengthFallback

from .helpers import ANCHOR_DOMAIN, DEFAULT_PRODUCT, RecordBuilder

TEST_TYPE = RiPPType(
    name="test-type",
    description="a test type",
    constraints=CandidateConstraints(min_length=5, max_length=50,
                                     anchor_domains=frozenset({ANCHOR_DOMAIN})),
    scoring=Scoring(
        requirements=(RegexRequirement("ww", "WW", score=10.),),
        threshold=5.,
    ),
    products=frozenset({DEFAULT_PRODUCT}),
    core=LeaderTail(fallback=LengthFallback(0.5)),
)


@pytest.fixture(name="options")
def fixture_options():
    options = build_config([], isolated=True, modules=[ripps])
    yield options
    destroy_config()


def build_test_record():
    builder = RecordBuilder()
    builder.add_anchor(2000)
    builder.add_cds(1000, "M" + "WW" + "S" * 17, "prec")
    builder.add_cds(1200, "M" + "S" * 19, "not_prec")
    return builder.build()


class TestRun(unittest.TestCase):
    def setUp(self):
        types_patch = patch.dict(ALL_RIPPS, {TEST_TYPE.name: TEST_TYPE}, clear=True)
        types_patch.start()
        self.addCleanup(types_patch.stop)

        compare_patch = patch.object(comparippson, "compare_precursor_cores",
                                     return_value=MultiDBResults([], {}))
        self.compare = compare_patch.start()
        self.addCleanup(compare_patch.stop)

        self.options = build_config([], isolated=True, modules=[ripps])
        self.addCleanup(destroy_config)

        self.record = build_test_record()

    def test_finds_precursors(self):
        results = ripps.run_on_record(self.record, None, self.options)
        assert isinstance(results, RiPPResults)
        assert results.record_id == self.record.id
        assert [(p.cds.get_name(), p.ripp_type.name) for p in results.precursors] == [
            ("prec", TEST_TYPE.name)
        ]

    def test_cores_compared(self):
        results = ripps.run_on_record(self.record, None, self.options)
        queries = self.compare.call_args.args[0]
        expected = {core.sequence for p in results.precursors for core in p.cores}
        assert expected
        assert expected.issubset(set(queries.values()))

    def test_existing_results_reused(self):
        previous = RiPPResults(self.record.id, [])
        assert ripps.run_on_record(self.record, previous, self.options) is previous
        self.compare.assert_not_called()


class TestRegenerate(unittest.TestCase):
    def setUp(self):
        types_patch = patch.dict(ALL_RIPPS, {TEST_TYPE.name: TEST_TYPE}, clear=True)
        types_patch.start()
        self.addCleanup(types_patch.stop)

        compare_patch = patch.object(comparippson, "compare_precursor_cores",
                                     return_value=MultiDBResults([], {}))
        compare_patch.start()
        self.addCleanup(compare_patch.stop)

        self.options = build_config([], isolated=True, modules=[ripps])
        self.addCleanup(destroy_config)

        self.record = build_test_record()

        self.results = ripps.run_on_record(self.record, None, self.options)
        assert self.results.precursors
        self.data = json.loads(json.dumps(self.results.to_json()))

    def regenerate(self):
        return ripps.regenerate_previous_results(self.data, self.record, self.options)

    def add_orf(self, ripp_type=TEST_TYPE.name):
        # reuses an existing CDS's location, so the entry is valid if it's ever rebuilt
        cds = self.record.get_cds_by_name("prec")
        self.data["new_cds_features"].setdefault(ripp_type, []).append([str(cds.location), "prec"])

    def test_round_trip(self):
        regenerated = self.regenerate()
        assert isinstance(regenerated, RiPPResults)
        assert regenerated.precursors == self.results.precursors

    def test_no_orfs_stored(self):
        # every type has an entry, so an empty-but-present mapping must not count as ORFs
        assert self.data["new_cds_features"] == {TEST_TYPE.name: []}

    def test_other_record(self):
        self.record.id = "other"
        assert self.regenerate() is None

    def test_other_record_with_orfs(self):
        self.add_orf()
        self.record.id = "other"
        with self.assertRaises(ResultsUnusableError):
            self.regenerate()

    def test_schema_mismatch(self):
        self.data["schema_version"] = -1
        assert self.regenerate() is None

    def test_schema_mismatch_with_orfs(self):
        self.data["schema_version"] = -1
        self.add_orf()
        with self.assertRaisesRegex(ResultsUnusableError, "ORFs"):
            self.regenerate()

    def test_type_added(self):
        with patch.dict(ALL_RIPPS, {"new-type": TEST_TYPE}):
            assert self.regenerate() is None

    def test_type_added_with_orfs(self):
        self.add_orf()
        with patch.dict(ALL_RIPPS, {"new-type": TEST_TYPE}), \
                self.assertRaisesRegex(ResultsUnusableError, "new-type"):
            self.regenerate()

    def test_type_removed(self):
        self.data["ripp_types"].append("old-type")
        self.data["new_cds_features"]["old-type"] = []
        regenerated = self.regenerate()
        assert isinstance(regenerated, RiPPResults)
        assert "old-type" in regenerated.ripp_types

    def test_type_removed_with_orfs(self):
        self.data["ripp_types"].append("old-type")
        self.add_orf(ripp_type="old-type")
        with self.assertRaisesRegex(ResultsUnusableError, "old-type"):
            self.regenerate()


@pytest.mark.parametrize("binary", ["hmmscan", "hmmpress", "hmmpfam2"])
def test_prereqs_require_hmmer_binaries(options, binary):
    options.executables.__dict__.pop(binary, None)
    failures = ripps.check_prereqs(options)
    assert any(binary in failure for failure in failures), failures
