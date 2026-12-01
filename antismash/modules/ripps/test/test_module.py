# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import json
from unittest.mock import patch

import pytest

from antismash.common import comparippson
from antismash.common.comparippson.analysis import MultiDBResults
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


@pytest.fixture(autouse=True)
def registered_types():
    with patch.dict(ALL_RIPPS, {TEST_TYPE.name: TEST_TYPE}, clear=True):
        yield


@pytest.fixture(name="compare")
def fixture_compare():
    # comparippson needs blastp and its databases, which are out of scope here
    empty = MultiDBResults([], {})
    with patch.object(comparippson, "compare_precursor_cores", return_value=empty) as patched:
        yield patched


@pytest.fixture(name="record")
def fixture_record():
    builder = RecordBuilder()
    builder.add_anchor(2000)
    builder.add_cds(1000, "M" + "WW" + "S" * 17, "prec")
    builder.add_cds(1200, "M" + "S" * 19, "not_prec")
    return builder.build()


class TestRun:
    def test_finds_precursors(self, record, options, compare):  # pylint: disable=unused-argument
        results = ripps.run_on_record(record, None, options)
        assert isinstance(results, RiPPResults)
        assert results.record_id == record.id
        assert [(p.cds.get_name(), p.ripp_type.name) for p in results.precursors] == [
            ("prec", TEST_TYPE.name)
        ]

    def test_cores_compared(self, record, options, compare):
        results = ripps.run_on_record(record, None, options)
        compare.assert_called_once()
        queries = compare.call_args.args[0]
        expected = {core.sequence for p in results.precursors for core in p.cores}
        assert expected
        assert expected.issubset(set(queries.values()))

    def test_existing_results_reused(self, record, options, compare):
        previous = RiPPResults(record.id, [])
        assert ripps.run_on_record(record, previous, options) is previous
        compare.assert_not_called()


class TestRegenerate:
    def test_round_trip(self, record, options, compare):  # pylint: disable=unused-argument
        results = ripps.run_on_record(record, None, options)
        data = json.loads(json.dumps(results.to_json()))
        regenerated = ripps.regenerate_previous_results(data, record, options)
        assert isinstance(regenerated, RiPPResults)
        assert regenerated.precursors == results.precursors

    def test_other_record(self, record, options, compare):  # pylint: disable=unused-argument
        data = json.loads(json.dumps(ripps.run_on_record(record, None, options).to_json()))
        record.id = "other"
        assert ripps.regenerate_previous_results(data, record, options) is None


@pytest.mark.parametrize("binary", ["hmmscan", "hmmpress", "hmmpfam2"])
def test_prereqs_require_hmmer_binaries(options, binary):
    options.executables.__dict__.pop(binary, None)
    failures = ripps.check_prereqs(options)
    assert any(binary in failure for failure in failures), failures
