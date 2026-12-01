# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring,unbalanced-tuple-unpacking

import re
from dataclasses import replace
from unittest.mock import Mock, patch

import pytest

from antismash.common.comparippson.analysis import DBResults, MultiDBResults
from antismash.common.comparippson.test.test_analysis import (
    create_dummy_db,
    create_dummy_hit,
    create_dummy_segment,
)
from antismash.common.html_renderer import Markup
from antismash.common.layers import OptionsLayer, RecordLayer
from antismash.common.secmet import Record
from antismash.config import build_config, destroy_config
from antismash.modules import ripps
from antismash.modules.ripps import html_output
from antismash.modules.ripps.results import Precursor, RiPPResults
from antismash.modules.ripps.types import ALL_RIPPS
from antismash.modules.ripps.types._base import ColouredResidue, DisplayModifier

from .test_results import (
    MULTI,
    SINGLE,
    TYPE_A,
    TYPE_B,
    build_record,
    multi_core,
    single_core,
)


@pytest.fixture(autouse=True)
def registered_types():
    with patch.dict(ALL_RIPPS, {TYPE_A.name: TYPE_A, TYPE_B.name: TYPE_B}, clear=True):
        yield


@pytest.fixture(name="options")
def fixture_options():
    # build_config loads the static defaults (e.g. URLs), which rendering reads via get_config()
    options = OptionsLayer(build_config([], isolated=True, modules=[ripps]), modules=[ripps])
    yield options
    destroy_config()


def two_regions() -> Record:
    """ A record with 'fwd' (SINGLE) in the first region and 'rev' (MULTI) in the second """
    return build_record(protoclusters=[(0, 400), (500, 900)])


def render_html(record: Record, precursors: list[Precursor], options: OptionsLayer,
                comparippson_results: MultiDBResults | Mock | None = None,
                region_index: int = 0) -> str:
    """ Renders the RiPP detail section for the region at the given index, with markup """
    if not record.get_regions():
        record.create_candidate_clusters()
        record.create_regions()
    results = RiPPResults(record.id, precursors, comparippson_results)
    record_layer = RecordLayer(record, results, options)
    html = html_output.generate_html(record_layer.regions[region_index], results,
                                     record_layer, options)
    sections = html.detail_sections
    assert [section.label for section in sections] == ["RiPPs"]
    return str(sections[0].content)


def render(record: Record, precursors: list[Precursor], options: OptionsLayer,
           comparippson_results: MultiDBResults | Mock | None = None,
           region_index: int = 0) -> str:
    """ Renders the RiPP detail section for the region at the given index, as text """
    return text(render_html(record, precursors, options, comparippson_results, region_index))


def text(html: str) -> str:
    """ Strips markup, since sequences may be split up by colouring """
    return re.sub(r"<[^>]+>", "", html)


def mentions(content: str, name: str) -> bool:
    return re.search(rf"\b{re.escape(name)}\b", content) is not None


def mock_comparison() -> Mock:
    comparison = Mock(spec=MultiDBResults)
    comparison.get_html_for_query.return_value = Markup("<div>COMPARIPPSON-HITS</div>")
    return comparison


class TestModuleHooks:
    def test_html_hooks_exposed(self):
        # the HTML output only finds the hooks at the module level
        assert ripps.will_handle is html_output.will_handle
        assert ripps.generate_html is html_output.generate_html


class TestWillHandle:
    def test_single_product(self):
        assert html_output.will_handle(["product-a"], set())

    def test_any_product_of_any_type(self):
        assert html_output.will_handle(["other", "product-b"], set())

    def test_unhandled(self):
        assert not html_output.will_handle(["other"], set())
        assert not html_output.will_handle([], set())

    def test_category_irrelevant(self):
        assert not html_output.will_handle(["other"], {"RiPP"})

    def test_type_names_are_not_products(self):
        assert not html_output.will_handle([TYPE_A.name], set())

    def test_multiple_products_per_type(self):
        multi = replace(TYPE_A, name="multi", products=frozenset({"first", "second"}))
        with patch.dict(ALL_RIPPS, {multi.name: multi}, clear=True):
            assert html_output.will_handle(["second"], set())


class TestRegions:
    def test_empty(self, options):
        content = render(build_record(), [], options)
        assert "No RiPP precursors predicted" in content

    def test_precursors_by_region(self, options):
        record = two_regions()
        first, second = record.get_protoclusters()
        in_first = single_core(record, protoclusters=(first,))
        in_second = multi_core(record, protoclusters=(second,))

        content = render(record, [in_first, in_second], options, region_index=0)
        assert mentions(content, "fwd")
        assert not mentions(content, "rev")

        content = render(record, [in_first, in_second], options, region_index=1)
        assert mentions(content, "rev")
        assert not mentions(content, "fwd")

    def test_none_in_region(self, options):
        record = two_regions()
        _, second = record.get_protoclusters()
        precursor = multi_core(record, protoclusters=(second,))
        content = render(record, [precursor], options, region_index=0)
        assert "No RiPP precursors predicted" in content

    def test_spanning_protoclusters_listed_once(self, options):
        record = build_record(protoclusters=[(0, 700), (500, 900)])
        first, second = record.get_protoclusters()
        spanning = render(record, [multi_core(record, protoclusters=(first, second))], options)
        single = render(record, [multi_core(record, protoclusters=(first,))], options)
        assert spanning == single


class TestContent:
    def test_types_labelled(self, options):
        record = build_record()
        content = render(record, [single_core(record, TYPE_A), multi_core(record, TYPE_B)], options)
        assert TYPE_A.description in content
        assert TYPE_B.description in content

    def test_unrepresented_types_not_labelled(self, options):
        record = build_record()
        content = render(record, [single_core(record, TYPE_A)], options)
        assert TYPE_B.description not in content

    def test_segments_shown(self, options):
        record = build_record()
        content = render(record, [single_core(record)], options)
        leader, core, tail = SINGLE[:6], SINGLE[6:14], SINGLE[14:]
        for sequence in [leader, core, tail]:
            assert sequence in content

    def test_all_cores_shown(self, options):
        record = build_record()
        content = render(record, [multi_core(record)], options)
        for core in [MULTI[4:8], MULTI[10:15], MULTI[17:21]]:
            assert core in content

    def test_rejected_core_sequence_shown(self, options):
        record = build_record()
        content = render(record, [multi_core(record, rejected=(1,))], options)
        assert re.search(rf"Core 2 \(no product predicted\)\s*:\s*{MULTI[10:15]}\b", content)
        assert content.count("(no product predicted)") == 1

    def test_no_segments(self, options):
        record = build_record()
        precursor = multi_core(record)
        precursor = Precursor(precursor.cds, precursor.ripp_type, precursor.protoclusters,
                              (), (), precursor.score)
        content = render(record, [precursor], options)
        # with nothing predicted, the whole precursor is still shown
        assert MULTI in content


class TestCompaRiPPson:
    def test_no_results(self, options):
        record = build_record()
        content = render(record, [single_core(record)], options, comparippson_results=None)
        assert mentions(content, "fwd")

    def test_empty_results(self, options):
        content = render(build_record(), [], options, comparippson_results=MultiDBResults([], {}))
        assert "No RiPP precursors predicted" in content

    def test_hits_shown(self, options):
        record = build_record()
        content = render(record, [single_core(record)], options,
                         comparippson_results=mock_comparison())
        assert "COMPARIPPSON-HITS" in content

    def test_queried_by_prepeptide_name(self, options):
        # the queries are named by the prepeptides when running the comparison
        record = build_record()
        precursors = [single_core(record), multi_core(record, rejected=(1,))]
        comparison = mock_comparison()
        render(record, precursors, options, comparippson_results=comparison)
        queried = {call.args[0] for call in comparison.get_html_for_query.call_args_list}
        expected = {prepeptide.get_name() for p in precursors for prepeptide in p.prepeptides}
        assert queried == expected

    def test_labels_only_for_multiple_cores(self, options):
        record = build_record()
        single = single_core(record)
        multi = multi_core(record, rejected=(1,))
        comparison = mock_comparison()
        render(record, [single, multi], options, comparippson_results=comparison)
        labels = {call.args[0]: call.kwargs["label"]
                  for call in comparison.get_html_for_query.call_args_list}
        assert labels[single.prepeptides[0].get_name()] is None
        multi_labels = {labels[prepeptide.get_name()] for prepeptide in multi.prepeptides}
        # labels follow the displayed core numbering, so the rejected second core is skipped
        assert None not in multi_labels
        assert "core 2" not in multi_labels
        assert "core 1" in multi_labels

    def test_only_region_queried(self, options):
        record = two_regions()
        first, second = record.get_protoclusters()
        in_first = single_core(record, protoclusters=(first,))
        in_second = multi_core(record, protoclusters=(second,))
        comparison = mock_comparison()
        render(record, [in_first, in_second], options, comparippson_results=comparison,
               region_index=0)
        queried = {call.args[0] for call in comparison.get_html_for_query.call_args_list}
        assert queried == {prepeptide.get_name() for prepeptide in in_first.prepeptides}


def real_comparison(query_name: str, query: str, reference: str) -> MultiDBResults:
    hit = create_dummy_hit(query_name, query=create_dummy_segment(sequence=query),
                           reference=create_dummy_segment(sequence=reference))
    return MultiDBResults([DBResults(create_dummy_db(), {query_name: [hit]}, {})], {})


def comparippson_part(html: str) -> str:
    """ Returns only the CompaRiPPson hit markup of a rendered detail section """
    start = html.index('class="comparippson-details"')
    return html[start:]


class TestCompaRiPPsonColours:
    COLOURED = replace(TYPE_A, display=DisplayModifier(coloured_residues=(
        ColouredResidue("W", "#123456", "Tryptophan"),
    )))

    def test_type_colours_used_for_hits(self, options):
        record = build_record()
        precursor = single_core(record, self.COLOURED)
        core = precursor.cores[0].sequence
        assert "W" in core
        comparison = real_comparison(precursor.prepeptides[0].get_name(), core, core)
        with patch.dict(ALL_RIPPS, {self.COLOURED.name: self.COLOURED}):
            full = render_html(record, [precursor], options, comparison)
        hits = comparippson_part(full)
        # the hit is coloured with a class that the section styles with the type's colour
        coloured_class = re.search(r'class="([^"]+)">W<', hits)
        assert coloured_class
        assert re.search(rf"\.{coloured_class.group(1)}\s*{{[^}}]*#123456", full)
        # and not with the old default colours
        for default in ["dha", "dhb", "cys"]:
            assert f'class="{default}"' not in hits

    def test_uncoloured_type_hits_uncoloured(self, options):
        # types without coloured residues don't fall back to the old default colours
        record = build_record()
        precursor = single_core(record)
        assert not precursor.ripp_type.display.coloured_residues
        core = precursor.cores[0].sequence
        assert "C" in core
        comparison = real_comparison(precursor.prepeptides[0].get_name(), core, core)
        html = comparippson_part(render_html(record, [precursor], options, comparison))
        assert core in text(html)
        assert "class=\"cys\"" not in html
