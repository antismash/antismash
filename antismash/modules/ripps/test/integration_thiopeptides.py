# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

""" End-to-end tests for thiopeptide prediction with the shared RiPP module. """

import os

import pytest

import antismash
from antismash.common import path
from antismash.common.secmet import Record
from antismash.common.test import helpers
from antismash.config import build_config, destroy_config
from antismash.main import canonical_base_filename
from antismash.modules import ripps
from antismash.modules.ripps.cleavage import SegmentKind
from antismash.modules.ripps.results import Precursor, RiPPResults
from antismash.modules.ripps.types import Product

THIOPEPTIDE_DATA = path.get_full_path(__file__, "data")


def run_ripps(filename: str) -> tuple[RiPPResults, Record]:
    args = helpers.build_module_limitation_arg([ripps, antismash.outputs.gbk], include_all_outputs=False)
    options = build_config(args + ["--cpus", "1"],
                           isolated=True, modules=antismash.get_all_modules())
    records: list[Record] = []

    def read_output(output_dir: str) -> None:
        basename = canonical_base_filename(filename, output_dir, options)
        records.extend(Record.from_genbank(basename + ".gbk"))

    try:
        results = helpers.run_and_regenerate_results_for_module(filename, ripps, options, callback=read_output)
    finally:
        destroy_config()
    assert isinstance(results, RiPPResults)
    assert len(records) == 1
    return results, records[0]


def check_prediction(precursor: Precursor, leader: str, core: str, tail: str = "") -> Product:
    assert precursor.ripp_type.name == "thiopeptide"
    expected_segments = [(SegmentKind.LEADER, leader), (SegmentKind.CORE, core)]
    if tail:
        expected_segments.append((SegmentKind.TAIL, tail))
    translation = precursor.cds.translation
    assert [(segment.kind, translation[segment.start:segment.end])
            for segment in precursor.segments] == expected_segments
    predicted_core, = precursor.cores
    assert predicted_core.sequence == core
    return predicted_core.product


def test_nosiheptide():
    results, _ = run_ripps(os.path.join(THIOPEPTIDE_DATA, "nosi_before_analysis.gbk"))
    precursor, = results.precursors
    assert precursor.cds.get_name() == "nosM"
    product = check_prediction(precursor, "MDAAHLSDLDIDALEISEFLDESRLEDSEVVAKVMSA", "SCTTCECCCSCSS")
    assert product.subclass == "Thiopeptide Type I"
    assert product.details["amidated"] is True
    assert product.masses.monoisotopic == pytest.approx(1221.21, abs=1.0)
    assert product.masses.average == pytest.approx(1222.38, abs=1.0)


def test_thiostrepton():
    results, _ = run_ripps(os.path.join(THIOPEPTIDE_DATA, "thiostrepton_before_analysis.gbk"))
    precursor, = results.precursors
    assert precursor.cds.get_name() == "ACN52291.1"
    product = check_prediction(precursor, "MSNAALEIGVEGLTGLDVDTLEISDYMDETLLDGEDLTVTM", "IASASCTTCICTCSCSS")
    assert product.subclass == "Thiopeptide Type II"


def test_lactazole_with_class_iv_overlap():
    results, record = run_ripps(os.path.join(THIOPEPTIDE_DATA, "lac_before_analysis.gbk"))
    laza = record.get_cds_by_name("lazA")
    products = {cluster.product for cluster in record.get_protoclusters() if cluster.overlaps_with(laza)}
    assert {"azole-containing-RiPP", "lanthipeptide-class-iv"} <= products

    precursor, = [prediction for prediction in results.precursors if prediction.cds.get_name() == "lazA"]
    product = check_prediction(precursor, "MSDITASRVESLDLQDLDLSELTVTSLRDTVALPENGA", "SWGSCSCQASSSCA", "QPQDM")
    assert product.subclass == "Thiopeptide Type III"


def test_unannotated_precursor():
    filename = os.path.join(THIOPEPTIDE_DATA, "CP009369.1.gbk")
    results, record = run_ripps(filename)
    precursor, = [prediction for prediction in results.precursors if prediction.new_orf]
    check_prediction(precursor, "MDVEFLDLDEVSAIPETTA", "SSGTSSCSASSTCGSSSCCGSC")

    original = Record.from_genbank(filename)[0]
    assert all(cds.location != precursor.cds.location for cds in original.get_cds_features())
    reported_cds = record.get_cds_by_name(precursor.cds.get_name())
    assert reported_cds.translation == precursor.cds.translation


def test_goadsporin_is_not_a_thiopeptide():
    filename = path.get_full_path(__file__, "data", "goadsporin_AB205012.1.gbk")
    results, record = run_ripps(filename)
    goda = record.get_cds_by_name("godA")
    assert any(cluster.product == "azole-containing-RiPP" and cluster.overlaps_with(goda)
               for cluster in record.get_protoclusters())
    assert all(precursor.ripp_type.name != "thiopeptide" for precursor in results.precursors)
