# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

""" End-to-end predictions for RiPP families with detection motifs. """

import unittest
from pathlib import Path

import pytest

import antismash
from antismash.common import path
from antismash.common.secmet import Record
from antismash.common.test import helpers
from antismash.config import build_config, destroy_config
from antismash.modules import ripps
from antismash.modules.ripps.cleavage import SegmentKind
from antismash.modules.ripps.results import (
    Precursor,
    RiPPResults,
    get_comparippson_queries,
)


def run_ripps(filename, callback=None) -> RiPPResults:
    genbank = path.get_full_path(__file__, "data", filename)
    args = helpers.build_module_limitation_arg([ripps, antismash.outputs.gbk], include_all_outputs=False)
    options = build_config(args + ["--cpus", "1"],
                           isolated=True, modules=antismash.get_all_modules())
    try:
        results = helpers.run_and_regenerate_results_for_module(genbank, ripps, options, callback=callback)
    finally:
        destroy_config()
    assert isinstance(results, RiPPResults)
    return results


def check_prediction(results: RiPPResults, ripp_type: str, cds_name: str | None) -> Precursor:
    assert [precursor.ripp_type.name for precursor in results.precursors] == [ripp_type]
    precursor, = results.precursors
    if cds_name is None:
        assert precursor.new_orf
    else:
        assert precursor.cds.get_name() == cds_name
        assert not precursor.new_orf
    return precursor


def predicted_segments(precursor: Precursor) -> list[tuple[SegmentKind, str]]:
    translation = precursor.cds.translation
    return [(segment.kind, translation[segment.start:segment.end]) for segment in precursor.segments]


def check_precursor_only(results: RiPPResults, ripp_type: str, cds_name: str) -> None:
    precursor = check_prediction(results, ripp_type, cds_name)
    assert not precursor.cores
    assert not precursor.prepeptide_cores
    assert get_comparippson_queries(results.precursors) == {cds_name: precursor.cds.translation}


class TestAtropopeptides(unittest.TestCase):
    def test_precursor_and_core(self):
        cases = [
            ("amyxirubin_NZ_VCLA01000160.1.gbk", "FF041_RS40570",
             "MKVLFAIRHKVTEHRSLKAY", "AWYIWW"),
            ("scabrirubin_NZ_KB889561.1.gbk", None,
             "MPLVSGIHFPGDENRKVGFCSDGLSPRPPESCATRPVHSHLEVVVIKIVNSFSKRFRTEKSLKSA", "TWFIWYS"),
            ("tryptorubin_NZ_JOBF01000044.1.gbk", "IF55_RS41065",
             "MEEFMKLVHLVNKFRSEKSLKAY", "SWYQWL"),
        ]
        for filename, cds_name, leader, core in cases:
            with self.subTest(filename=filename):
                results = run_ripps(filename)
                precursor = check_prediction(results, "atropopeptide", cds_name)
                expected = [(SegmentKind.LEADER, leader), (SegmentKind.CORE, core)]
                assert predicted_segments(precursor) == expected
                prepeptide, = precursor.prepeptide_cores
                assert prepeptide.core == core


def test_darobactin_a():
    results = run_ripps("darobactin_WHZZ01000001.1.gbk")
    precursor = check_prediction(results, "darobactin", None)
    assert predicted_segments(precursor) == [
        (SegmentKind.LEADER, "MHNTLNETVKTQEALNSLAASFKETELSITDKALNELSNKPKIPEITA"),
        (SegmentKind.CORE, "WNWSKSF"),
        (SegmentKind.TAIL, "QEI"),
    ]
    prepeptide, = precursor.prepeptide_cores
    assert prepeptide.core == "WNWSKSF"
    assert prepeptide.monoisotopic_mass == pytest.approx(965.40, abs=0.01)


@pytest.mark.parametrize("filename,cds_name", [
    pytest.param("triceptide_yxd_NZ_CP048261.1.gbk", "SRIM_RS40215", id="yxd"),
    pytest.param("triceptide_wdn_NZ_CP029078.1.gbk", "DDJ31_RS16235", id="repeated-wdn"),
])
def test_triceptide_precursor(filename, cds_name):
    check_precursor_only(run_ripps(filename), "triceptide", cds_name)


class TestCyanobactins(unittest.TestCase):
    def test_patellamide(self):
        exported = []

        def capture_region(output_dir):
            for genbank in Path(output_dir).glob("*.region*.gbk"):
                for region in Record.from_genbank(genbank):
                    exported.extend(region.get_cds_motifs())

        results = run_ripps("patellamide_AY986476.1.gbk", callback=capture_region)
        precursor = check_prediction(results, "cyanobactin", "patE")
        expected_cores = ["VTACITFC", "ITVCISVC"]
        assert [core.sequence for core in precursor.cores] == expected_cores
        assert [sequence for kind, sequence in predicted_segments(precursor) if kind == SegmentKind.TAIL] == ["AYDGE"]
        assert sorted((feature.peptide_class, feature.core) for feature in exported) == [
            ("cyanobactin", core) for core in sorted(expected_cores)
        ]
        assert len({feature.get_name() for feature in exported}) == 2
        assert get_comparippson_queries(results.precursors) == {
            feature.get_name(): feature.core for feature in exported
        }

    def test_anacyclamide(self):
        results = run_ripps("anacyclamide_FJ461733.2.gbk")
        check_precursor_only(results, "cyanobactin", "acyE")
