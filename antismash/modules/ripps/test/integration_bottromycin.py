# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

""" End-to-end tests for bottromycin precursor and core prediction. """

import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import pytest

import antismash
from antismash.common.secmet import Record
from antismash.common.secmet.locations import FeatureLocation
from antismash.common.test import helpers
from antismash.config import build_config, destroy_config
from antismash.modules import ripps
from antismash.modules.ripps.cleavage import SegmentKind
from antismash.modules.ripps.results import RiPPResults

from .helpers import RecordBuilder

GENBANK = Path(__file__).with_name("data") / "bottromycin_BGC0000469.gbk"


def write_without_bota(destination: Path) -> None:
    """ Writes a copy of the test record without the BotA CDS annotation,
        preserving the native coding sequence.
    """
    source = Record.from_genbank(str(GENBANK))[0]
    stripped = Record(source.seq, transl_table=source.transl_table, id=source.id,
                      annotations={"molecule_type": "DNA"})
    for feature in source.all_features:
        if getattr(feature, "gene", None) == "botA":
            continue
        stripped.add_feature(feature)
    stripped.to_genbank(str(destination))


class TestBottromycin(unittest.TestCase):
    def setUp(self):
        args = helpers.build_module_limitation_arg([ripps, antismash.outputs.gbk], include_all_outputs=False)
        self.options = build_config(args + ["--cpus", "1"],
                                    isolated=True, modules=antismash.get_all_modules())

    def tearDown(self):
        destroy_config()

    def check_bottromycin_a2(self, genbank: Path, missing_annotation: bool) -> None:
        results = helpers.run_and_regenerate_results_for_module(str(genbank), ripps, self.options)

        assert isinstance(results, RiPPResults)
        precursor, = [prediction for prediction in results.precursors if prediction.ripp_type.name == "bottromycin"]
        assert precursor.new_orf is missing_annotation
        assert precursor.cds.location == FeatureLocation(0, 135, strand=1)
        if not missing_annotation:
            assert precursor.cds.get_name() == "botA"

        translation = precursor.cds.translation
        assert [(segment.kind, translation[segment.start:segment.end]) for segment in precursor.segments] == [
            (SegmentKind.LEADER, "M"),
            (SegmentKind.CORE, "GPVVVFDC"),
            (SegmentKind.TAIL, "MTADFLNDDPNNAELSALEMEELESWGAWDGEATS"),
        ]

        prepeptide, = precursor.prepeptide_cores
        assert prepeptide.core == "GPVVVFDC"
        assert prepeptide.location == FeatureLocation(3, 27, strand=1)
        # Bottromycin A2 (C42H62N8O7S) and the variants with one fewer or one extra methylation.
        assert prepeptide.monoisotopic_mass == pytest.approx(822.446, abs=0.01)
        assert prepeptide.molecular_weight == pytest.approx(823.05, abs=0.1)
        assert sorted(prepeptide.alternative_weights) == pytest.approx([809.02, 837.08], abs=0.1)

    def test_bottromycin_a2_annotated(self):
        self.check_bottromycin_a2(GENBANK, missing_annotation=False)

    def test_bottromycin_a2_unannotated(self):
        with TemporaryDirectory() as tmpdir:
            genbank = Path(tmpdir) / GENBANK.name
            write_without_bota(genbank)
            self.check_bottromycin_a2(genbank, missing_annotation=True)

    def test_core_follows_initiator(self):
        # The precursor variant from BGC0000470 and a decoy with the same core-like sequence and follower.
        variant = "MGPAVVFDCMTADFLNDDPNNAELSSLEMEELESWGAWSDDTDQSV"
        builder = RecordBuilder()
        builder.add_cds(100, variant, "variant")
        builder.add_cds(600, "MA" + variant[1:], "displaced_core")
        builder.add_anchor(1000, domain="botH")
        record = builder.build(products=["bottromycin"])

        results = ripps.run_on_record(record, None, self.options)

        precursor, = results.precursors
        assert precursor.cds.get_name() == "variant"
        prepeptide, = precursor.prepeptide_cores
        assert prepeptide.peptide_class == "bottromycin"
        assert prepeptide.core == "GPAVVFDC"
