# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" End-to-end tests for bottromycin precursor and core prediction. """

# pylint: disable=missing-docstring

from pathlib import Path

import pytest
from Bio import SeqIO

import antismash
from antismash.common.secmet.locations import FeatureLocation
from antismash.common.test import helpers
from antismash.config import build_config, destroy_config
from antismash.modules import ripps
from antismash.modules.ripps.cleavage import SegmentKind
from antismash.modules.ripps.results import RiPPResults

from .helpers import RecordBuilder


@pytest.mark.parametrize("missing_annotation", [False, True], ids=["annotated", "unannotated"])
def test_bottromycin_a2(missing_annotation, tmp_path):
    genbank = Path(__file__).with_name("data") / "bottromycin_BGC0000469.gbk"
    if missing_annotation:
        # Preserve the native coding sequence while removing the BotA annotation.
        source = SeqIO.read(genbank, "genbank")
        source.features = [feature for feature in source.features if feature.qualifiers.get("gene") != ["botA"]]
        genbank = tmp_path / genbank.name
        SeqIO.write(source, genbank, "genbank")

    args = helpers.build_module_limitation_arg([ripps, antismash.outputs.gbk], include_all_outputs=False)
    options = build_config(args + ["--ripps", "--cpus", "1"],
                           isolated=True, modules=antismash.get_all_modules())
    try:
        results = helpers.run_and_regenerate_results_for_module(str(genbank), ripps, options)
    finally:
        destroy_config()

    assert isinstance(results, RiPPResults)
    precursor, = [prediction for prediction in results.precursors if prediction.ripp_type.name == "bottromycin"]
    assert precursor.new_orf is missing_annotation
    assert precursor.cds.location == FeatureLocation(5081, 5216, strand=1)
    if not missing_annotation:
        assert precursor.cds.get_name() == "botA"

    translation = precursor.cds.translation
    assert [(segment.kind, translation[segment.start:segment.end]) for segment in precursor.segments] == [
        (SegmentKind.LEADER, "M"),
        (SegmentKind.CORE, "GPVVVFDC"),
        (SegmentKind.TAIL, "MTADFLNDDPNNAELSALEMEELESWGAWDGEATS"),
    ]

    prepeptide, = precursor.prepeptides
    assert prepeptide.core == "GPVVVFDC"
    assert prepeptide.location == FeatureLocation(5084, 5108, strand=1)
    # Bottromycin A2 (C42H62N8O7S) and the variants with one fewer or one extra methylation.
    assert prepeptide.monoisotopic_mass == pytest.approx(822.446, abs=0.01)
    assert prepeptide.molecular_weight == pytest.approx(823.05, abs=0.1)
    assert sorted(prepeptide.alternative_weights) == pytest.approx([809.02, 837.08], abs=0.1)


def test_bottromycin_core_follows_initiator():
    # The precursor variant from BGC0000470 and a decoy with the same core-like sequence and follower.
    variant = "MGPAVVFDCMTADFLNDDPNNAELSSLEMEELESWGAWSDDTDQSV"
    builder = RecordBuilder()
    builder.add_cds(100, variant, "variant")
    builder.add_cds(600, "MA" + variant[1:], "displaced_core")
    builder.add_anchor(1000, domain="botH")
    record = builder.build(products=["bottromycin"])

    options = build_config(["--ripps", "--cpus", "1"], isolated=True, modules=[ripps])
    try:
        results = ripps.run_on_record(record, None, options)
    finally:
        destroy_config()

    precursor, = results.precursors
    assert precursor.cds.get_name() == "variant"
    prepeptide, = precursor.prepeptides
    assert prepeptide.peptide_class == "bottromycin"
    assert prepeptide.core == "GPAVVFDC"
