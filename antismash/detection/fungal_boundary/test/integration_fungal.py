# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

"""Integration test for fungal boundary detection on a saved Record."""

from typing import cast
import unittest
from unittest.mock import patch

import antismash
from antismash.common import path
from antismash.common.secmet import Record
from antismash.common.test import helpers
from antismash.config import build_config, destroy_config
from antismash.custom_typing import AntismashModule
from antismash.detection import fungal_boundary
from antismash.detection.fungal_boundary.config import config
from antismash.detection.fungal_boundary.prediction import BoundaryPrediction
from antismash.outputs import gbk


RECORD_PATH = path.get_full_path(__file__, "data", "ANIA_07825_15genes_only_promoters.gbk")

def _run_saved_record() -> fungal_boundary.BoundaryDetectionResults:
    """Run the detection module on a subset of Aspergillus nidulans BN001304.1 contig."""
    record = Record.from_genbank(RECORD_PATH, taxon="fungi")[0]

    options = build_config(["--taxon", "fungi", "--boundaries-fungal"],
                           isolated=True, modules=[cast(AntismashModule, fungal_boundary)])
    try:
        return fungal_boundary.run_on_record(record, None, options)
    finally:
        destroy_config()


class TestFungalBoundaryIntegration(unittest.TestCase):
    """Check boundary predictions on a record"""

    def test_regeneration(self) -> None:
        """Check that a saved boundary prediction preserves its motif evidence."""
        self.addCleanup(destroy_config)
        # The regeneration helper reads the GenBank summary produced by the run.
        module_args = helpers.build_module_limitation_arg(
            [fungal_boundary, gbk], include_all_outputs=False,
        )
        options = build_config(module_args + ["--taxon", "fungi", "--boundaries-fungal"],
                               isolated=True, modules=antismash.get_all_modules())
        record = Record.from_genbank(RECORD_PATH, taxon="fungi")[0]
        first, second, third = record.get_cds_features()[:3]
        prediction = BoundaryPrediction(
            anchor_id=first.get_name(), start=int(first.location.start), end=int(third.location.end),
            motif_type="inverted", motif_string_dna="ACG-N4-CGT",
            motif_counts={first.get_name(): 2, second.get_name(): 1, third.get_name(): 3},
        )
        expected = fungal_boundary.BoundaryDetectionResults(record.id, [prediction])

        with patch.object(fungal_boundary, "predict_boundaries", return_value=expected) as predict:
            results = helpers.run_and_regenerate_results_for_module(RECORD_PATH, fungal_boundary, options)

        predict.assert_called_once()
        self.assertEqual(results.record_id, expected.record_id)
        self.assertEqual(results, expected)

    def test_record(self) -> None:
        """Check the reported anchors, boundaries and motifs."""
        mock_bg: dict[int, float] = {}
        for motif_id in range(config.n_motifs):
            mock_bg[motif_id] = 2e-3
        # The target motif (TCG-N5-CGA) gets a lower background frequency.
        mock_bg[869] = 5e-4

        # If running with this contig https://www.ncbi.nlm.nih.gov/nuccore/BN001304
        # which has the full aflatoxin BGC with ANIA_07825 as the core  
        # Then the predicted boundry should span from ANIA_11012 to ANIA_07825
        with patch.object(fungal_boundary.prediction, "get_motif_id_to_bg_freq", return_value=mock_bg):
            with patch.multiple(config, MIN_GENES_PER_CONTIG=15, MAX_GENES_IN_BGC=7):
                results = _run_saved_record()
        self.assertEqual(results.record_id, "BN001304.1")
        predictions = [
            (prediction.anchor_id, prediction.start, prediction.end, prediction.motif_string_dna,
             len(prediction.motif_counts))
            for prediction in results.predictions
        ]
        self.assertCountEqual(predictions, [
            ("ANIA_07825", 4870, 16337, "TCG-N5-CGA", 5),
        ])
