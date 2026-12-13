# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in
# LICENSE.txt.

"""tests for fungal boundary prediction."""

# pylint: disable=protected-access

import math
import unittest
from unittest.mock import Mock, patch

import numpy as np

from antismash.common.secmet import GeneFunction
from antismash.common.secmet.test.helpers import DummyCDS, DummyRecord

from .. import prediction
from ..config import config


def gene_with_promoter_counts(
    motif_ids: list[int],
    counts: list[int],
    *,
    name: str = "gene",
    is_anchor: bool = False,
    start: int = 0,
    end: int = 0,
    uncapped_counts: list[int] | None = None,
) -> prediction.GeneWithMotifs:
    """Create a test gene with the given promoter motif IDs and counts."""
    raw_counts = counts if uncapped_counts is None else uncapped_counts
    gene = Mock(
        spec=prediction.GeneWithMotifs,
        motif_ids=np.array(motif_ids, dtype=np.int64),
        capped_motif_counts=np.array(counts, dtype=np.int64),
        uncapped_motif_counts=np.array(raw_counts, dtype=np.int64),
        is_anchor=is_anchor,
        start=start,
        end=end,
    )
    gene.name = name
    return gene


class TestGeneWithMotifsFromFeature(unittest.TestCase):
    """Test promoter extraction, cropping, anchor detection, and motif count capping."""

    def test_forward_strand_core_gene_and_capping(self) -> None:
        """Extract forward promoter, crop linear promoter, mark anchor, and cap counts."""
        # seq[2:16] = "CCCG" (far upstream) + "AAAAAA" (linear upstream) + "AAAA" (CDS downstream)
        record = DummyRecord(seq="GG" + "CCCG" + "AAAAAA" + "AAAACCCC")
        cds = DummyCDS(start=12, end=20, strand=1, locus_tag="gene_fwd")
        cds.gene_functions.add(GeneFunction.CORE, "test", "dummy", "product")

        with patch.multiple(
            config,
            UPSTREAM_BASES=10,
            DOWNSTREAM_BASES=4,
            LINEAR_UPSTREAM_BASES=6,
            MAX_MOTIFS_PER_PROMOTER=3,
        ):
            gene = prediction.GeneWithMotifs.from_feature(record, cds)

        assert gene.name == "gene_fwd"
        assert (gene.start, gene.end, gene.strand) == (12, 20, 1)
        assert gene.promoter == "CCCGAAAAAAAAAA"
        assert gene.promoter_to_cds_start_dist == 10
        assert gene.linear_promoter == "AAAAAAAAAA"
        assert gene.linear_promoter_to_cds_start_dist == 6
        assert gene.is_anchor is True

        # "AAAAAA" occurs 5 times in the 10-bp poly-A linear promoter, capped at 3.
        uncapped = dict(zip(gene.motif_ids, gene.uncapped_motif_counts))
        capped = dict(zip(gene.motif_ids, gene.capped_motif_counts))
        assert uncapped[config.linear_motif_id_start] == 5
        assert capped[config.linear_motif_id_start] == 3

    def test_reverse_strand_non_anchor(self) -> None:
        """Reverse-complement reverse-strand promoters before cropping linear promoter."""
        # seq[6:20] = "AACG" (downstream) + "CCGATA" (linear upstream) + "TTGG" (far upstream)
        # reverse complement -> "CCAA" + "TATCGG" + "CGTT"
        record = DummyRecord(seq="NNNNNN" + "AACG" + "CCGATA" + "TTGG" + "NN")
        cds = DummyCDS(start=2, end=10, strand=-1, locus_tag="gene_rev")

        with patch.multiple(
            config, UPSTREAM_BASES=10, DOWNSTREAM_BASES=4, LINEAR_UPSTREAM_BASES=6
        ):
            gene = prediction.GeneWithMotifs.from_feature(record, cds)

        assert gene.name == "gene_rev"
        assert (gene.start, gene.end, gene.strand) == (2, 10, -1)
        assert gene.promoter == "CCAATATCGGCGTT"
        assert gene.promoter_to_cds_start_dist == 10
        assert gene.linear_promoter == "TATCGGCGTT"
        assert gene.linear_promoter_to_cds_start_dist == 6
        assert gene.is_anchor is False

    def test_contig_boundary_clipping(self) -> None:
        """Clip promoter windows at contig ends and skip cropping when upstream is short."""
        record = DummyRecord(seq="ACGTTG")
        fwd_cds = DummyCDS(start=3, end=6, strand=1, locus_tag="edge_fwd")
        rev_cds = DummyCDS(start=0, end=3, strand=-1, locus_tag="edge_rev")

        with patch.multiple(
            config, UPSTREAM_BASES=10, DOWNSTREAM_BASES=4, LINEAR_UPSTREAM_BASES=6
        ):
            fwd = prediction.GeneWithMotifs.from_feature(record, fwd_cds)
            rev = prediction.GeneWithMotifs.from_feature(record, rev_cds)

        assert fwd.promoter == "ACGTTG"
        assert fwd.linear_promoter == "ACGTTG"
        assert fwd.promoter_to_cds_start_dist == 3
        assert fwd.linear_promoter_to_cds_start_dist == 3

        assert rev.promoter == "CAACGT"
        assert rev.linear_promoter == "CAACGT"
        assert rev.promoter_to_cds_start_dist == 3
        assert rev.linear_promoter_to_cds_start_dist == 3


class TestBackgroundFrequencies(unittest.TestCase):
    """Test background frequencies for observed motifs."""

    def test_background_frequencies_by_motif_type(self) -> None:
        """Sum promoter counts across genes and normalise within each motif type."""
        genes = {
            "A": gene_with_promoter_counts([0, 10], counts=[3, 1]),
            "B": gene_with_promoter_counts([0, 1, 20], counts=[1, 2, 1]),
        }

        # to test the different motif type (inverted, etc) motif_type_id_boundaries is defined.
        result = prediction.get_motif_id_to_bg_freq(genes, motif_type_id_boundaries=(10, 20))

        assert result == {0: 2 / 3, 1: 1 / 3, 10: 1.0, 20: 1.0}


class TestSelectBestMotifCandidates(unittest.TestCase):
    """Test LLR scoring, SelectionMode assignment, and tie selection."""

    def test_exact_llr_and_window_coords(self) -> None:
        """Score an eligible candidate with the expected LLR and window offsets."""
        candidates = prediction._WindowCandidates(
            window_start_gene_index=1,
            window_stop_gene_indices=np.array([4]),
            observed=np.array([[6]]),
            expected=np.array([[2.0]]),
            eligible=np.array([[True]]),
            in_anchor=np.array([True]),
            in_adjacent=np.array([[True]]),
        )

        results = list(
            candidates.select_best_motif_candidates(np.array([5]), "anchor", anchor_index=2)
        )

        assert len(results) == 1
        result = results[0]
        assert result.anchor_id == "anchor"
        assert result.motif_id == 5
        assert result.mode is prediction.SelectionMode.ANCHOR
        assert result.first_gene_offset == -1
        assert result.gene_count == 3
        self.assertAlmostEqual(result.llr, 6 * math.log(3.0) - 4.0)

    def test_no_eligible_candidates(self) -> None:
        """Yield nothing when no candidate is marked eligible."""
        candidates = prediction._WindowCandidates(
            window_start_gene_index=0,
            window_stop_gene_indices=np.array([1]),
            observed=np.array([[6]]),
            expected=np.array([[2.0]]),
            eligible=np.array([[False]]),
            in_anchor=np.array([True]),
            in_adjacent=np.array([[True]]),
        )

        results = list(
            candidates.select_best_motif_candidates(np.array([0]), "anchor", anchor_index=0)
        )

        assert not results

    def test_selection_mode_assignment(self) -> None:
        """Assign ANCHOR, ADJACENT, or ALL based on motif proximity masks."""
        candidates = prediction._WindowCandidates(
            window_start_gene_index=0,
            window_stop_gene_indices=np.array([4]),
            observed=np.array([[4, 4, 4]]),
            expected=np.array([[1.0, 1.0, 1.0]]),
            eligible=np.array([[True, True, True]]),
            in_anchor=np.array([True, False, False]),
            in_adjacent=np.array([[True, True, False]]),
        )

        results = list(
            candidates.select_best_motif_candidates(
                np.array([0, 1, 2]), "anchor", anchor_index=2
            )
        )

        assert [(r.motif_id, r.mode) for r in results] == [
            (0, prediction.SelectionMode.ANCHOR),
            (1, prediction.SelectionMode.ADJACENT),
            (2, prediction.SelectionMode.ALL),
        ]

    def test_tied_highest_llr_candidates(self) -> None:
        """Yield every eligible candidate tied for the highest LLR."""
        candidates = prediction._WindowCandidates(
            window_start_gene_index=1,
            window_stop_gene_indices=np.array([4, 5]),
            observed=np.array([[6, 3], [9, 6]]),
            expected=np.array([[2.0, 2.0], [1.0, 2.0]]),
            eligible=np.array([[True, True], [False, True]]),
            in_anchor=np.array([False, False]),
            in_adjacent=np.array([[False, False], [False, False]]),
        )

        results = list(
            candidates.select_best_motif_candidates(
                np.array([10, 11]), "anchor", anchor_index=2
            )
        )

        assert [(r.motif_id, r.gene_count) for r in results] == [(10, 3), (11, 4)]


class TestCandidateWindowEligibility(unittest.TestCase):
    """Test candidate window eligibility."""

    def test_min_genes_filter(self) -> None:
        """Reject motifs occurring in fewer than min_genes_with_motif genes."""
        genes = [
            gene_with_promoter_counts([0], [1]),
            gene_with_promoter_counts([0, 1], [1, 3]),
        ]
        counts = prediction._WindowMotifCounts.calculate_cumulative_motif_counts(
            genes,
            anchor_index=0,
            motif_ids=np.array([0, 1]),
            background_frequencies={0: 0.2, 1: 0.2},
            motif_type_id_boundaries=(10, 20),
        )

        candidates = counts.calculate_candidate_window_motif_counts(
            window_start_gene_index=0,
            min_genes_with_motif=2,
            max_genes_in_bgc=2,
        )

        np.testing.assert_array_equal(candidates.eligible[0], [True, False])

    def test_enrichment_filter(self) -> None:
        """Require observed count to strictly exceed expected count."""
        genes = [
            gene_with_promoter_counts([0, 1, 2], [1, 1, 2]),
            gene_with_promoter_counts([0, 1, 2], [1, 1, 2]),
        ]
        counts = prediction._WindowMotifCounts.calculate_cumulative_motif_counts(
            genes,
            anchor_index=0,
            motif_ids=np.array([0, 1, 2]),
            background_frequencies={0: 0.125, 1: 0.25, 2: 0.625},
            motif_type_id_boundaries=(10, 20),
        )

        candidates = counts.calculate_candidate_window_motif_counts(
            window_start_gene_index=0,
            min_genes_with_motif=2,
            max_genes_in_bgc=2,
        )

        np.testing.assert_array_equal(candidates.eligible[0], [True, False, False])


class TestFindEnrichedMotifs(unittest.TestCase):
    """Test anchor neighbourhood scanning in find_enriched_motifs."""

    def test_no_anchors_returns_empty(self) -> None:
        """Return an empty dict when no gene is an anchor."""
        genes = {
            "A": gene_with_promoter_counts([0], [1], name="A"),
            "B": gene_with_promoter_counts([0], [1], name="B"),
        }

        result = prediction.find_enriched_motifs(
            genes,
            background_frequencies={0: 0.1},
            min_genes_with_motif=2,
            max_genes_in_bgc=2,
            num_motifs=2,
            motif_type_id_boundaries=(10, 20),
        )

        assert not result

    def test_anchor_without_eligible_motif(self) -> None:
        """Map an anchor with no eligible motif to None and omit non-anchors."""
        genes = {
            "A": gene_with_promoter_counts([0], [1], name="A", is_anchor=True),
            "B": gene_with_promoter_counts([1], [1], name="B"),
        }

        result = prediction.find_enriched_motifs(
            genes,
            background_frequencies={0: 0.1, 1: 0.1},
            min_genes_with_motif=2,
            max_genes_in_bgc=2,
            num_motifs=2,
            motif_type_id_boundaries=(10, 20),
        )

        assert result == {"A": None}

    def test_multiple_anchors(self) -> None:
        """Return the best enriched window for each anchor gene on the contig."""
        genes = {
            "G0": gene_with_promoter_counts([0], [1], name="G0"),
            "G1": gene_with_promoter_counts([0], [1], name="G1", is_anchor=True),
            # G2 acts as spacer gene, a gene with no motif
            "G2": gene_with_promoter_counts([], [], name="G2"),
            "G3": gene_with_promoter_counts([1], [1], name="G3", is_anchor=True),
            "G4": gene_with_promoter_counts([1], [1], name="G4"),
        }

        result = prediction.find_enriched_motifs(
            genes,
            background_frequencies={0: 0.1, 1: 0.1},
            min_genes_with_motif=2,
            max_genes_in_bgc=2,
            num_motifs=2,
            motif_type_id_boundaries=(10, 20),
        )

        assert list(result) == ["G1", "G3"]
        g1 = result["G1"]
        g3 = result["G3"]
        assert g1 is not None
        assert g3 is not None
        assert (g1.motif_id, g1.first_gene_offset, g1.gene_count) == (0, -1, 2)
        assert (g3.motif_id, g3.first_gene_offset, g3.gene_count) == (1, 0, 2)

    def test_contig_edge_anchors(self) -> None:
        """Handle first and last gene anchors without out-of-bounds of contig/record errors."""
        genes = {
            "G0": gene_with_promoter_counts([0], [1], name="G0", is_anchor=True),
            "G1": gene_with_promoter_counts([0, 1], [1, 1], name="G1"),
            "G2": gene_with_promoter_counts([1], [1], name="G2", is_anchor=True),
        }

        result = prediction.find_enriched_motifs(
            genes,
            background_frequencies={0: 0.1, 1: 0.1},
            min_genes_with_motif=2,
            # Exceeds the 3-gene contig to verify windows are clipped to contig ends.
            max_genes_in_bgc=10,
            num_motifs=2,
            motif_type_id_boundaries=(10, 20),
        )

        g0 = result["G0"]
        g2 = result["G2"]
        assert g0 is not None
        assert g2 is not None
        assert (g0.motif_id, g0.first_gene_offset, g0.gene_count) == (0, 0, 2)
        assert (g2.motif_id, g2.first_gene_offset, g2.gene_count) == (1, -1, 2)

    def test_max_genes_in_bgc_limit(self) -> None:
        """Ensure candidate windows never span more than max_genes_in_bgc genes."""
        genes = {
            "G0": gene_with_promoter_counts([0], [1], name="G0", is_anchor=True),
            # G1 lacks motif 0, so reaching a second hit (G2) requires a 3-gene window.
            "G1": gene_with_promoter_counts([], [], name="G1"),
            "G2": gene_with_promoter_counts([0], [1], name="G2"),
            "G3": gene_with_promoter_counts([0], [1], name="G3"),
        }

        too_small = prediction.find_enriched_motifs(
            genes,
            background_frequencies={0: 0.1},
            min_genes_with_motif=2,
            max_genes_in_bgc=2,
            num_motifs=1,
            motif_type_id_boundaries=(10, 20),
        )
        assert too_small == {"G0": None}

        result = prediction.find_enriched_motifs(
            genes,
            background_frequencies={0: 0.1},
            min_genes_with_motif=2,
            max_genes_in_bgc=3,
            num_motifs=1,
            motif_type_id_boundaries=(10, 20),
        )
        g0 = result["G0"]
        assert g0 is not None
        assert (g0.motif_id, g0.first_gene_offset, g0.gene_count) == (0, 0, 3)


class TestBuildReport(unittest.TestCase):
    """Test boundary report filtering and prediction assembly."""

    def test_empty_and_all_none(self) -> None:
        """Return no predictions when there are no motifs or all motifs are None."""
        genes = {
            "G0": gene_with_promoter_counts([0], [1], name="G0", start=10, end=50),
            "G1": gene_with_promoter_counts([0], [1], name="G1", start=60, end=100),
        }

        empty = prediction.build_report("contig1", genes, {})
        assert empty.contig == "contig1"
        assert not empty.predictions

        all_none = prediction.build_report("contig1", genes, {"G0": None, "G1": None})
        assert all_none.contig == "contig1"
        assert not all_none.predictions

    def test_min_llr_threshold(self) -> None:
        """Exclude motifs below min_llr and keep motifs at or above min_llr."""
        motif_id = 6 * config.spacers + 5  # ACG-N5-CGT
        genes = {
            "G0": gene_with_promoter_counts([motif_id], [1], name="G0", start=10, end=50),
            "G1": gene_with_promoter_counts([motif_id], [2], name="G1", start=60, end=120),
            "G2": gene_with_promoter_counts([motif_id], [1], name="G2", start=130, end=200),
        }
        enriched: dict[str, prediction.EnrichedMotif | None] = {
            "G0": prediction.EnrichedMotif(
                anchor_id="G0", motif_id=motif_id, llr=9.9,
                mode=prediction.SelectionMode.ANCHOR, first_gene_offset=0, gene_count=2,
            ),
            "G1": prediction.EnrichedMotif(
                anchor_id="G1", motif_id=motif_id, llr=10.0,
                mode=prediction.SelectionMode.ANCHOR, first_gene_offset=0, gene_count=2,
            ),
            "G2": prediction.EnrichedMotif(
                anchor_id="G2", motif_id=motif_id, llr=15.0,
                mode=prediction.SelectionMode.ANCHOR, first_gene_offset=-1, gene_count=2,
            ),
        }

        below_only = prediction.build_report(
            "contig1", genes, {"G0": enriched["G0"]}, min_llr=10.0
        )
        assert not below_only.predictions

        result = prediction.build_report("contig1", genes, enriched, min_llr=10.0)
        assert [pred.anchor_id for pred in result.predictions] == ["G1", "G2"]

    def test_mixed_motifs_and_types(self) -> None:
        """Build predictions across motif types while skipping None and low-LLR entries."""
        inverted_id = 6 * config.spacers + 5  # ACG-N5-CGT
        direct_id = config.direct_motif_id_start + 6 * config.spacers + 5  # ACG-N5-ACG
        linear_id = config.linear_motif_id_start  # AAAAAA
        genes = {
            "G0": gene_with_promoter_counts(
                [inverted_id], [3], name="G0", start=100, end=200, uncapped_counts=[5]
            ),
            "G1": gene_with_promoter_counts([], [], name="G1", start=250, end=350),
            "G2": gene_with_promoter_counts(
                [inverted_id, direct_id], [2, 1], name="G2", start=400, end=500
            ),
            "G3": gene_with_promoter_counts(
                [direct_id, linear_id], [3, 3], name="G3", start=550, end=650,
                uncapped_counts=[3, 4],
            ),
            "G4": gene_with_promoter_counts([linear_id], [2], name="G4", start=700, end=800),
        }
        enriched: dict[str, prediction.EnrichedMotif | None] = {
            "G0": None,
            "G1": prediction.EnrichedMotif(
                anchor_id="G1", motif_id=inverted_id, llr=5.0,
                mode=prediction.SelectionMode.ADJACENT, first_gene_offset=-1, gene_count=3,
            ),
            "G2": prediction.EnrichedMotif(
                anchor_id="G2", motif_id=inverted_id, llr=20.0,
                mode=prediction.SelectionMode.ANCHOR, first_gene_offset=-2, gene_count=3,
            ),
            "G3": prediction.EnrichedMotif(
                anchor_id="G3", motif_id=direct_id, llr=21.0,
                mode=prediction.SelectionMode.ANCHOR, first_gene_offset=-1, gene_count=2,
            ),
            "G4": prediction.EnrichedMotif(
                anchor_id="G4", motif_id=linear_id, llr=22.0,
                mode=prediction.SelectionMode.ANCHOR, first_gene_offset=-1, gene_count=2,
            ),
        }

        result = prediction.build_report("contig1", genes, enriched, min_llr=18.5)

        assert result.contig == "contig1"
        assert result.predictions == [
            prediction.BoundaryPrediction(
                anchor_id="G2",
                start=100,
                end=500,
                motif_type="inverted",
                motif_string_dna="ACG-N5-CGT",
                motif_counts={"G0": 5, "G1": 0, "G2": 2},
            ),
            prediction.BoundaryPrediction(
                anchor_id="G3",
                start=400,
                end=650,
                motif_type="direct",
                motif_string_dna="ACG-N5-ACG",
                motif_counts={"G2": 1, "G3": 3},
            ),
            prediction.BoundaryPrediction(
                anchor_id="G4",
                start=550,
                end=800,
                motif_type="linear",
                motif_string_dna="AAAAAA",
                motif_counts={"G3": 4, "G4": 2},
            ),
        ]
