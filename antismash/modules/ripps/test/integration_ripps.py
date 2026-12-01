# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import glob
import os
import tempfile
import unittest
from dataclasses import dataclass
from pathlib import Path
from unittest.mock import patch

import pytest

import antismash
from antismash.common.secmet import Record
from antismash.common.test import helpers
from antismash.config import build_config, destroy_config
from antismash.modules import ripps
from antismash.modules.ripps.chemistry import calculate_base_masses
from antismash.modules.ripps.cleavage import SegmentKind
from antismash.modules.ripps.results import RiPPResults
from antismash.modules.ripps.types import (
    ALL_RIPPS,
    AlternativeView,
    CandidateConstraints,
    CleavageRule,
    GenomicContext,
    LeaderTail,
    Product,
    ProductModel,
    ProfileRequirement,
    RegexRequirement,
    RiPPType,
    Scoring,
)
from antismash.modules.ripps.types._base import (
    ColouredResidue,
    DisplayModifier,
    RegexMatchRegion,
    Substitution,
)

NISA_CORE = "ITSISLCTPGCKTGALMGCNMKTATCHCSIHVSK"
TYPE_NAME = "test-lanthi"
QUERY_NAME = f"nisA_{TYPE_NAME}"


@dataclass(frozen=True)
class CountingModel(ProductModel):
    """ A product model with details and a subclass, so they can be checked in all outputs """
    def analyse(self, core: str, context: GenomicContext) -> Product | None:
        return Product(calculate_base_masses(core), details={"cysteines": core.count("C")},
                       subclass="test subclass")


# a minimal, regex-only, stand-in for a real lanthipeptide type
TEST_TYPE = RiPPType(
    name=TYPE_NAME,
    description="Test lanthipeptide",
    constraints=CandidateConstraints(
        min_length=20, max_length=80,
        anchor_domains=frozenset({"Lant_dehydr_N", "Lant_dehydr_C"}),
    ),
    scoring=Scoring(
        requirements=(
            RegexRequirement("test-lanthi-leader", "F[NDE]L[DN]", score=5.,
                             region=RegexMatchRegion.N_TERMINAL),
        ),
        threshold=4.,
    ),
    products=frozenset({"lanthipeptide-class-i"}),
    model=CountingModel(),
    core=LeaderTail(leader=(CleavageRule(RegexRequirement("test-lanthi-cleavage", "[GA]..P[RQ]")),)),
    display=DisplayModifier(
        coloured_residues=(ColouredResidue("C", "#00aa00", "cysteine"),),
        alternative_views=(AlternativeView("Dehydrated", (
            Substitution("S", "Dha", "dehydroalanine"),
        )),),
    ),
)


@dataclass(frozen=True)
class RunOutputs:
    results: RiPPResults
    html: str
    genbank: Record

    @property
    def nisa(self):
        precursors = {p.cds.get_name(): p for p in self.results.precursors}
        assert "nisA" in precursors, list(precursors)
        return precursors["nisA"]


def run_nisin(ripp_types):
    args = helpers.build_module_limitation_arg([ripps])
    options = build_config(args, isolated=True, modules=antismash.get_all_modules())
    outputs = {}

    def callback(output_dir):
        with open(os.path.join(output_dir, "index.html"), encoding="utf-8") as handle:
            outputs["html"] = handle.read()
        genbanks = glob.glob(os.path.join(output_dir, "*region*.gbk"))
        assert len(genbanks) == 1
        outputs["genbank"] = Record.from_genbank(genbanks[0])[0]

    try:
        with patch.dict(ALL_RIPPS, {t.name: t for t in ripp_types}, clear=True):
            results = helpers.run_and_regenerate_results_for_module(
                helpers.get_path_to_nisin_genbank(), ripps, options, callback=callback)
    finally:
        destroy_config()
    assert isinstance(results, RiPPResults)
    return RunOutputs(results, outputs["html"], outputs["genbank"])


@pytest.fixture(name="nisin", scope="module")
def fixture_nisin():
    # a full run per test is wasteful, so share a single run
    return run_nisin([TEST_TYPE])


def test_precursor(nisin):
    leader = "MSTKDFNLDLVSVSKKDSGASPR"
    nisa = nisin.nisa
    assert nisa.ripp_type is TEST_TYPE
    assert not nisa.new_orf
    assert nisa.cds.translation == leader + NISA_CORE
    assert [(seg.kind, seg.start, seg.end) for seg in nisa.segments] == [
        (SegmentKind.LEADER, 0, len(leader)),
        (SegmentKind.CORE, len(leader), len(nisa.cds.translation)),
    ]
    assert nisa.score.total >= TEST_TYPE.scoring.threshold


def test_core(nisin):
    core, = nisin.nisa.cores
    assert core.sequence == NISA_CORE
    assert core.product.subclass == "test subclass"
    assert core.product.details == {"cysteines": 5}
    assert core.product.masses == calculate_base_masses(NISA_CORE)


def test_genbank(nisin):
    motifs = {motif.get_name(): motif for motif in nisin.genbank.get_cds_motifs()}
    assert QUERY_NAME in motifs, list(motifs)
    motif = motifs[QUERY_NAME]
    assert motif.core == NISA_CORE
    assert motif.peptide_class == TYPE_NAME
    assert motif.peptide_subclass == "test subclass"
    assert motif.details == {"cysteines": 5}
    assert motif.monoisotopic_mass == pytest.approx(
        nisin.nisa.cores[0].product.masses.monoisotopic, abs=0.05)  # rounded in GenBank output
    # the rest of the precursor is annotated on the CDS feature
    assert motif.locus_tag == nisin.nisa.cds.get_name()
    annotation, = nisin.genbank.get_cds_by_name(motif.locus_tag).ripp
    assert annotation.ripp_class == TYPE_NAME
    assert annotation.leader + NISA_CORE == nisin.nisa.cds.translation
    assert not annotation.spacers
    assert not annotation.tail


def test_comparippson(nisin):
    comparison = nisin.results.comparippson_results
    assert comparison is not None
    # nisin is in MIBiG, so the core should find itself
    assert QUERY_NAME in comparison.by_query
    assert any(comparison.by_query[QUERY_NAME].hits.values())


def test_html(nisin):
    html = nisin.html
    assert "RiPP precursor predictions" in html
    assert TEST_TYPE.description in html
    # type-specific colours
    assert f".ripp-{TYPE_NAME}-c {{" in html
    assert f'<span class="ripp-{TYPE_NAME}-c">C</span>' in html
    # the alternative view
    assert "Dehydrated:" in html
    assert "<span>Dha</span>" in html
    # the legend
    assert "dehydroalanine" in html
    assert "cysteine" in html
    # sidepanel details
    assert "Subclass: test subclass" in html
    assert "Cysteines: 5" in html


class TestProfilePrepareData(unittest.TestCase):
    def setUp(self):
        temp_dir = tempfile.TemporaryDirectory()  # pylint: disable=consider-using-with
        self.addCleanup(temp_dir.cleanup)
        self.temp_dir = Path(temp_dir.name)

    def make_hmmer3_profile(self) -> Path:
        path = self.temp_dir / "fake.hmm"
        path.write_text("HMMER3/f [3.1b2 | February 2015]\nNAME  fake\n")
        return path

    def test_hmmer2_needs_no_pressing(self):
        path = self.temp_dir / "fake2.hmm"
        path.write_text("HMMER2.0  [2.3.2]\nNAME  fake\n")
        req = ProfileRequirement("fake-profile", path, threshold=10.)
        for logging_only in [True, False]:
            with self.subTest(logging_only=logging_only):
                assert req.prepare_data(logging_only=logging_only) == []

    def test_missing_logged(self):
        missing = self.temp_dir / "missing.hmm"
        req = ProfileRequirement("fake-profile", missing, threshold=10.)
        assert req.prepare_data(logging_only=True)

    def test_missing_raises(self):
        missing = self.temp_dir / "missing.hmm"
        req = ProfileRequirement("fake-profile", missing, threshold=10.)
        with self.assertRaises(OSError):
            req.prepare_data()

    def test_unknown_format_logged(self):
        profile = self.make_hmmer3_profile()
        profile.write_text("INVALID/f [3.1b2 | February 2015]\nNAME  fake\n")
        req = ProfileRequirement("fake-profile", profile, threshold=10.)
        assert req.prepare_data(logging_only=True)

    def test_unknown_format_raises(self):
        profile = self.make_hmmer3_profile()
        profile.write_text("INVALID/f [3.1b2 | February 2015]\nNAME  fake\n")
        req = ProfileRequirement("fake-profile", profile, threshold=10.)
        with self.assertRaises(ValueError):
            req.prepare_data()

    def test_profile_valid(self):
        profile = self.make_hmmer3_profile()
        req = ProfileRequirement("fake-profile", profile, threshold=10., score=5.)
        req.prepare_data()

    def test_profile_invalid(self):
        profile = self.make_hmmer3_profile()
        profile.write_text("INVALID/f [3.1b2 | February 2015]\nNAME  fake\n")
        req = ProfileRequirement("fake-profile", profile, threshold=10.)
        with self.assertRaisesRegex(ValueError, "is not a valid HMMEngine"):
            req.prepare_data()

    def test_hmmer3_negative_threshold(self):
        req = ProfileRequirement("fake-profile", self.make_hmmer3_profile(), threshold=-1.)
        with self.assertRaisesRegex(ValueError, "threshold must be >= 0"):
            req.prepare_data()
