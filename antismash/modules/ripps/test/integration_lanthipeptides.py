# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

""" End-to-end runs of the registered lanthipeptide RiPP types. """

import os
import unittest
from dataclasses import dataclass

import antismash
from antismash.common import path
from antismash.common.test import helpers
from antismash.config import build_config, destroy_config
from antismash.modules import ripps
from antismash.modules.ripps.cleavage import SegmentKind
from antismash.modules.ripps.results import Precursor, RiPPResults


@dataclass(frozen=True)
class RunOutputs:
    results: RiPPResults
    html: str

    @property
    def precursors(self) -> dict[str, Precursor]:
        return {p.cds.get_name(): p for p in self.results.precursors}


def run_ripps(filename: str) -> RunOutputs:
    if not os.path.isabs(filename):
        filename = path.get_full_path(__file__, "data", filename)
    args = helpers.build_module_limitation_arg([ripps])
    options = build_config(args, isolated=True, modules=antismash.get_all_modules())
    outputs = {}

    def callback(output_dir):
        with open(os.path.join(output_dir, "index.html"), encoding="utf-8") as handle:
            outputs["html"] = handle.read()

    try:
        results = helpers.run_and_regenerate_results_for_module(filename, ripps, options, callback=callback)
    finally:
        destroy_config()
    assert isinstance(results, RiPPResults)
    return RunOutputs(results, outputs["html"])


def check(
    precursor: Precursor,
    ripp_type: str,
    leader: str,
    core: str,
    subclass: str | None = None,
) -> None:
    assert precursor.ripp_type.name == ripp_type
    assert precursor.score.total >= precursor.ripp_type.scoring.threshold
    translation = precursor.cds.translation
    assert [(seg.kind, translation[seg.start:seg.end]) for seg in precursor.segments] == [
        (SegmentKind.LEADER, leader),
        (SegmentKind.CORE, core),
    ]
    assert [c.sequence for c in precursor.cores] == [core]
    assert precursor.cores[0].product.subclass == subclass
    assert precursor.cores[0].product.masses.monoisotopic > 0


def check_precursor_only(precursor: Precursor, ripp_type: str) -> None:
    assert precursor.ripp_type.name == ripp_type
    assert precursor.score.total >= precursor.ripp_type.scoring.threshold
    assert precursor.segments == ()
    assert precursor.cores == ()


class TestClassI(unittest.TestCase):
    def test_nisin(self):
        outputs = run_ripps(helpers.get_path_to_nisin_genbank())
        assert list(outputs.precursors) == ["nisA"]
        nisa = outputs.precursors["nisA"]
        check(nisa, "lanthipeptide-class-i", "MSTKDFNLDLVSVSKKDSGASPR",
              "ITSISLCTPGCKTGALMGCNMKTATCHCSIHVSK", "nisin-like")
        assert nisa.cores[0].product.details == {"lanthionine_bridges": 5}
        assert "Lanthipeptide class I" in outputs.html
        assert "Dehydrated:" in outputs.html

    def test_epidermin(self):
        outputs = run_ripps("epidermin.gbk")
        assert list(outputs.precursors) == ["epiA"]
        epia = outputs.precursors["epiA"]
        check(epia, "lanthipeptide-class-i", "MEAVKEKNDLFNLDVKVNAKESNDSGAEPR",
              "IASKFICTPGCAKTGSFNSYCC", "epidermin-like")
        assert epia.cores[0].product.details == {"lanthionine_bridges": 3, "aminovinyl_cysteine": True}


class TestClassII(unittest.TestCase):
    def test_lactocin_s(self):
        outputs = run_ripps("lactocin_s.gbk")
        assert list(outputs.precursors) == ["lasA"]
        lasa = outputs.precursors["lasA"]
        # the old lanthipeptide module predicted no cleavage site for lactocin S,
        # the cleavage profile hit here (-7.3) only just passes the cutoff
        check(lasa, "lanthipeptide-class-ii", "MKTEKKVLDELSLHASAKMGA",
              "RDVESSMNADSTPVLASVAVSMELLPTASVLYSDVAGCFKYSAKHHC")


class TestClassIII(unittest.TestCase):
    def test_labyrinthopeptin(self):
        # both precursors should be found
        outputs = run_ripps("labyrinthopeptin.gbk")
        precursors = outputs.precursors
        assert sorted(precursors) == ["labA1", "labA2"]
        check(precursors["labA1"], "lanthipeptide-class-iii", "MASILELQDLEVERASSAAD",
              "SNASVWECCSTGSWVPFTCC")
        check(precursors["labA2"], "lanthipeptide-class-iii", "MASILELQNLDVEHARGENR",
              "SDWSLWECCSTGSLFACC")


# the following records are the NCBI examples given by the detection rules


class TestClassIV(unittest.TestCase):
    def test_venezuelin(self):
        outputs = run_ripps("venezuelin_HQ328852.1.gbk")
        assert list(outputs.precursors) == ["venA"]
        # found by leader motif and core evidence, but the class III
        # cleavage profile finds no cleavage site
        check_precursor_only(outputs.precursors["venA"], "lanthipeptide-class-iv")
        assert "Precursor (core not predicted)" in outputs.html


class TestClassV(unittest.TestCase):
    def test_cacaoidin(self):
        outputs = run_ripps("cacaoidin_MT210103.1.gbk")
        assert list(outputs.precursors) == ["caoA"]
        caoa = outputs.precursors["caoA"]
        check(caoa, "lanthipeptide-class-v", "MGEVVEMVAGFDTYADVEELNQIAVGEAPE",
              "SSAPCTIYASVSASISATASWGC")
        assert caoa.cores[0].product.details == {"lanthionine_bridges": 1, "aminovinyl_cysteine": True}
        assert caoa.score.evidence["lanthi-v-leader-hmm"] > 0
        assert caoa.score.evidence["lanthi-v-leader-motif"] == 4.
        assert caoa.score.evidence["lanthi-v-cacaoidin-cleavage"] == 4.
        assert "Lanthipeptide class V" in outputs.html
        assert "Dehydrated:" in outputs.html


class TestLipolanthine(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.microvionin = run_ripps("microvionin_MG673929.1.gbk")

    def test_microvionin(self):
        mica = self.microvionin.precursors["micA"]
        check(mica, "lipolanthine", "MSLEQLEALDASSEAAEMA", "ASLGSQSC")
        # the aminovinyl cysteine uses up the only lanthionine bridge
        assert mica.cores[0].product.details == {"lanthionine_bridges": 0, "aminovinyl_cysteine": True}

    def test_class_ii_in_same_record(self):
        assert sorted(self.microvionin.precursors) == ["lanA", "micA"]
        lana = self.microvionin.precursors["lanA"]
        check(lana, "lanthipeptide-class-ii", "MITTHDQEMTIISPRWDMAARSTDGSTPSVQAQIDAEFERVVSPYM",
              "ASSGWLCTLTIECGTLICACR")
