# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import unittest
from typing import ClassVar

from antismash.modules.ripps.types import (
    ALL_RIPPS,
    DomainDistance,
    GenomicContext,
    ProductModel,
    RegexRequirement,
    Target,
)
from antismash.modules.ripps.types.lanthipeptides import (
    TAILORING_DISTANCE,
    LanthipeptideModel,
)


def build_context(*domains: str, distance: int = 0) -> GenomicContext:
    return GenomicContext(
        domains=tuple(DomainDistance(name, distance) for name in domains),
        start_codon="ATG",
    )


class TestLanthipeptideModel(unittest.TestCase):
    # cores of known lanthipeptides, as cleaved by the old lanthipeptides module
    NISIN = "ITSISLCTPGCKTGALMGCNMKTATCHCSIHVSK"
    EPIDERMIN = "IASKFICTPGCAKTGSFNSYCC"
    MICROBISPORICIN = "VTSWSLCTPGCTSPGGGSNCSFCC"
    EPICIDIN = "SLGPAIKATRQVCPKATRFVTVSCKKSDCQ"

    # the domain predicting each tailoring modification, and the detail it sets
    TAILORING_DOMAINS: ClassVar[dict[str, str]] = {  # waiting for frozendict
        "Flavoprotein": "aminovinyl_cysteine",
        "Trp_halogenase": "chlorinated",
        "p450": "oxygenated",
        "adh_short": "lactonated",
        "adh_short_C2": "lactonated",
    }
    MODIFICATIONS = sorted(set(TAILORING_DOMAINS.values()))

    def setUp(self):
        self.model = LanthipeptideModel(subclass="Class I")

    def analyse(self, core, *domains, distance=0):
        return self.model.analyse(core, build_context(*domains, distance=distance))

    def test_no_bridge_rejected(self):
        for core in ["ITSISLTPGKTGALMG", "ACAKACGC", "AGAKAG"]:
            with self.subTest(core=core):
                assert self.analyse(core) is None

    def test_subclass(self):
        for subclass in ["Class I", "Class II"]:
            model = LanthipeptideModel(subclass=subclass)
            assert model.analyse(self.NISIN, build_context()).subclass == subclass
            # the subclass doesn't depend on the tailoring
            assert model.analyse(self.NISIN, build_context(*self.TAILORING_DOMAINS)).subclass == subclass

    def test_nisin(self):
        product = self.analyse(self.NISIN)
        assert product.details["lanthionine_bridges"] == 5
        for modification in self.MODIFICATIONS:
            assert modification not in product.details
        # the real masses are 3351.51 (monoisotopic) and 3354.5 (average),
        # but one Ser/Thr too many is assumed to be dehydrated
        self.assertAlmostEqual(product.masses.monoisotopic, 3351.51 - 18.01, delta=0.05)
        self.assertAlmostEqual(product.masses.average, 3336.0, delta=0.05)
        # the first alternative is the real product
        for expected, calculated in zip([3354.0, 3372.1, 3390.1, 3408.1],
                                        product.masses.alternatives, strict=True):
            self.assertAlmostEqual(expected, calculated, delta=0.1)

    def test_epidermin(self):
        product = self.analyse(self.EPIDERMIN, "Flavoprotein")
        # the aminovinyl cysteine is not counted as a lanthionine bridge
        assert product.details["lanthionine_bridges"] == 3
        assert product.details["aminovinyl_cysteine"]
        self.assertAlmostEqual(product.masses.monoisotopic, 2164.0, delta=0.5)
        self.assertAlmostEqual(product.masses.average, 2165.6, delta=0.5)

    def test_microbisporicin(self):
        product = self.analyse(self.MICROBISPORICIN, "Flavoprotein", "Trp_halogenase", "p450")
        assert product.details["lanthionine_bridges"] == 4
        assert product.details["aminovinyl_cysteine"]
        assert product.details["chlorinated"]
        assert product.details["oxygenated"]
        assert "lactonated" not in product.details
        # not the real masses, as some modifications aren't predicted
        self.assertAlmostEqual(product.masses.monoisotopic, 2212.9, delta=0.5)
        self.assertAlmostEqual(product.masses.average, 2214.5, delta=0.5)

    def test_epicidin(self):
        product = self.analyse(self.EPICIDIN, "adh_short")
        assert product.details["lanthionine_bridges"] == 3
        assert product.details["lactonated"]
        self.assertAlmostEqual(product.masses.monoisotopic, 3115.7, delta=0.5)
        self.assertAlmostEqual(product.masses.average, 3117.7, delta=0.5)
        for expected, calculated in zip([3135.7, 3153.7, 3171.7],
                                        product.masses.alternatives, strict=True):
            self.assertAlmostEqual(expected, calculated, delta=0.1)

    def test_tailoring_distance(self):
        core = "S" + self.NISIN  # so lactonation is possible
        for domain, modification in self.TAILORING_DOMAINS.items():
            with self.subTest(domain=domain):
                inside = self.analyse(core, domain, distance=TAILORING_DISTANCE)
                assert inside.details[modification]
                assert inside.masses != self.analyse(core).masses
                for other in self.MODIFICATIONS:
                    if other != modification:
                        assert other not in inside.details

                outside = self.analyse(core, domain, distance=TAILORING_DISTANCE + 1)
                assert modification not in outside.details
                assert outside == self.analyse(core)

    def test_lactonation_needs_n_terminal_serine(self):
        for domain in ["adh_short", "adh_short_C2"]:
            with self.subTest(domain=domain):
                assert self.analyse("S" + self.NISIN, domain).details["lactonated"]
                product = self.analyse("A" + self.NISIN, domain)
                assert "lactonated" not in product.details
                assert product == self.analyse("A" + self.NISIN)

    def test_tailoring_mass_changes(self):
        # average and monoisotopic mass changes for each modification
        expected = {
            "Flavoprotein": (-46.03, -46.005),  # -CO2 -H2
            "Trp_halogenase": (34.45, 33.961),  # +Cl -H
            "p450": (16.00, 15.995),  # +O
            "adh_short": (2.02, 2.016),  # +2H
        }
        core = "S" + self.NISIN
        base = self.analyse(core).masses
        for domain, (average, monoisotopic) in expected.items():
            with self.subTest(domain=domain):
                masses = self.analyse(core, domain).masses
                self.assertAlmostEqual(masses.average - base.average, average, delta=0.02)
                self.assertAlmostEqual(masses.monoisotopic - base.monoisotopic, monoisotopic, delta=0.002)
                for alternative, base_alternative in zip(masses.alternatives, base.alternatives,
                                                         strict=True):
                    self.assertAlmostEqual(alternative - base_alternative, average, delta=0.02)

    def test_tailoring_combined(self):
        core = "S" + self.NISIN
        base = self.analyse(core).masses
        changes = 0.
        for domain in ["Flavoprotein", "Trp_halogenase", "p450", "adh_short"]:
            changes += self.analyse(core, domain).masses.average - base.average
        combined = self.analyse(core, *self.TAILORING_DOMAINS)
        for modification in self.MODIFICATIONS:
            assert combined.details[modification]
        self.assertAlmostEqual(combined.masses.average - base.average, changes, delta=0.02)

    def test_dehydrations(self):
        # all Ser/Thr dehydrated, with one alternative for each Ser/Thr that
        # doesn't have a Cys to bridge with staying hydrated
        water = 18.02
        for core, alternatives in [("ACSC", 0), ("ASCTC", 0), ("SCTSTC", 2), ("TCTTTTT", 5)]:
            with self.subTest(core=core):
                product = self.analyse(core)
                ser_thr = core.count("S") + core.count("T")
                unmodified = ProductModel().analyse(core, build_context()).masses
                self.assertAlmostEqual(unmodified.average - product.masses.average,
                                       ser_thr * water, delta=0.02)
                assert len(product.masses.alternatives) == alternatives
                previous = product.masses.average
                for alternative in product.masses.alternatives:
                    self.assertAlmostEqual(alternative - previous, water, delta=0.02)
                    previous = alternative

    def test_bridges(self):
        for core, bridges in [("ACSC", 1), ("SCTSTC", 2), ("TCTTTTT", 1), ("CCCSCC", 1)]:
            with self.subTest(core=core):
                assert self.analyse(core).details["lanthionine_bridges"] == bridges

    def test_aminovinyl_only(self):
        # the only Cys forms the aminovinyl cysteine, which is still a valid product
        product = self.analyse("ITSISLTPGKTGALMGC", "Flavoprotein")
        assert product is not None
        assert product.details["aminovinyl_cysteine"]
        assert product.details["lanthionine_bridges"] == 0


def get_class_motifs(name: str) -> list[RegexRequirement]:
    """ The class-specific (i.e. non-generic) regex requirements used for scoring """
    return [req for req in ALL_RIPPS[name].scoring.requirements
            if isinstance(req, RegexRequirement) and not req.generic]


def matches(requirement: RegexRequirement, translation: str) -> bool:
    return bool(requirement.find_hits([Target("test", translation, frozenset())]))


class TestClassMotifs(unittest.TestCase):
    # curated precursors from MIBiG, one per lanthipeptide type,
    # not all of which have test records
    EXAMPLE_PRECURSORS: ClassVar[dict[str, str]] = {  # waiting for frozendict
        "lanthipeptide-class-i": "MSTKDFNLDLVSVSKKDSGASPRITSISLCTPGCKTGALMGCNMKTATCHCSIHVSK",  # nisin
        "lanthipeptide-class-ii": ("MTASILQQSVVDADFRAALLENPAAFGASAAALPTPVEAQDQASLDFWTKDIAATEAFAC"
                                   "RQSCSFGPFTFVCDGNTK"),  # cinnamycin
        "lanthipeptide-class-iii": "MASILELQDLEVERASSAADSNASVWECCSTGSWVPFTCC",  # labyrinthopeptin A1
        "lanthipeptide-class-iv": "MENHDIELLAHLHALPETDPVGVDGAPFAATCECVGLLTLLNTVCIGISCA",  # venezuelin
        "lanthipeptide-class-v": "MGEVVEMVAGFDTYADVEELNQIAVGEAPESSAPCTIYASVSASISATASWGC",  # cacaoidin
        "lipolanthine": "MSLEQLEALDASSEAAEMAASLGSQSC",  # microvionin
    }

    def test_all_types_covered(self):
        lanthipeptide_types = {name for name, ripp_type in ALL_RIPPS.items()
                               if isinstance(ripp_type.model, LanthipeptideModel)}
        assert set(self.EXAMPLE_PRECURSORS) == lanthipeptide_types

    def test_hits_own_example(self):
        for name, translation in self.EXAMPLE_PRECURSORS.items():
            with self.subTest(name=name):
                motifs = get_class_motifs(name)
                assert motifs
                assert any(matches(motif, translation) for motif in motifs)

    def test_misses_other_examples(self):
        for name in self.EXAMPLE_PRECURSORS:
            for motif in get_class_motifs(name):
                for other_name, other in self.EXAMPLE_PRECURSORS.items():
                    if other_name == name:
                        continue
                    with self.subTest(motif=motif.id, other=other_name):
                        assert not matches(motif, other)
