# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

""" End-to-end tests for lassopeptide prediction with the shared RiPP module. """

import pytest

import antismash
from antismash.common import path
from antismash.common.secmet.features.prepeptide import PrepeptideCore
from antismash.common.secmet.locations import FeatureLocation
from antismash.common.test import helpers
from antismash.config import ConfigType, build_config, destroy_config
from antismash.modules import ripps
from antismash.modules.ripps.results import Precursor, RiPPResults

from .helpers import RecordBuilder


@pytest.fixture(name="options")
def ripp_options():
    args = helpers.build_module_limitation_arg([ripps, antismash.outputs.gbk], include_all_outputs=False)
    options = build_config(args + ["--cpus", "1"],
                           isolated=True, modules=antismash.get_all_modules())
    try:
        yield options
    finally:
        destroy_config()


def run_ripps(filename: str, options: ConfigType) -> Precursor:
    genbank = path.get_full_path(__file__, "data", filename)
    results = helpers.run_and_regenerate_results_for_module(genbank, ripps, options)
    assert isinstance(results, RiPPResults)
    predictions = [precursor for precursor in results.precursors
                   if precursor.ripp_type.name == "lassopeptide"]
    assert len(predictions) == 1, [precursor.cds.get_name() for precursor in predictions]
    return predictions[0]


def check_core(precursor: Precursor, sequence: str, location: FeatureLocation) -> PrepeptideCore:
    prepeptide, = precursor.prepeptide_cores
    assert prepeptide.core == sequence
    assert prepeptide.location == location
    return prepeptide


def test_ssv2083(options):
    precursor = run_ripps("SSV2083.gbk", options)
    assert precursor.cds.get_name() == "ctg1_orf11610"
    product = check_core(precursor, "CVWGGDCTDFLGCGTAWICV", FeatureLocation(9270, 9330, strand=1))
    assert product.peptide_subclass == "Class I"
    assert product.details["macrolactam"] == "CVWGGDCTD"
    assert product.details["disulfide_bridges"] == 2
    # Ring formation loses water and two disulfide bridges lose four hydrogens.
    assert product.monoisotopic_mass == pytest.approx(2082.81, abs=0.05)
    assert product.molecular_weight == pytest.approx(2084.36, abs=0.05)


def test_burhizin(options):
    precursor = run_ripps("burhizin.gbk", options)
    assert precursor.cds.get_name() == "ctg1_orf02117"
    product = check_core(precursor, "GGAGQYKEVEAGRWSDR", FeatureLocation(11042, 11093, strand=-1))
    assert product.peptide_subclass == "Class II"
    assert product.details["macrolactam"] == "GGAGQYKE"
    assert product.details["disulfide_bridges"] == 0
    # The mature mass excludes the six-residue tail.
    assert product.monoisotopic_mass == pytest.approx(1846.87, abs=0.05)
    assert product.molecular_weight == pytest.approx(1847.94, abs=0.05)


def test_microcin_j25_without_enzyme_anchor(options):
    # McjA precursor sequence from UniProtKB Q9X2V7.
    translation = "MIKHFHFNKLSSGKKNNVPSPAKGVIQIKKSASQLTKGGAGHVPEYFVGIGTPISFYG"
    builder = RecordBuilder()
    builder.add_cds(100, translation, "mcjA", domains=("micJ25",))
    record = builder.build(products=["lassopeptide"])

    ripps.prepare_data()
    results = ripps.run_on_record(record, None, options)
    precursor, = results.precursors
    assert precursor.cds.get_name() == "mcjA"
    check_core(precursor, "GGAGHVPEYFVGIGTPISFYG", FeatureLocation(211, 274, strand=1))
