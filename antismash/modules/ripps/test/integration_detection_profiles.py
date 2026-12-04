# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

""" Tests for whole-precursor prediction on constructed protoclusters. """

import pytest

from antismash.common.secmet.locations import FeatureLocation
from antismash.config import build_config, destroy_config
from antismash.modules import ripps
from antismash.modules.ripps.results import get_comparippson_queries

from .helpers import RecordBuilder

# ADR72962.1 from the cypemycin cluster HQ148718.1.
CYPA = "MRSEMTLTSTNSAEALAAQDFANTVLSAAAPGFHADCETPAMATPATPTVAQFVIQGSTICLVC"
# A similarly sized neighbouring CDS (QEF93995.1) from the archaeal cluster.
DECOY = "MSVLDDETLKMRYIELVRKGILESDECASYASKDELKPCMKQKVAEFDDFFVPGTVLISERASYRLRVGYPME"


@pytest.fixture(scope="module", name="options")
def ripp_options():
    options = build_config(["--cpus", "1"], isolated=True, modules=[ripps])
    try:
        ripps.prepare_data()
        yield options
    finally:
        destroy_config()


@pytest.mark.parametrize("product,cds_name,translation,anchor", [
    # CP042937.1
    pytest.param("archaeal-RiPP", "FVF72_01700",
                 "MRVEDLKKPCPECGEVDKDVSTVKYPQNKEKLKEAGIPEDQEIVGAIKCSKCGYVFEYCEGGKCSIEVKRVSID",
                 "rSAM_pep_methan", id="archaeal"),
    # AF001782.1
    pytest.param("cyclic-lactone-autoinducer", "agrD",
                 "MNTLVNMFFDFIIKLAKAIGIVGGVNACSSLFDEPKVPAELTNLYDK", None, id="autoinducer"),
    # GU552553.1
    pytest.param("glycocin", "gccF",
                 "MSKLVKTLTISEISKAQNNGGKPAWCWYTLAMCGAGYDSGTCDYMYSHCFGIKHHSSGSSSYHC",
                 None, id="glycocin"),
    pytest.param("linaridin", "ADR72962.1", CYPA, None, id="linaridin"),
    # AM943878.1
    pytest.param("microviridin", "mdnA", "MAYPNDQQGKALPFFARFLSVSKEESSIKSPSPDHEISTRKYPSDWEEW",
                 None, id="microviridin"),
    # JX456532.1
    pytest.param("proteusin", "poyA",
                 "MADSDNTPTSRKDFETAIIAKAWKDPEYLRRLRSNPREVLQEELEALHPGAQLPDDLGISIHEEDENHVHLVMPRHPQNV"
                 "SDQTLTDDDLDQAAGGTGIGVVVAVVAGAVANTGAGVNQVAGGNINVVGNINVNANVSVNMNQTT",
                 None, id="proteusin"),
    # CP001581.1
    pytest.param("ranthipeptide", "CLM_3470", "MKHIKTINKANIKNSLQKPGCKECANSCQSACKTSCTVANLACEN",
                 None, id="ranthipeptide"),
    # NZ_KB235920.1
    pytest.param("spliceotide", "PLEUR7319_RS0103840",
                 "MSIENAKSFYERVSTDKQFRTQLENTASAEERQKIIQAAGFEFTNQEWEIAKEQILATSESNNGELSEAELTAVSGGVD"
                 "LSIFELLDEEPLFPIRPLYGLPI",
                 "TIGR04103", id="spliceotide"),
])
def test_whole_precursor(options, product, cds_name, translation, anchor):
    builder = RecordBuilder()
    builder.add_cds(100, translation, cds_name)
    builder.add_cds(600, DECOY, "unrelated_cds")
    if anchor:
        builder.add_anchor(1000, domain=anchor)
    record = builder.build(products=[product])

    results = ripps.run_on_record(record, None, options)

    precursor, = results.precursors
    assert precursor.cds.get_name() == cds_name
    assert precursor.ripp_type.name == product.lower()
    assert not precursor.new_orf
    assert not precursor.prepeptide_cores
    assert get_comparippson_queries(results.precursors) == {cds_name: translation}


def test_unannotated_linaridin(options):
    # The cypA coding region from HQ148718.1, with its native GTG start codon.
    coding_sequence = (
        "GTGCGATCTGAGATGACTCTTACGAGCACGAATTCCGCTGAGGCTCTGGCGGCGCAGGACTTTGCGAACACCGTTCTCAGC"
        "GCGGCGGCCCCGGGCTTCCACGCGGACTGCGAGACGCCGGCCATGGCCACCCCGGCCACGCCGACCGTCGCCCAGTTC"
        "GTGATCCAGGGCAGCACGATCTGCCTGGTCTGCTGA"
    )
    builder = RecordBuilder()
    builder.add_cds(600, DECOY, "unrelated_cds")
    record = builder.build(products=["linaridin"])
    start = 100
    end = start + len(coding_sequence)
    record.seq = record.seq[:start] + coding_sequence + record.seq[end:]

    results = ripps.run_on_record(record, None, options)

    precursor, = results.precursors
    assert precursor.new_orf
    assert precursor.ripp_type.name == "linaridin"
    assert precursor.cds.location == FeatureLocation(start, end, strand=1)
    assert precursor.cds.translation == CYPA
