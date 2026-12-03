# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

""" Tests for the registered thiopeptide product model. """

import pytest

from antismash.modules.ripps.chemistry import calculate_base_masses
from antismash.modules.ripps.types import ALL_RIPPS, GenomicContext, ProductModel
from antismash.modules.ripps.types.thiopeptides import predict_macrocycle


@pytest.fixture(name="thio_model")
def registered_thio_model() -> ProductModel:
    assert "thiopeptide" in ALL_RIPPS, "the thiopeptide RiPP type is not registered"
    return ALL_RIPPS["thiopeptide"].model


@pytest.mark.parametrize(("core", "expected"), [
    ("SAAAAAAAASC", "26-member"),
    ("SAAAAAAAAASSSSSS", "35-member"),
    ("SDDDDDDDDDSC", "29-member"),
    # 17-residue cores starting with T/I/V have their first four residues skipped
    ("TAAASDDDDDDDDSCDD", "26-member"),
    # no leading serine
    ("AAAAAAAAASC", ""),
    # leading serine, but no macrocycle-forming motif
    ("SAAAAAAAAAAA", ""),
])
def test_predict_macrocycle(core, expected):
    assert predict_macrocycle(core) == expected


def test_analyse_without_thio_core_start(thio_model):
    # e.g. a linear azole-containing peptide without the thiopeptide core start
    core = "AAAAGGGGCCCC"
    context = GenomicContext(domains=(), start_codon="ATG")
    product = thio_model.analyse(core, context)
    assert product is not None
    assert product.masses == calculate_base_masses(core)
    assert product.details == {"mass_basis": "Unmodified core"}
    assert "macrocycle" not in product.details
    assert not product.subclass
