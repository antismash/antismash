# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

""" Tests for the registered sactipeptide product model. """

import pytest

from antismash.modules.ripps.chemistry import calculate_base_masses
from antismash.modules.ripps.types import ALL_RIPPS, GenomicContext, ProductModel


@pytest.fixture(name="sacti_model")
def registered_sacti_model() -> ProductModel:
    assert "sactipeptide" in ALL_RIPPS, "the sactipeptide RiPP type is not registered"
    return ALL_RIPPS["sactipeptide"].model


def test_core_without_cysteine(sacti_model):
    context = GenomicContext(domains=(), start_codon="ATG")
    assert sacti_model.analyse("AAAAAAAA", context) is None


@pytest.mark.parametrize(("core", "crosslinks"), [
    ("CAAAAAAA", 1),
    ("CAAAAAAACAAAAAAA", 2),
])
def test_crosslinked_product_masses(sacti_model, core, crosslinks):
    context = GenomicContext(domains=(), start_codon="ATG")
    product = sacti_model.analyse(core, context)
    assert product is not None
    unmodified = calculate_base_masses(core)
    assert unmodified.monoisotopic - product.masses.monoisotopic == pytest.approx(
        2.01565 * crosslinks, abs=0.001)
    assert unmodified.average - product.masses.average == pytest.approx(
        2.02 * crosslinks, abs=0.01)
