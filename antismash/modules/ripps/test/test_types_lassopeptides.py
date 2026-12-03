# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

""" Tests for the registered lassopeptide RiPP type. """

import pytest

from antismash.modules.ripps.chemistry import calculate_base_masses
from antismash.modules.ripps.types import ALL_RIPPS, GenomicContext, RiPPType


@pytest.fixture(name="lasso_type")
def registered_lasso_type() -> RiPPType:
    assert "lassopeptide" in ALL_RIPPS, "the lassopeptide RiPP type is not registered"
    return ALL_RIPPS["lassopeptide"]


@pytest.mark.parametrize(("core", "ring"), [
    ("GAAAAADAAAAA", "GAAAAAD"),
    ("GAAAAAAEAAAA", "GAAAAAAE"),
    ("GAAAAAAADAAA", "GAAAAAAAD"),
])
def test_macrolactam(lasso_type, core, ring):
    product = lasso_type.model.analyse(core, GenomicContext(domains=(), start_codon="ATG"))
    assert product is not None
    assert product.details["macrolactam"] == ring


@pytest.mark.parametrize(("cysteines", "bridges", "subclass"), [
    (0, 0, "Class II"),
    (2, 1, "Class III"),
    (4, 2, "Class I"),
])
def test_disulfide_bridges_and_masses(lasso_type, cysteines, bridges, subclass):
    core = "GAAAAADAA" + "C" * cysteines + "AAAAAW"
    product = lasso_type.model.analyse(core, GenomicContext(domains=(), start_codon="ATG"))
    assert product is not None
    assert product.subclass == subclass
    assert product.details["disulfide_bridges"] == bridges
    unmodified = calculate_base_masses(core)
    assert unmodified.monoisotopic - product.masses.monoisotopic == pytest.approx(
        18.010565 + 2.01565 * bridges, abs=0.001)
    assert unmodified.average - product.masses.average == pytest.approx(
        18.02 + 2.02 * bridges, abs=0.02)
