# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import unittest

from antismash.modules.ripps.chemistry import calculate_base_masses
from antismash.modules.ripps.types import _product as product


class TestDomainDistance(unittest.TestCase):
    def test_negative_distance(self):
        with self.assertRaises(ValueError):
            product.DomainDistance(name="test", distance=-1)


class TestGenomicContext(unittest.TestCase):
    def test_start_codon_uppercase(self):
        gc = product.GenomicContext(
            domains=(),
            start_codon="atg",
        )
        assert gc.start_codon == "ATG"

    def test_start_codon_invalid(self):
        with self.assertRaises(ValueError):
            product.GenomicContext(
                domains=(),
                start_codon="AT",
            )

    def test_anchor(self):
        gc = product.GenomicContext(
            domains=(),
            start_codon="ATG",
            anchor_distance=100,
            same_strand_as_anchor=True,
        )
        assert gc.anchor_distance == 100
        assert gc.same_strand_as_anchor

    def test_anchor_invalid(self):
        cases = [
            # distance and strand have to be set together
            (None, True),
            (100, None),
            # distances can't be negative
            (-1, True),
        ]
        for distance, same_strand in cases:
            with self.subTest(distance=distance, same_strand=same_strand), \
                    self.assertRaises(ValueError):
                product.GenomicContext(
                    domains=(),
                    start_codon="ATG",
                    anchor_distance=distance,
                    same_strand_as_anchor=same_strand,
                )

    def test_negative_distance(self):
        gc = product.GenomicContext(
            domains=(),
            start_codon="ATG",
        )
        with self.assertRaises(ValueError):
            gc.get_domains_within(-1)

    def test_no_domains(self):
        gc = product.GenomicContext(
            domains=(),
            start_codon="ATG",
        )
        assert gc.get_domains_within(1) == []

    def test_domains_within(self):
        alice_distance = product.DomainDistance("alice", 50)
        bob_distance = product.DomainDistance("bob", 100)
        other_alice_distance = product.DomainDistance("alice", 150)
        gc = product.GenomicContext(
            domains=(alice_distance, bob_distance, other_alice_distance),
            start_codon="ATG",
        )
        cases = [
            (49, []),
            # the boundary is inclusive
            (50, [alice_distance]),
            (99, [alice_distance]),
            (100, [alice_distance, bob_distance]),
            (150, [alice_distance, bob_distance, other_alice_distance]),
            (151, [alice_distance, bob_distance, other_alice_distance]),
        ]
        for max_distance, expected in cases:
            with self.subTest(max_distance=max_distance):
                assert gc.get_domains_within(max_distance) == expected


class TestProduct(unittest.TestCase):
    @staticmethod
    def _make_product(details) -> product.Product:
        return product.Product(
            calculate_base_masses("MAGIC"),
            details=details,
        )

    def test_details_keys(self):
        assert self._make_product({"foo": "bar"}).details == {"foo": "bar"}
        with self.assertRaises(ValueError):
            self._make_product({"foo bar": "baz"})


class TestProductModel(unittest.TestCase):
    def test_analyse(self):
        expected = calculate_base_masses("MAGIC")
        gc = product.GenomicContext(
            domains=(),
            start_codon="ATG",
        )
        pm = product.ProductModel()
        prod = pm.analyse("MAGIC", gc)

        assert prod
        assert prod.masses == expected
        assert prod.details == {}
        assert prod.subclass is None
