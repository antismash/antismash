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
        self.assertEqual(gc.start_codon, "ATG")

    def test_start_codon_invalid(self):
        with self.assertRaises(ValueError):
            product.GenomicContext(
                domains=(),
                start_codon="AT",
            )

    def test_anchor_distance_strand_set_together(self):
        gc = product.GenomicContext(
            domains=(),
            start_codon="ATG",
            anchor_distance=100,
            same_strand_as_anchor=True,
        )
        self.assertEqual(gc.anchor_distance, 100)
        self.assertTrue(gc.same_strand_as_anchor)

        with self.assertRaises(ValueError):
            product.GenomicContext(
                domains=(),
                start_codon="ATG",
                anchor_distance=None,
                same_strand_as_anchor=True,
            )

        with self.assertRaises(ValueError):
            product.GenomicContext(
                domains=(),
                start_codon="ATG",
                anchor_distance=100,
                same_strand_as_anchor=None,
            )

    def test_anchor_distance(self):
        gc = product.GenomicContext(
            domains=(),
            start_codon="ATG",
            anchor_distance=100,
            same_strand_as_anchor=True,
        )
        self.assertEqual(gc.anchor_distance, 100)
        self.assertTrue(gc.same_strand_as_anchor)

        with self.assertRaises(ValueError):
            product.GenomicContext(
                domains=(),
                start_codon="ATG",
                anchor_distance=-1,
                same_strand_as_anchor=True,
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
        self.assertEqual(gc.get_domains_within(1), [])

    def test_boundary_inclusive(self):
        bob_distance = product.DomainDistance("bob", 100)
        gc = product.GenomicContext(
            domains=(bob_distance,),
            start_codon="ATG",
        )
        self.assertEqual(gc.get_domains_within(99), [])
        self.assertEqual(gc.get_domains_within(100), [bob_distance])
        self.assertEqual(gc.get_domains_within(101), [bob_distance])

    def test_distances_ordered(self):
        alice_distance = product.DomainDistance("alice", 50)
        bob_distance = product.DomainDistance("bob", 100)
        other_alice_distance = product.DomainDistance("alice", 150)
        gc = product.GenomicContext(
            domains=(alice_distance, bob_distance, other_alice_distance),
            start_codon="ATG",
        )
        self.assertEqual(gc.get_domains_within(50), [alice_distance])
        self.assertEqual(gc.get_domains_within(100), [
            alice_distance, bob_distance])
        self.assertEqual(gc.get_domains_within(150), [
            alice_distance, bob_distance, other_alice_distance])


class TestProduct(unittest.TestCase):
    @staticmethod
    def _make_product(details) -> product.Product:
        return product.Product(
            calculate_base_masses("MAGIC"),
            details=details
        )

    def test_post_init(self):
        self._make_product({"foo": "bar"})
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
        self.assertEqual(prod.masses, expected)
        self.assertEqual(prod.details, {})
        self.assertIsNone(prod.subclass)
