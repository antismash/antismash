# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Test fixtures for RiPP candidate gathering. """

from Bio.Seq import Seq

from antismash.common.secmet import CDSFeature, Record
from antismash.common.secmet.locations import FeatureLocation
from antismash.common.secmet.qualifiers import SecMetQualifier
from antismash.common.secmet.test.helpers import DummyProtocluster

ANCHOR_DOMAIN = "Anchor_domain"
ANCHOR_PEPTIDE = "M" + "S" * 99  # 100 aa, 303 bp with the stop codon
DEFAULT_PRODUCT = DummyProtocluster().product


def make_cds(start: int, peptide: str, name: str, strand: int = 1,
             domains: tuple[str, ...] = ()) -> CDSFeature:
    """ Make a CDS feature with room for the translated residues and a stop codon. """
    location = FeatureLocation(start, start + 3 * (len(peptide) + 1), strand)
    cds = CDSFeature(location, translation=peptide, locus_tag=name)
    if domains:
        cds.sec_met = SecMetQualifier([SecMetQualifier.Domain(domain, 1e-20, 100., 10, "test")
                                       for domain in domains])
    return cds


class RecordBuilder:
    """ Collects annotated CDS features for a record with protoclusters. """
    def __init__(self) -> None:
        self.cdses: list[CDSFeature] = []

    def add_cds(self, start: int, peptide: str, name: str, strand: int = 1,
                domains: tuple[str, ...] = ()) -> CDSFeature:
        """ Adds an annotated CDS at the given position. """
        cds = make_cds(start, peptide, name, strand, domains)
        self.cdses.append(cds)
        return cds

    def add_anchor(self, start: int, name: str = "anchor", domain: str = ANCHOR_DOMAIN,
    ) -> CDSFeature:
        """ Adds an anchor enzyme, with the anchor domain, at the given position """
        return self.add_cds(start, ANCHOR_PEPTIDE, name, domains=(domain,))

    def build(self, protoclusters: list[tuple[int, int]] | None = None,
              products: list[str] | None = None) -> Record:
        """ Builds the record, with one protocluster spanning the record by default.

            If given, products are assigned to the protoclusters in order, otherwise
            all protoclusters have the default product of DummyProtocluster.
        """
        last_cds_end = max(int(cds.location.end) for cds in self.cdses) if self.cdses else 0
        record_length = max(5000, last_cds_end)
        record = Record(Seq("A" * record_length))
        record.id = "test_record"
        for cds in self.cdses:
            record.add_cds_feature(cds)
        if protoclusters is None:
            protoclusters = [(0, len(record))]
        if products is None:
            products = [DEFAULT_PRODUCT] * len(protoclusters)
        assert len(products) == len(protoclusters)
        for (start, end), product in zip(protoclusters, products):
            record.add_protocluster(DummyProtocluster(core_start=start, core_end=end,
                                                      neighbourhood_range=0, product=product))
        return record
