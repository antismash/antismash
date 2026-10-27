# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

from types import SimpleNamespace
import unittest

from antismash.common.secmet.locations import FeatureLocation
from antismash.common.secmet.test.helpers import DummyRecord, DummyRegion, DummySubRegion
from antismash.detection.subclusters import html_output
from antismash.detection.subclusters.compounds import CompoundInfo
from antismash.detection.subclusters.predictions import CDSDomainHit, SubclusterPrediction


def build_hit(cds_name, domain_name, description="desc"):
    return CDSDomainHit(domain_name=domain_name, domain_description=description,
                        domain_accession=f"{domain_name}.1", cds_name=cds_name,
                        evalue=1e-10, bitscore=50.)


def build_prediction(location, hits=None, rule_name="SCG0001"):
    return SubclusterPrediction(
        rule=SimpleNamespace(name=rule_name, conditions="(A and B)"),
        location=location,
        compound=CompoundInfo(name=f"{rule_name} compound", smiles="CCO",
                              classification=["amino acid"]),
        domain_hits=hits or [build_hit("cds1", "A")],
    )


def build_results(predictions):
    """ Builds results returning the given predictions for any region """
    return SimpleNamespace(get_predictions_for_region=lambda region: predictions)


class TestWillHandle(unittest.TestCase):
    def test_always(self):
        assert html_output.will_handle([], set())
        assert html_output.will_handle(["NRPS"], {"NRPS"})


class TestJavascriptData(unittest.TestCase):
    def setUp(self):
        self.region = DummyRegion(subregions=[DummySubRegion(start=100, end=500)])
        self.record = DummyRecord(features=[self.region])
        self.record.record_index = 1

    def generate(self, predictions):
        return html_output.generate_javascript_data(self.record, self.region,
                                                    build_results(predictions))

    def test_empty(self):
        assert self.generate([]) == []

    def test_identifiers(self):
        data = self.generate([build_prediction(FeatureLocation(150, 250, 1)),
                              build_prediction(FeatureLocation(300, 400, 1))])
        # numbered from one, matching the anchors in the HTML details
        assert [entry["identifier"] for entry in data] == [
            "subclusters-svg-r1c1-sc1",
            "subclusters-svg-r1c1-sc2",
        ]

    def test_hits_by_cds(self):
        hits = [build_hit("cds1", "A"), build_hit("cds2", "A", description=None),
                build_hit("cds1", "B")]
        cds_results = self.generate([build_prediction(FeatureLocation(150, 250, 1), hits)]
                                    )[0]["cds_results"]

        assert [result["cds"] for result in cds_results] == ["cds1", "cds2"]
        assert cds_results[0]["domains"] == [
            {"name": "A", "description": "desc", "accession": "A.1", "evalue": 1e-10,
             "bitscore": 50.},
            {"name": "B", "description": "desc", "accession": "B.1", "evalue": 1e-10,
             "bitscore": 50.},
        ]
        assert [domain["name"] for domain in cds_results[1]["domains"]] == ["A"]

        # each tooltip names the CDS and its domains
        def span(class_name, text):
            return f'<span class="subclusters-tooltip-{class_name}">{text}</span>'

        first, second = (result["tooltip"] for result in cds_results)
        assert span("cds-name", "cds1") in first
        assert span("domain-name", "A") in first
        assert span("domain-name", "B") in first
        assert span("cds-name", "cds2") in second
        assert span("domain-name", "A") in second
        assert span("domain-name", "B") not in second
        assert span("domain-description", "no description available") in second

    def test_extends(self):
        # the details are tested with the prediction itself, so only check they're included
        data = self.generate([build_prediction(FeatureLocation(50, 250, 1)),
                              build_prediction(FeatureLocation(150, 550, 1))])
        assert [(entry["extends_left"], entry["extends_right"]) for entry in data] == [
            (True, False), (False, True),
        ]
