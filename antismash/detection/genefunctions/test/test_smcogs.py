# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import glob
import os
import unittest

from antismash.common.secmet.qualifiers import GeneFunction
from antismash.common.test import helpers
from antismash.config import build_config, destroy_config
from antismash.detection import genefunctions
from antismash.detection.genefunctions.tools.core import HMMFunctionResults
from antismash.detection.genefunctions.tools import smcogs

from .test_core import build_hit


class TestSMCOGLoad(unittest.TestCase):
    def setUp(self):
        self.config = build_config([], isolated=True, modules=[genefunctions])

    def tearDown(self):
        destroy_config()

    def test_load(self):
        database_dir = smcogs.get_database_dir(self.config)
        mapping = smcogs._load_profiles(database_dir)
        alignments = glob.glob(os.path.join(database_dir, "alignments", "smcog*.fasta"))
        assert len(mapping) == len(alignments)
        for key, profile in mapping.items():
            assert isinstance(profile.function, GeneFunction), f"cog annotation {key} has bad type"


class TestAddingToRecord(unittest.TestCase):
    def test_classification_with_colon(self):
        # since SMCOG id and description are stored in a string separated by :,
        # ensure that descriptions containing : are properly handled
        cds = helpers.DummyCDS(locus_tag="test")
        record = helpers.DummyRecord(features=[cds], seq="A"*100)
        record.add_protocluster(helpers.DummyProtocluster(0, 100))
        record.create_candidate_clusters()
        record.create_regions()
        hit = build_hit("SMCOG1212:sodium:dicarboxylate_symporter", 0, 100, 2.3e-126, 416)
        results = HMMFunctionResults(tool="smcogs",
                                     best_hits={cds.get_name(): hit},
                                     function_mapping={cds.get_name(): GeneFunction.TRANSPORT})
        results.add_to_record(record)
        gene_functions = cds.gene_functions.get_by_tool("smcogs")
        assert len(gene_functions) == 1
        assert str(gene_functions[0]).startswith("transport (smcogs) SMCOG1212:sodium:dicarboxylate_symporter")
