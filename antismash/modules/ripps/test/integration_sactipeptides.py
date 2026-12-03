# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

""" End-to-end tests for sactipeptide prediction with the shared RiPP module. """

import pytest

import antismash
from antismash.common import path
from antismash.common.test import helpers
from antismash.config import build_config, destroy_config
from antismash.modules import ripps
from antismash.modules.ripps.results import RiPPResults


@pytest.mark.parametrize("filename", [
    pytest.param("AP012495.1_c14.gbk", id="annotated"),
    pytest.param("AP012495.1_c14_missing_precursor.gbk", id="unannotated"),
])
def test_ap012495(filename):
    genbank = path.get_full_path(__file__, "data", filename)
    args = helpers.build_module_limitation_arg([ripps, antismash.outputs.gbk], include_all_outputs=False)
    options = build_config(args + ["--cpus", "1"],
                           isolated=True, modules=antismash.get_all_modules())
    try:
        results = helpers.run_and_regenerate_results_for_module(genbank, ripps, options)
    finally:
        destroy_config()
    assert isinstance(results, RiPPResults)
    predictions = [precursor for precursor in results.precursors
                   if precursor.ripp_type.name == "sactipeptide"]
    assert [(precursor.cds.location.start, precursor.cds.location.end)
            for precursor in predictions] == [(9735, 9867)]
    precursor, = predictions

    leader = "MKKAVIVENK"
    core = "GCATCSIGAACLVDGPIPDFEIAGATGLFGLWG"
    assert precursor.cds.translation == leader + core
    prepeptide, = precursor.prepeptide_cores
    assert prepeptide.core == core
    assert prepeptide.location.start == 9765
    assert prepeptide.location.end == 9864
