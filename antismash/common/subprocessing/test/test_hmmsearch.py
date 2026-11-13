# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import unittest
from unittest.mock import patch

from antismash.common import subprocessing
from antismash.common.subprocessing import hmmsearch

from .helpers import DummyConfig, DummyResult


class TestOptions(unittest.TestCase):
    def setUp(self):
        config = DummyConfig(paths={"hmmsearch": "/some/non-path"})
        patcher = patch.object(hmmsearch, "get_config", return_value=config)
        patcher.start()
        self.addCleanup(patcher.stop)

    def run_search(self, opts=None):
        with (
            patch.object(hmmsearch, "execute", return_value=DummyResult()) as mocked_execute,
            patch.object(hmmsearch.SearchIO, "parse", return_value=iter([])),
        ):
            subprocessing.run_hmmsearch("query.hmm", ">target\nAAAA", opts=opts)
        mocked_execute.assert_called_once()
        return mocked_execute.call_args[0][0]

    def test_opts_passed_through(self):
        opts = ["-E", "0.1", "--domE", "0.01"]
        command = self.run_search(opts=opts)
        # options must come before the positional query and target arguments
        hmm_index = command.index("query.hmm")
        assert command[hmm_index - len(opts):hmm_index] == opts
        assert command[hmm_index + 1:] == ["-"]

    def test_no_opts(self):
        default = self.run_search()
        assert self.run_search(opts=[]) == default
        assert "-E" not in default
        assert default[-2:] == ["query.hmm", "-"]
