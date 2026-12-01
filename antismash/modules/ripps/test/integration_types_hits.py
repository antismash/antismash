# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import shutil
import tempfile
import unittest
from pathlib import Path
from typing import ClassVar

from antismash.config import build_config, destroy_config
from antismash.modules.ripps.types._base import ProfileRequirement, Target


class TestProfileHits(unittest.TestCase):
    DATA = Path(__file__).parent / "data"
    PROFILE_NAMES = ("fake_hmmer3.hmm", "fake_hmmer2.hmm")
    # the profiles are built from this motif
    MOTIF = "WKCHWGCRLHHKPCTWAEDW"
    TARGETS: ClassVar[list[Target]] = [
        Target("single copy", f"MMMMMMMMMM{MOTIF}AAAAAAA", frozenset()),
        Target("none", "MAAAAAAAAAAAAAAAAAAAAAAAAAAA", frozenset()),
        Target("double", f"{MOTIF}GGGGGGGGGG{MOTIF}", frozenset()),
    ]

    def setUp(self):
        build_config([])
        self.addCleanup(destroy_config)
        temp_dir = tempfile.TemporaryDirectory()  # pylint: disable=consider-using-with
        self.addCleanup(temp_dir.cleanup)
        self.profiles = {}
        for name in self.PROFILE_NAMES:
            # copied, since pressing writes extra files next to the profile
            path = Path(temp_dir.name) / name
            shutil.copy(self.DATA / name, path)
            assert ProfileRequirement("prof", path, threshold=0.).prepare_data() == []
            self.profiles[name] = path

    def test_hits(self):
        for name, profile in self.profiles.items():
            with self.subTest(profile=name):
                req = ProfileRequirement("prof", profile, threshold=10.)
                hits = req.find_hits(self.TARGETS)

                assert sorted(hits) == ["double", "single copy"]

                single = hits["single copy"]
                assert len(single) == 1
                assert (single[0].start, single[0].end) == (10, 30)

                assert sorted((hit.start, hit.end) for hit in hits["double"]) == [
                    (0, 20), (30, 50),
                ]

                for hit_list in hits.values():
                    for hit in hit_list:
                        assert hit.requirement is req
                        assert hit.raw_score >= 10.

    def test_threshold(self):
        for name, profile in self.profiles.items():
            with self.subTest(profile=name):
                low = ProfileRequirement("prof", profile, threshold=10.).find_hits(self.TARGETS)
                best = max(hit.raw_score for hit_list in low.values() for hit in hit_list)
                high = ProfileRequirement("prof", profile, threshold=best + 1)
                assert high.find_hits(self.TARGETS) == {}
