# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

from pathlib import Path
import shutil

import pytest

from antismash.config import build_config, destroy_config
from antismash.modules.ripps.evidence import Target, find_hits
from antismash.modules.ripps.types._base import ProfileRequirement

DATA = Path(__file__).parent / "data"
# the profiles are built from this motif
MOTIF = "WKCHWGCRLHHKPCTWAEDW"

TARGETS = [
    Target("single copy", f"MMMMMMMMMM{MOTIF}AAAAAAA", frozenset()),
    Target("none", "MAAAAAAAAAAAAAAAAAAAAAAAAAAA", frozenset()),
    Target("double", f"{MOTIF}GGGGGGGGGG{MOTIF}", frozenset()),
]


@pytest.fixture(autouse=True)
def setup_config():
    build_config([])
    yield
    destroy_config()


@pytest.fixture(name="profile", params=["fake_hmmer3.hmm", "fake_hmmer2.hmm"])
def fixture_profile(request, tmp_path):
    # copied, since pressing writes extra files next to the profile
    path = tmp_path / request.param
    shutil.copy(DATA / request.param, path)
    assert ProfileRequirement("prof", path, threshold=0.).prepare_data() == []
    return path


def test_hits(profile):
    req = ProfileRequirement("prof", profile, threshold=10.)
    hits = find_hits(req, TARGETS)

    assert sorted(hits) == ["double", "single copy"]

    single = hits["single copy"]
    assert len(single) == 1
    assert (single[0].start, single[0].end) == (10, 30)

    assert sorted((hit.start, hit.end) for hit in hits["double"]) == [(0, 20), (30, 50)]

    for hit_list in hits.values():
        for hit in hit_list:
            assert hit.requirement is req
            assert hit.score >= 10.


def test_threshold(profile):
    low = find_hits(ProfileRequirement("prof", profile, threshold=10.), TARGETS)
    best = max(hit.score for hit_list in low.values() for hit in hit_list)
    assert find_hits(ProfileRequirement("prof", profile, threshold=best + 1), TARGETS) == {}
