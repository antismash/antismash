# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import pytest
from Bio.SearchIO._model import HSP, HSPFragment, QueryResult
from Bio.SearchIO._model import Hit as SearchHit

from antismash.common import subprocessing
from antismash.modules.ripps.types._base import (
    CandidateConstraints,
    DynamicRequirement,
    Hit,
    ProfileRequirement,
    RegexMatchRegion,
    RegexRequirement,
    RiPPType,
    Scoring,
    Target,
)


def make_target(name: str = "a", translation: str = "MAGIC") -> Target:
    return Target(name, translation, frozenset())


def gather_hits(requirements, targets: list[Target]) -> dict[str, list[Hit]]:
    ripp_type = RiPPType(
        name="test-type",
        description="a test type",
        constraints=CandidateConstraints(min_length=5, max_length=50,
                                         anchor_domains=frozenset({"Anchor"})),
        scoring=Scoring(
            requirements=tuple(requirements),
            threshold=1.,
        ),
        products=frozenset({"test-product"}),
    )
    return ripp_type.find_hits(targets)


def positions(hits: list[Hit]) -> list[tuple[int, int]]:
    return sorted((hit.start, hit.end) for hit in hits)


# hits

@pytest.mark.parametrize("start, end", [(0, 0), (0, 5), (3, 3)])
def test_hit_valid_coordinates(start, end):
    hit = Hit(RegexRequirement("motif", "C"), start=start, end=end, raw_score=1.)
    assert (hit.start, hit.end) == (start, end)


@pytest.mark.parametrize("start, end", [(-1, 5), (-2, -1), (5, 4)])
def test_hit_invalid_coordinates(start, end):
    with pytest.raises(ValueError):
        Hit(RegexRequirement("motif", "C"), start=start, end=end, raw_score=1.)


# regex requirements

def test_regex_full():
    req = RegexRequirement("motif", "CC", score=2.5)
    hits = req.find_hits([make_target(translation="ACCAAACC")])
    assert list(hits) == ["a"]
    assert positions(hits["a"]) == [(1, 3), (6, 8)]
    for hit in hits["a"]:
        assert hit.requirement is req
        assert hit.raw_score == 2.5


def test_regex_hit_covers_match():
    translation = "MKTAYIAKQR"
    req = RegexRequirement("motif", "YIA.Q", score=1.)
    hit = req.find_hits([make_target(translation=translation)])["a"][0]
    assert translation[hit.start:hit.end] == "YIAKQ"


def test_regex_no_match():
    req = RegexRequirement("motif", "W", score=1.)
    assert req.find_hits([make_target(translation="MAGIC")]) == {}


def test_regex_only_matching_targets():
    req = RegexRequirement("motif", "C", score=1.)
    targets = [
        make_target("with", "MAGIC"),
        make_target("without", "MAGI"),
    ]
    hits = req.find_hits(targets)
    assert list(hits) == ["with"]
    assert positions(hits["with"]) == [(4, 5)]


def test_regex_default_score_is_kept():
    # positioning-only regexes have a score of 0, but still have to produce hits
    req = RegexRequirement("site", "GG")
    hits = req.find_hits([make_target(translation="AAGGAA")])
    assert positions(hits["a"]) == [(2, 4)]
    assert hits["a"][0].raw_score == 0.


def test_regex_overlapping():
    # every possible start of a match has to be reported, not just non-overlapping ones
    req = RegexRequirement("motif", "[ST]..C", score=1.)
    hits = req.find_hits([make_target(translation="SSSSCAAA")])
    assert positions(hits["a"]) == [(1, 5)]

    req = RegexRequirement("motif", "[ST].{2,3}C", score=1.)
    hits = req.find_hits([make_target(translation="SSSSCAAA")])
    assert positions(hits["a"]) == [(0, 5), (1, 5)]

    req = RegexRequirement("motif", "AA", score=1.)
    hits = req.find_hits([make_target(translation="AAAA")])
    assert positions(hits["a"]) == [(0, 2), (1, 3), (2, 4)]


def test_regex_zero_length():
    req = RegexRequirement("start", "^", score=1.)
    hits = req.find_hits([make_target(translation="MAGIC")])
    assert positions(hits["a"]) == [(0, 0)]

    req = RegexRequirement("before-c", "(?=C)", score=1.)
    hits = req.find_hits([make_target(translation="CACAC")])
    assert positions(hits["a"]) == [(0, 0), (2, 2), (4, 4)]


@pytest.mark.parametrize("pattern, expected", [
    ("$", [(5, 5)]),
    ("C*$", [(4, 5), (5, 5)]),
    ("(?=X)|$", [(5, 5)]),
])
def test_regex_zero_length_at_end(pattern, expected):
    # a zero-length match at the very end must be reported once, without looping forever
    req = RegexRequirement("end", pattern, score=1.)
    hits = req.find_hits([make_target(translation="MAGIC")])
    assert positions(hits["a"]) == expected


@pytest.mark.parametrize("region", [RegexMatchRegion.FULL, RegexMatchRegion.C_TERMINAL])
def test_regex_zero_length_at_end_of_region(region):
    req = RegexRequirement("end", "$", score=1., region=region)
    hits = req.find_hits([make_target(translation="CACAACAACA")])
    assert positions(hits["a"]) == [(10, 10)]


@pytest.mark.parametrize("region, expected", [
    (RegexMatchRegion.FULL, [(0, 1), (2, 3), (5, 6), (8, 9)]),
    (RegexMatchRegion.N_TERMINAL, [(0, 1), (2, 3)]),
    (RegexMatchRegion.C_TERMINAL, [(5, 6), (8, 9)]),
])
def test_regex_regions(region, expected):
    # 10 residues, split into halves of 0..5 and 5..10
    req = RegexRequirement("motif", "C", score=1., region=region)
    hits = req.find_hits([make_target(translation="CACAACAACA")])
    assert positions(hits["a"]) == expected


@pytest.mark.parametrize("region, expected", [
    (RegexMatchRegion.N_TERMINAL, [(0, 1)]),
    (RegexMatchRegion.C_TERMINAL, [(2, 3), (4, 5)]),
])
def test_regex_regions_odd_length(region, expected):
    # with an odd length, the extra residue is part of the C-terminal half
    req = RegexRequirement("motif", "C", score=1., region=region)
    hits = req.find_hits([make_target(translation="CACAC")])
    assert positions(hits["a"]) == expected


@pytest.mark.parametrize("region", [RegexMatchRegion.N_TERMINAL, RegexMatchRegion.C_TERMINAL])
def test_regex_regions_no_match_across_halves(region):
    # the motif spans the middle, so neither half contains it
    req = RegexRequirement("motif", "CC", score=1., region=region)
    assert req.find_hits([make_target(translation="AAACCAAA")]) == {}


def test_regex_c_terminal_anchor():
    # anchors apply to the region searched, positions are still relative to the full sequence
    req = RegexRequirement("motif", "^A", score=1., region=RegexMatchRegion.C_TERMINAL)
    hits = req.find_hits([make_target(translation="MMMMAAAA")])
    assert positions(hits["a"]) == [(4, 5)]


# dynamic requirements

def find_gi(sequence: str) -> tuple[int, int] | None:
    start = sequence.find("GI")
    if start == -1:
        return None
    return start, start + 2


def test_dynamic_multiple_targets():
    req = DynamicRequirement("dynamic", find_gi, score=3.)
    targets = [
        make_target("one", "MAGIC"),
        make_target("two", "MAGA"),
        make_target("three", "GIAGI"),
    ]
    hits = req.find_hits(targets)
    assert hits == {
        "one": [Hit(req, start=2, end=4, raw_score=3.)],
        "three": [Hit(req, start=0, end=2, raw_score=3.)],
    }
    assert hits["one"][0].requirement is req


def test_dynamic_no_hit():
    req = DynamicRequirement("dynamic", find_gi, score=3.)
    assert req.find_hits([make_target(translation="MAGA")]) == {}


# profile requirements, with the HMMER runs replaced by results shaped like the real thing

@pytest.fixture(name="hmmer3_profile")
def fixture_hmmer3_profile(tmp_path):
    path = tmp_path / "fake3.hmm"
    path.write_text("HMMER3/f [3.4 | Aug 2023]\nNAME  fake-motif\n")
    return path


@pytest.fixture(name="hmmer2_profile")
def fixture_hmmer2_profile(tmp_path):
    path = tmp_path / "fake2.hmm"
    path.write_text("HMMER2.0  [2.3.2]\nNAME  fake-motif\n")
    return path


def make_hsp(hit_id: str, query_id: str, *, query_coords: tuple[int, int],
             hit_coords: tuple[int, int], bitscore: float) -> HSP:
    fragment = HSPFragment(hit_id, query_id)
    fragment.query_start, fragment.query_end = query_coords
    fragment.hit_start, fragment.hit_end = hit_coords
    hsp = HSP([fragment])
    hsp.bitscore = bitscore
    return hsp


def fake_scan(fasta: str, hits: dict[str, list[tuple[int, int, float]]]) -> list[QueryResult]:
    """ Builds results as hmmscan and hmmpfam2 would: each sequence is a query,
        the profile is the hit, and sequence coordinates are query coordinates.

        Arguments:
            fasta: the fasta given to the runner
            hits: a mapping of sequence (not identifier) to (start, end, bitscore)
    """
    lines = fasta.strip().splitlines()
    results = []
    for header, sequence in zip(lines[::2], lines[1::2]):
        seq_id = header[1:].split()[0]
        search_hits = []
        if sequence in hits:
            hsps = [
                make_hsp("fake-motif", seq_id, query_coords=(start, end), hit_coords=(0, 20),
                         bitscore=score)
                for start, end, score in hits[sequence]
            ]
            search_hits.append(SearchHit(hsps))
        results.append(QueryResult(search_hits, id=seq_id))
    return results


@pytest.fixture(name="mock_hmmer")
def fixture_mock_hmmer(monkeypatch):
    """ Replaces both HMMER runners. Set `found` to a mapping of
        sequence -> [(start, end, bitscore)] before searching.
    """
    class Runs:
        found: dict[str, list[tuple[int, int, float]]] = {}
        hmmscan = 0
        hmmpfam2 = 0

    runs = Runs()

    def hmmscan(_profile, fasta, *_args, **_kwargs):
        runs.hmmscan += 1
        return fake_scan(fasta, runs.found)

    def hmmpfam2(_profile, fasta, *_args, **_kwargs):
        runs.hmmpfam2 += 1
        return fake_scan(fasta, runs.found)

    monkeypatch.setattr(subprocessing, "run_hmmscan", hmmscan)
    monkeypatch.setattr(subprocessing, "run_hmmpfam2", hmmpfam2)
    return runs


PROFILE_TARGETS = [
    Target("first gene", "MAAAAKCHWGCRLHHAAAA", frozenset()),
    Target("second", "MGGGGGGGGGGGG", frozenset()),
    Target("third", "MKCHWGCRLHHGGGGKCHWGCRLHH", frozenset()),
]


@pytest.mark.parametrize("profile_fixture, runner", [
    ("hmmer3_profile", "hmmscan"),
    ("hmmer2_profile", "hmmpfam2"),
])
def test_profile_uses_engine_of_profile(profile_fixture, runner, mock_hmmer, request):
    profile = request.getfixturevalue(profile_fixture)
    req = ProfileRequirement("prof", profile, threshold=10.)
    req.find_hits(PROFILE_TARGETS)
    assert getattr(mock_hmmer, runner) == 1
    other = "hmmpfam2" if runner == "hmmscan" else "hmmscan"
    assert getattr(mock_hmmer, other) == 0


@pytest.mark.parametrize("profile_fixture", ["hmmer3_profile", "hmmer2_profile"])
def test_profile_hits(profile_fixture, mock_hmmer, request):
    profile = request.getfixturevalue(profile_fixture)
    mock_hmmer.found = {
        "MAAAAKCHWGCRLHHAAAA": [(5, 15, 30.5)],
        "MKCHWGCRLHHGGGGKCHWGCRLHH": [(1, 11, 25.), (15, 25, 24.)],
    }
    req = ProfileRequirement("prof", profile, threshold=10.)
    hits = req.find_hits(PROFILE_TARGETS)

    # names are mapped back, even with whitespace in them
    assert sorted(hits) == ["first gene", "third"]
    assert positions(hits["first gene"]) == [(5, 15)]
    assert positions(hits["third"]) == [(1, 11), (15, 25)]
    # scores are the raw bitscores, not weighted
    assert hits["first gene"][0].raw_score == 30.5
    assert sorted(hit.raw_score for hit in hits["third"]) == [24., 25.]
    for hit_list in hits.values():
        for hit in hit_list:
            assert hit.requirement is req


@pytest.mark.parametrize("profile_fixture", ["hmmer3_profile", "hmmer2_profile"])
def test_profile_threshold(profile_fixture, mock_hmmer, request):
    profile = request.getfixturevalue(profile_fixture)
    mock_hmmer.found = {
        "MAAAAKCHWGCRLHHAAAA": [(5, 15, 9.99)],
        "MKCHWGCRLHHGGGGKCHWGCRLHH": [(1, 11, 25.), (15, 25, 10.)],
    }
    req = ProfileRequirement("prof", profile, threshold=10.)
    hits = req.find_hits(PROFILE_TARGETS)
    # hits exactly at the threshold count, those below don't
    assert list(hits) == ["third"]
    assert positions(hits["third"]) == [(1, 11), (15, 25)]


@pytest.mark.usefixtures("mock_hmmer")
@pytest.mark.parametrize("profile_fixture", ["hmmer3_profile", "hmmer2_profile"])
def test_profile_no_hits(profile_fixture, request):
    profile = request.getfixturevalue(profile_fixture)
    req = ProfileRequirement("prof", profile, threshold=10.)
    assert req.find_hits(PROFILE_TARGETS) == {}


@pytest.mark.parametrize("profile_fixture", ["hmmer3_profile", "hmmer2_profile"])
def test_profile_duplicate_sequences(profile_fixture, mock_hmmer, request):
    # different targets can share a translation, e.g. multiple copies of a precursor
    profile = request.getfixturevalue(profile_fixture)
    targets = [
        Target("a", "MAAAAKCHWGCRLHHAAAA", frozenset()),
        Target("b", "MGGGGG", frozenset()),
        Target("c", "MAAAAKCHWGCRLHHAAAA", frozenset()),
    ]
    mock_hmmer.found = {"MAAAAKCHWGCRLHHAAAA": [(5, 15, 30.)]}
    req = ProfileRequirement("prof", profile, threshold=10.)
    hits = req.find_hits(targets)
    assert sorted(hits) == ["a", "c"]
    assert positions(hits["a"]) == positions(hits["c"]) == [(5, 15)]


# general

@pytest.mark.parametrize("req", [
    RegexRequirement("motif", "C", score=1.),
    DynamicRequirement("dynamic", find_gi, score=1.),
], ids=["regex", "dynamic"])
def test_no_targets(req):
    assert req.find_hits([]) == {}


def test_no_targets_profile_runs_nothing(hmmer3_profile, mock_hmmer):
    req = ProfileRequirement("prof", hmmer3_profile, threshold=10.)
    assert req.find_hits([]) == {}
    assert mock_hmmer.hmmscan == 0
    assert mock_hmmer.hmmpfam2 == 0


# gathering hits for all requirements of a RiPP type

def test_gather_merges_requirement_types(hmmer3_profile, mock_hmmer):
    regex = RegexRequirement("motif", "KCH", score=1.)
    dynamic = DynamicRequirement("dynamic", find_gi, score=2.)
    profile = ProfileRequirement("prof", hmmer3_profile, threshold=10.)
    target = make_target("a", "MAAAAKCHWGIRLHHAAAA")
    mock_hmmer.found = {target.translation: [(5, 15, 30.)]}

    hits = gather_hits([regex, dynamic, profile], [target])

    assert list(hits) == ["a"]
    by_requirement = {(hit.requirement.id, hit.start, hit.end) for hit in hits["a"]}
    assert by_requirement == {("motif", 5, 8), ("dynamic", 9, 11), ("prof", 5, 15)}


def test_gather_matches_individual_results():
    requirements = [
        RegexRequirement("c", "C", score=1.),
        RegexRequirement("g", "G", score=1.),
        DynamicRequirement("dynamic", find_gi, score=2.),
    ]
    targets = [
        make_target("a", "MAGIC"),
        make_target("b", "CCGIC"),
    ]
    gathered = gather_hits(requirements, targets)
    for target in targets:
        individual = [
            hit
            for requirement in requirements
            for hit in requirement.find_hits(targets).get(target.name, [])
        ]
        assert sorted(gathered[target.name], key=repr) == sorted(individual, key=repr)


def test_gather_sorted_by_position():
    requirements = [
        DynamicRequirement("dynamic", find_gi, score=2.),
        RegexRequirement("late", "IC", score=1.),
        RegexRequirement("early", "AG", score=1.),
        RegexRequirement("short", "^M", score=1.),
        RegexRequirement("long", "^MAG", score=1.),
    ]
    hits = gather_hits(requirements, [make_target("a", "MAGIC")])
    # by start, then by end
    assert [(hit.requirement.id, hit.start, hit.end) for hit in hits["a"]] == [
        ("short", 0, 1),
        ("long", 0, 3),
        ("early", 1, 3),
        ("dynamic", 2, 4),
        ("late", 3, 5),
    ]


def test_gather_skips_targets_without_hits():
    requirements = [
        RegexRequirement("c", "C", score=1.),
        DynamicRequirement("dynamic", find_gi, score=2.),
    ]
    targets = [
        make_target("regex", "MAGAC"),
        make_target("none", "MAGA"),
        make_target("dynamic", "MAGI"),
    ]
    hits = gather_hits(requirements, targets)
    assert sorted(hits) == ["dynamic", "regex"]


def test_gather_no_hits():
    hits = gather_hits([RegexRequirement("c", "W", score=1.)], [make_target()])
    assert hits == {}


def test_gather_nothing_to_search(hmmer3_profile, mock_hmmer):
    requirements = [
        RegexRequirement("c", "C", score=1.),
        ProfileRequirement("prof", hmmer3_profile, threshold=10.),
    ]
    assert gather_hits([], [make_target()]) == {}
    assert gather_hits(requirements, []) == {}
    assert mock_hmmer.hmmscan == 0


def test_gather_duplicate_target_names():
    # hits are keyed by name, so duplicates would silently merge hits from different targets
    targets = [
        make_target("a", "MAGIC"),
        make_target("b", "MAGIC"),
        make_target("a", "CCCCC"),
    ]
    with pytest.raises(ValueError):
        gather_hits([RegexRequirement("c", "C", score=1.)], targets)
