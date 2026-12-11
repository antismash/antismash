# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

from dataclasses import replace
from pathlib import Path

import pytest

from antismash.common.secmet.test.helpers import DummyCDS
from antismash.modules.ripps.types import _base as base


def test_get_data_path():
    assert base.get_data_path("foo") == Path(__file__).parent.parent / "data" / "foo"

@pytest.mark.parametrize(
    "profile_content,expected_engine",
    [
        (
            "HMMER2/fake_profile\nNAME  fake_profile\n",
            base.HMMEngine.HMMER2,
        ),
        (
            "HMMER3/fake_profile\nNAME  fake_profile\n",
            base.HMMEngine.HMMER3,
        ),
    ],
)
def test_get_hmm_engine(profile_content, expected_engine, tmp_path):
    profile_path = tmp_path / "fake_profile.hmm"
    profile_path.write_text(profile_content)

    engine = base.get_hmm_engine(profile_path)
    assert engine == expected_engine


def make_regex(id_: str = "fake-re", pattern: str = "FAKE", score: float = 1.0,
               **kwargs) -> base.RegexRequirement:
    return base.RegexRequirement(id_, pattern, score=score, **kwargs)


def make_type(**overrides) -> base.RiPPType:
    """ Builds a minimal, valid RiPP type, with any given fields replaced """
    ripp_type = base.RiPPType(
        name="test",
        description="A test RiPP type",
        constraints=base.CandidateConstraints(
            min_length=5,
            max_length=20,
            anchor_domains=frozenset({"fake_anchor"}),
            max_distance_to_anchor=200,
        ),
        scoring=base.Scoring(requirements=(make_regex(),), threshold=1),
        products=frozenset({"testipeptide"}),
    )
    scoring_overrides = {key: overrides.pop(key) for key in ("requirements", "threshold", "context")
                         if key in overrides}
    if scoring_overrides:
        overrides["scoring"] = replace(ripp_type.scoring, **scoring_overrides)
    return replace(ripp_type, **overrides)


@pytest.fixture(name="hmmer3_profile")
def fixture_hmmer3_profile(tmp_path):
    path = tmp_path / "fake.hmm"
    path.write_text("HMMER3/f [3.1b2 | February 2015]\nNAME  fake\n")
    return path


class TestValidateBasics:
    def test_valid(self):
        assert make_type().validate() == []

    @pytest.mark.parametrize("name", ["test", "test-2", "t"])
    def test_good_name(self, name):
        assert make_type(name=name).validate() == []

    @pytest.mark.parametrize("name", ["", "Test", "2test", "-test", "test_type", "test type"])
    def test_bad_name(self, name):
        assert make_type(name=name).validate()

    def test_empty_description(self):
        assert make_type(description="").validate()

    def test_threshold(self):
        assert make_type(threshold=0.1).validate() == []
        assert make_type(threshold=-0.1).validate()
        assert make_type(threshold=0.).validate()

    def test_empty_products(self):
        assert make_type(products=frozenset()).validate()

    def test_errors_accumulate(self):
        # independent problems should all be reported, not just the first
        single = len(make_type(name="Bad").validate())
        double = len(make_type(name="Bad", description="").validate())
        assert double > single > 0


class TestValidateCandidates:
    @staticmethod
    def make_candidates(**overrides) -> base.CandidateConstraints:
        candidates = base.CandidateConstraints(min_length=5, max_length=20)
        return replace(candidates, **overrides)

    def test_valid(self):
        assert self.make_candidates().validate() == []

    @pytest.mark.parametrize("kwargs", [
        {"min_length": 1},
        {"min_length": 5, "max_length": 5},
        {"max_distance_to_anchor": 0},
    ])
    def test_boundaries_valid(self, kwargs):
        assert self.make_candidates(**kwargs).validate() == []

    @pytest.mark.parametrize("min_length", [0, -1])
    def test_min_length_too_small(self, min_length):
        assert self.make_candidates(min_length=min_length).validate()

    @pytest.mark.parametrize("max_length", [4, 0, -1])
    def test_max_length_below_min_length(self, max_length):
        assert self.make_candidates(max_length=max_length).validate()

    def test_negative_distance_to_anchor(self):
        assert self.make_candidates(max_distance_to_anchor=-1).validate()

    def test_errors_accumulate(self):
        # independent problems should all be reported, not just the first
        single = len(self.make_candidates(max_distance_to_anchor=-1).validate())
        double = len(self.make_candidates(max_length=4, max_distance_to_anchor=-1).validate())
        assert double > single > 0

    def test_reported_by_type(self):
        candidates = self.make_candidates(max_distance_to_anchor=-1)
        assert make_type(constraints=candidates).validate()


class TestIsValidCandidate:
    @staticmethod
    def make_cds(name: str, length: int = 10) -> DummyCDS:
        return DummyCDS(locus_tag=name, translation="M" * length)

    @staticmethod
    def distances(table: dict[str, int]):
        """ A distance callback using the given distances from the candidate to each anchor """
        def callback(cds, anchor):
            assert cds.get_name() == "query"
            return table[anchor.get_name()]
        return callback

    @staticmethod
    def make_constraints(**overrides) -> base.CandidateConstraints:
        args = {"min_length": 5, "max_length": 20, "anchor_domains": frozenset({"anchor_domain"}),
                "max_distance_to_anchor": 100}
        args.update(overrides)
        return base.CandidateConstraints(**args)

    @pytest.mark.parametrize("length, valid", [(4, False), (5, True), (20, True), (21, False)])
    def test_length(self, length, valid):
        anchor = self.make_cds("anchor")
        result = self.make_constraints().is_valid_candidate(
            self.make_cds("query", length), [anchor], self.distances({"anchor": 10}))
        assert bool(result) is valid

    def test_invalid_has_no_anchor(self):
        anchor = self.make_cds("anchor")
        result = self.make_constraints().is_valid_candidate(
            self.make_cds("query", 50), [anchor], self.distances({"anchor": 10}))
        assert not result
        assert result.anchor_info is None

    def test_no_anchor_domains(self):
        constraints = self.make_constraints(anchor_domains=frozenset())
        anchor = self.make_cds("anchor")
        for anchors in [[], [anchor]]:
            result = constraints.is_valid_candidate(
                self.make_cds("query"), anchors, self.distances({"anchor": 10_000}))
            assert result
            assert result.anchor_info is None

    def test_anchors_required(self):
        result = self.make_constraints().is_valid_candidate(
            self.make_cds("query"), [], self.distances({}))
        assert not result

    def test_closest_anchor(self):
        anchors = [self.make_cds(name) for name in ["far", "close", "middle"]]
        result = self.make_constraints().is_valid_candidate(
            self.make_cds("query"), anchors, self.distances({"far": 90, "close": 5, "middle": 50}))
        assert result
        assert result.anchor_info.feature is anchors[1]

    @pytest.mark.parametrize("distance, valid", [(0, True), (100, True), (101, False)])
    def test_max_distance(self, distance, valid):
        anchor = self.make_cds("anchor")
        result = self.make_constraints().is_valid_candidate(
            self.make_cds("query"), [anchor], self.distances({"anchor": distance}))
        assert bool(result) is valid

    def test_only_closest_anchor_matters(self):
        anchors = [self.make_cds("close"), self.make_cds("far")]
        constraints = self.make_constraints()
        result = constraints.is_valid_candidate(
            self.make_cds("query"), anchors, self.distances({"close": 100, "far": 5000}))
        assert result.anchor_info.feature is anchors[0]

        result = constraints.is_valid_candidate(
            self.make_cds("query"), anchors, self.distances({"close": 101, "far": 5000}))
        assert not result


class TestFindClosestAnchor:
    def test_empty(self):
        with pytest.raises(ValueError):
            base.find_closest_anchor(DummyCDS(), [], lambda a, b: 0)

    def test_closest(self):
        query = DummyCDS(locus_tag="query")
        anchors = [DummyCDS(locus_tag=name) for name in ["a", "b", "c"]]
        table = {"a": 30, "b": 10, "c": 20}
        info = base.find_closest_anchor(
            query, anchors, lambda cds, other: table[other.get_name()])
        assert info.feature is anchors[1]
        assert info.distance == 10


class TestValidateRequirements:
    def test_no_requirements(self):
        assert make_type(requirements=()).validate()

    def test_only_generic(self):
        generic = make_regex("generic-re", generic=True)
        assert make_type(requirements=(generic,)).validate()

    def test_generic_with_specific(self):
        generic = make_regex("generic-re", generic=True)
        assert make_type(requirements=(generic, make_regex())).validate() == []

    def test_duplicate_id_different_requirement(self):
        reqs = (make_regex("dup", "AAA"), make_regex("dup", "CCC"))
        assert make_type(requirements=reqs).validate()

    def test_same_requirement_twice(self):
        req = make_regex()
        assert make_type(requirements=(req, req)).validate() == []

    def test_equal_requirements_same_id(self):
        # same id with identical evidence is fine, even if built separately
        assert make_regex() is not make_regex()
        assert make_type(requirements=(make_regex(), make_regex())).validate() == []

    @pytest.mark.parametrize("req_id", ["", "Upper", "under_score", "1st"])
    def test_invalid_requirement_id(self, req_id):
        assert make_type(requirements=(make_regex(req_id),)).validate()

    def test_invalid_regex(self):
        assert make_type(requirements=(make_regex(pattern="(unclosed"),)).validate()

    @pytest.mark.parametrize("pattern", [
        "^", "$", "(?=C)", "(?<=C)", r"\b",  # never consume anything
        "C*$", "C?", "A|", "(?:AC)*",  # can consume nothing
    ])
    def test_zero_length_regex(self, pattern):
        errors = make_regex(pattern=pattern).validate()
        assert len(errors) == 1
        assert "empty" in errors[0]
        assert make_type(requirements=(make_regex(pattern=pattern),)).validate()

    @pytest.mark.parametrize("pattern", ["^M", "C$", "(?<=A)C", "C(?=A)", "C+", "A|CC", "[ST]..C"])
    def test_anchored_regex_with_width(self, pattern):
        assert make_regex(pattern=pattern).validate() == []

    @pytest.mark.parametrize(("score", "valid"), [(-1., True), (0., False)])
    def test_regex_score(self, score, valid):
        # scoring requirements must actually contribute to the score
        assert (make_type(requirements=(make_regex(score=score),)).validate() == []) is valid

    @pytest.mark.parametrize(("score", "valid"), [(-1., True), (0., False)])
    def test_dynamic_score(self, score, valid):
        req = base.DynamicRequirement("fake-dynamic", lambda _: (0, 1), score=score)
        assert (make_type(requirements=(req,)).validate() == []) is valid

    def test_dynamic_valid(self):
        req = base.DynamicRequirement("fake-dynamic", lambda _: (0, 1), score=2.)
        assert make_type(requirements=(req,)).validate() == []

    def test_dynamic_invalid_id(self):
        req = base.DynamicRequirement("INVALID", lambda _: (0, 1), score=2.)
        assert make_type(requirements=(req,)).validate()

    def test_profile_valid(self, hmmer3_profile):
        req = base.ProfileRequirement("fake-profile", hmmer3_profile, threshold=10., score=5.)
        assert make_type(requirements=(req,)).validate() == []

    def test_profile_invalid(self, hmmer3_profile):
        hmmer3_profile.write_text("INVALID/f [3.1b2 | February 2015]\nNAME  fake\n")
        req = base.ProfileRequirement("fake-profile", hmmer3_profile, threshold=10.)
        assert make_type(requirements=(req,)).validate()

    @pytest.mark.parametrize(("score", "valid"), [(-1., True), (0., False), (1., True)])
    def test_profile_score(self, hmmer3_profile, score, valid):
        req = base.ProfileRequirement("fake-profile", hmmer3_profile, threshold=10., score=score)
        assert (make_type(requirements=(req,)).validate() == []) is valid

    def test_profile_missing(self, tmp_path):
        req = base.ProfileRequirement("fake-profile", tmp_path / "missing.hmm", threshold=10.)
        assert make_type(requirements=(req,)).validate()

    def test_hmmer3_negative_threshold(self, hmmer3_profile):
        req = base.ProfileRequirement("fake-profile", hmmer3_profile, threshold=-1.)
        assert make_type(requirements=(req,)).validate()


class TestProfilePrepareData:
    @pytest.mark.parametrize("logging_only", [True, False])
    def test_hmmer2_needs_no_pressing(self, tmp_path, logging_only):
        path = tmp_path / "fake2.hmm"
        path.write_text("HMMER2.0  [2.3.2]\nNAME  fake\n")
        req = base.ProfileRequirement("fake-profile", path, threshold=10.)
        assert req.prepare_data(logging_only=logging_only) == []

    def test_missing_logged(self, tmp_path):
        req = base.ProfileRequirement("fake-profile", tmp_path / "missing.hmm", threshold=10.)
        assert req.prepare_data(logging_only=True)

    def test_missing_raises(self, tmp_path):
        req = base.ProfileRequirement("fake-profile", tmp_path / "missing.hmm", threshold=10.)
        with pytest.raises(OSError):
            req.prepare_data()

    def test_unknown_format_logged(self, hmmer3_profile):
        hmmer3_profile.write_text("INVALID/f [3.1b2 | February 2015]\nNAME  fake\n")
        req = base.ProfileRequirement("fake-profile", hmmer3_profile, threshold=10.)
        assert req.prepare_data(logging_only=True)

    def test_unknown_format_raises(self, hmmer3_profile):
        hmmer3_profile.write_text("INVALID/f [3.1b2 | February 2015]\nNAME  fake\n")
        req = base.ProfileRequirement("fake-profile", hmmer3_profile, threshold=10.)
        with pytest.raises(ValueError):
            req.prepare_data()


class TestValidateLeaderTail:
    def test_valid(self):
        leader = base.CleavageRule(make_regex("leader-re", "GG"), min_remaining=5)
        tail = base.CleavageRule(make_regex("tail-re", "PP"), max_remaining=10)
        core = base.LeaderTail(leader=(leader,), tail=(tail,))
        assert make_type(core=core).validate() == []

    def test_fallback_only(self):
        core = base.LeaderTail(fallback=base.LengthFallback(0.5))
        assert make_type(core=core).validate() == []

    def test_neither_leader_nor_fallback(self):
        tail = base.CleavageRule(make_regex("tail-re", "PP"))
        assert make_type(core=base.LeaderTail(tail=(tail,))).validate()

    @pytest.mark.parametrize("kwargs", [
        {"min_remaining": -1},
        {"min_remaining": 5, "max_remaining": 4},
    ])
    def test_invalid_leader_rule(self, kwargs):
        rule = base.CleavageRule(make_regex("leader-re", "GG"), **kwargs)
        assert make_type(core=base.LeaderTail(leader=(rule,))).validate()

    def test_invalid_tail_rule(self):
        tail = base.CleavageRule(make_regex("tail-re", "PP"), min_remaining=-1)
        core = base.LeaderTail(tail=(tail,), fallback=base.LengthFallback(0.5))
        assert make_type(core=core).validate()

    @pytest.mark.parametrize("fraction", [-0.1, 1.1])
    def test_invalid_fallback(self, fraction):
        core = base.LeaderTail(fallback=base.LengthFallback(fraction))
        assert make_type(core=core).validate()

    def test_snap(self):
        snap = base.SnapToMotif(make_regex("snap-re", "C"), min_remaining=5, max_remaining=10)
        core = base.LeaderTail(fallback=base.LengthFallback(0.5), snap=snap)
        assert make_type(core=core).validate() == []

        bad_snap = replace(snap, min_remaining=11)
        assert make_type(core=replace(core, snap=bad_snap)).validate()

    def test_invalid_positional_requirement(self):
        rule = base.CleavageRule(make_regex("leader-re", "(unclosed"))
        assert make_type(core=base.LeaderTail(leader=(rule,))).validate()

    def test_zero_length_leader_requirement(self):
        rule = base.CleavageRule(make_regex("leader-re", "(?=GG)"))
        assert make_type(core=base.LeaderTail(leader=(rule,))).validate()

    def test_invalid_snap_requirement(self):
        snap = base.SnapToMotif(make_regex("snap-re", "(unclosed"), min_remaining=5,
                                max_remaining=10)
        core = base.LeaderTail(fallback=base.LengthFallback(0.5), snap=snap)
        assert make_type(core=core).validate()

    def test_rule_reuses_scoring_requirement(self):
        scoring = make_regex()
        core = base.LeaderTail(leader=(base.CleavageRule(scoring),))
        assert make_type(requirements=(scoring,), core=core).validate() == []

    def test_rule_id_clashes_with_scoring(self):
        clash = make_regex(pattern="OTHER", score=0.)
        core = base.LeaderTail(leader=(base.CleavageRule(clash),))
        assert make_type(core=core).validate()

    def test_rule_ids_clash_with_each_other(self):
        leader = base.CleavageRule(make_regex("pos-re", "GG", score=0.))
        tail = base.CleavageRule(make_regex("pos-re", "PP", score=0.))
        assert make_type(core=base.LeaderTail(leader=(leader,), tail=(tail,))).validate()

    def test_snap_id_clashes_with_scoring(self):
        snap = base.SnapToMotif(make_regex(pattern="C", score=0.), min_remaining=5,
                                max_remaining=10)
        core = base.LeaderTail(fallback=base.LengthFallback(0.5), snap=snap)
        assert make_type(core=core).validate()

    def test_positional_zero_score_ok(self):
        rule = base.CleavageRule(make_regex("leader-re", "GG", score=0.))
        assert make_type(core=base.LeaderTail(leader=(rule,))).validate() == []

    def test_positional_profile_zero_score_ok(self, hmmer3_profile):
        # profiles used only for positioning don't need a score
        profile = base.ProfileRequirement("leader-hmm", hmmer3_profile, threshold=10.)
        rule = base.CleavageRule(profile, base.CleavageAnchor.END)
        assert make_type(core=base.LeaderTail(leader=(rule,))).validate() == []

    def test_snap_zero_score_ok(self):
        snap = base.SnapToMotif(make_regex("snap-re", "C", score=0.), min_remaining=5,
                                max_remaining=10)
        core = base.LeaderTail(fallback=base.LengthFallback(0.5), snap=snap)
        assert make_type(core=core).validate() == []

    def test_equal_rule_requirements_same_id(self):
        leader = base.CleavageRule(make_regex("pos-re", "GG", score=0.))
        tail = base.CleavageRule(make_regex("pos-re", "GG", score=0.))
        core = base.LeaderTail(leader=(leader,), tail=(tail,))
        assert make_type(core=core).validate() == []

    def test_equal_snap_and_rule_same_id(self):
        leader = base.CleavageRule(make_regex("pos-re", "C", score=0.))
        snap = base.SnapToMotif(make_regex("pos-re", "C", score=0.), min_remaining=5,
                                max_remaining=10)
        core = base.LeaderTail(leader=(leader,), snap=snap)
        assert make_type(core=core).validate() == []


class TestValidateMultiCore:
    @staticmethod
    def make_core(**overrides) -> base.MultiCore:
        core = base.MultiCore(
            start=make_regex("start-re", "^G", score=0.),
            end=make_regex("end-re", "AYD", score=0.),
            min_length=5,
            max_length=10,
        )
        return replace(core, **overrides)

    def test_valid(self):
        assert make_type(core=self.make_core()).validate() == []

    def test_single_length(self):
        assert make_type(core=self.make_core(min_length=5, max_length=5)).validate() == []

    @pytest.mark.parametrize("min_length, max_length", [(0, 10), (10, 5)])
    def test_invalid_lengths(self, min_length, max_length):
        core = self.make_core(min_length=min_length, max_length=max_length)
        assert make_type(core=core).validate()

    def test_reuses_scoring_requirement(self):
        scoring = make_regex()
        core = self.make_core(start=scoring)
        assert make_type(requirements=(scoring,), core=core).validate() == []

    def test_id_clashes_with_scoring_requirement(self):
        core = self.make_core(end=make_regex(pattern="OTHER", score=0.))
        assert make_type(core=core).validate()

    def test_start_and_end_ids_clash(self):
        core = self.make_core(end=make_regex("start-re", "OTHER", score=0.))
        assert make_type(core=core).validate()

    def test_equal_start_and_end_same_id(self):
        core = self.make_core(start=make_regex("motif-re", "G", score=0.),
                              end=make_regex("motif-re", "G", score=0.))
        assert make_type(core=core).validate() == []

    def test_invalid_positional_requirement(self):
        core = self.make_core(start=make_regex("start-re", "(unclosed", score=0.))
        assert make_type(core=core).validate()

    @pytest.mark.parametrize("field", ["start", "end"])
    def test_zero_length_motif(self, field):
        # a zero-length start would end its own core, and a zero-length end could make an empty tail
        core = self.make_core(**{field: make_regex(f"{field}-re", "$", score=0.)})
        assert make_type(core=core).validate()


class TestValidateContextAndDisplay:
    def test_context_valid(self):
        assert make_type(context=base.ContextScoring()).validate() == []

    def test_context_needs_anchor(self):
        candidates = replace(make_type().constraints, anchor_domains=frozenset())
        assert make_type(constraints=candidates).validate() == []
        assert make_type(constraints=candidates, context=base.ContextScoring()).validate()

    @pytest.mark.parametrize("kwargs", [
        {"adjacent_distance": -1},
        {"near_distance": 100, "adjacent_distance": 200},
        {"far_distance": 400, "near_distance": 500},
        {"far_distance": -1},
        {"near_distance": -1},
    ])
    def test_invalid_context(self, kwargs):
        assert make_type(context=base.ContextScoring(**kwargs)).validate()

    def test_display_valid(self):
        assert make_type(display=make_display()).validate() == []

    def test_display_default(self):
        assert make_type(display=base.DisplayModifier()).validate() == []

    def test_display_invalid_colour(self):
        display = make_display(coloured_residues=(base.ColouredResidue("C", "blue", "Cysteine"),))
        assert make_type(display=display).validate()

    def test_display_invalid_substitution(self):
        view = base.AlternativeView("Core with dehydrations", (base.Substitution("S", "", "Dha"),))
        assert make_type(display=make_display(alternative_views=(view,))).validate()


def make_display(**kwargs) -> base.DisplayModifier:
    defaults = {
        "coloured_residues": (
            base.ColouredResidue("C", "#4169e1", "Cysteine"),
            base.ColouredResidue("S", "#3cb371", "Serine"),
        ),
        "alternative_views": (
            base.AlternativeView("Core with dehydrations", (
                base.Substitution("S", "Dha", "Didehydroalanine"),
                base.Substitution("T", "Dhb", "Didehydrobutyrine"),
            )),
        ),
    }
    defaults.update(kwargs)
    return base.DisplayModifier(**defaults)


class TestColouredResidue:
    def test_valid(self):
        assert base.ColouredResidue("C", "#4169e1", "Cysteine").validate() == []

    def test_colour_case_insensitive(self):
        assert base.ColouredResidue("C", "#4169E1", "Cysteine").validate() == []

    @pytest.mark.parametrize("colour", [
        "4169e1",  # missing hash
        "#4169e",  # too short
        "#4169e1f",  # too long
        "#zzzzzz",  # not hex
        "#;}<x>",  # would break out of the generated CSS
        "royalblue",  # named colours aren't supported
        "",
    ])
    def test_invalid_colour(self, colour):
        assert base.ColouredResidue("C", colour, "Cysteine").validate()

    @pytest.mark.parametrize("residue", ["", "CC", "X", "c", "1"])
    def test_invalid_residue(self, residue):
        assert len(base.ColouredResidue(residue, "#4169e1", "Cysteine").validate()) == 1

    def test_empty_label(self):
        assert base.ColouredResidue("C", "#4169e1", "").validate()


class TestSubstitution:
    def test_valid(self):
        assert base.Substitution("S", "Dha", "Didehydroalanine").validate() == []

    @pytest.mark.parametrize("residue", ["", "ST", "X", "s"])
    def test_invalid_residue(self, residue):
        assert len(base.Substitution(residue, "Dha", "Didehydroalanine").validate()) == 1

    def test_empty_display(self):
        assert base.Substitution("S", "", "Didehydroalanine").validate()

    def test_empty_label(self):
        assert base.Substitution("S", "Dha", "").validate()


class TestAlternativeView:
    def test_valid(self):
        view = base.AlternativeView("Core with dehydrations", (
            base.Substitution("S", "Dha", "Didehydroalanine"),
            base.Substitution("T", "Dhb", "Didehydrobutyrine"),
        ))
        assert view.validate() == []

    def test_empty_label(self):
        view = base.AlternativeView("", (base.Substitution("S", "Dha", "Didehydroalanine"),))
        assert view.validate()

    def test_duplicate_residue(self):
        view = base.AlternativeView("Core with dehydrations", (
            base.Substitution("S", "Dha", "Didehydroalanine"),
            base.Substitution("S", "Ser", "Serine"),
        ))
        assert view.validate()

    def test_invalid_substitution(self):
        view = base.AlternativeView("Core with dehydrations", (base.Substitution("X", "Dha", "Dha"),))
        assert view.validate()


class TestDisplayModifier:
    def test_valid(self):
        assert make_display().validate() == []

    def test_duplicate_coloured_residue(self):
        display = make_display(coloured_residues=(
            base.ColouredResidue("C", "#4169e1", "Cysteine"),
            base.ColouredResidue("C", "#ff0000", "Cysteine again"),
        ))
        assert display.validate()

    def test_same_residue_in_different_views(self):
        # each view is displayed separately, so substituting the same residue is fine
        views = tuple(base.AlternativeView(label, (base.Substitution("S", display, label),))
                      for label, display in [("Dehydrated", "Dha"), ("Methylated", "MeS")])
        assert make_display(alternative_views=views).validate() == []

    def test_coloured_and_substituted(self):
        # a residue can be both coloured and substituted
        display = make_display(
            coloured_residues=(base.ColouredResidue("S", "#3cb371", "Serine"),),
            alternative_views=(base.AlternativeView("Dehydrated", (
                base.Substitution("S", "Dha", "Didehydroalanine"),)),),
        )
        assert display.validate() == []

    def test_invalid_children_reported(self):
        display = make_display(
            coloured_residues=(base.ColouredResidue("C", "blue", "Cysteine"),),
            alternative_views=(base.AlternativeView("", ()),),
        )
        errors = display.validate()
        assert any("coloured residue C" in error for error in errors)
        assert any("alternative view" in error for error in errors)


class TestGetAllRequirements:
    @staticmethod
    def check(ripp_type: base.RiPPType, expected: set) -> None:
        found = ripp_type.get_all_requirements()
        assert set(found) == expected
        assert len(found) == len(expected), "requirements should not be duplicated"

    def test_no_core(self):
        reqs = (make_regex("a"), make_regex("b"))
        self.check(make_type(requirements=reqs), set(reqs))

    def test_leader_tail(self):
        scoring = make_regex()
        leader = make_regex("leader-re", "GG", score=0.)
        tail = make_regex("tail-re", "PP", score=0.)
        core = base.LeaderTail(leader=(base.CleavageRule(leader),),
                               tail=(base.CleavageRule(tail),))
        self.check(make_type(requirements=(scoring,), core=core), {scoring, leader, tail})

    def test_shared_requirement(self):
        scoring = make_regex()
        core = base.LeaderTail(leader=(base.CleavageRule(scoring),),
                               tail=(base.CleavageRule(scoring, base.CleavageAnchor.START),))
        self.check(make_type(requirements=(scoring,), core=core), {scoring})

    def test_equal_requirements_listed_once(self):
        core = base.LeaderTail(leader=(base.CleavageRule(make_regex()),))
        self.check(make_type(requirements=(make_regex(),), core=core), {make_regex()})

    def test_snap(self):
        snap_req = make_regex("snap-re", "C", score=0.)
        snap = base.SnapToMotif(snap_req, min_remaining=5, max_remaining=10)
        core = base.LeaderTail(fallback=base.LengthFallback(0.5), snap=snap)
        self.check(make_type(core=core), {make_regex(), snap_req})

    def test_snap_invalid(self):
        snap_req = make_regex("snap-re", "C", score=0.)
        snap = base.SnapToMotif(snap_req, min_remaining=15, max_remaining=10)
        assert snap.validate()
        snap = base.SnapToMotif(snap_req, min_remaining=-1, max_remaining=10)
        assert snap.validate()
        snap = base.SnapToMotif(snap_req, min_remaining=15, max_remaining=-2)
        assert snap.validate()

    def test_snap_must_leave_a_core(self):
        # snapping to a hit at the very end of the precursor would leave an empty core
        snap_req = make_regex("snap-re", "C", score=0.)
        assert base.SnapToMotif(snap_req, min_remaining=0, max_remaining=10).validate()
        assert not base.SnapToMotif(snap_req, min_remaining=1, max_remaining=10).validate()

    def test_multi_core(self):
        scoring = make_regex()
        start = make_regex("start-re", "^G", score=0.)
        end = make_regex("end-re", "AYD", score=0.)
        core = base.MultiCore(start=start, end=end, min_length=5, max_length=10)
        self.check(make_type(requirements=(scoring,), core=core), {scoring, start, end})

    def test_does_not_modify_type(self):
        ripp_type = make_type(core=base.LeaderTail(
            leader=(base.CleavageRule(make_regex("leader-re", "GG", score=0.)),)))
        ripp_type.get_all_requirements().clear()
        assert len(ripp_type.get_all_requirements()) == 2


class TestCleavageRuleAllowsCleavage:
    @staticmethod
    def make_rule(**kwargs) -> base.CleavageRule:
        return base.CleavageRule(make_regex("leader-re", "GG", score=0.), **kwargs)

    @pytest.mark.parametrize("site", [1, 10, 19])
    def test_unconstrained(self, site):
        assert self.make_rule().allows_cleavage(site, 20)

    @pytest.mark.parametrize("site,allowed", [
        (14, True),  # 6 remaining
        (15, True),  # 5 remaining, exactly the minimum
        (16, False),  # 4 remaining
    ])
    def test_min_remaining(self, site, allowed):
        assert self.make_rule(min_remaining=5).allows_cleavage(site, 20) is allowed

    @pytest.mark.parametrize("site,allowed", [
        (9, False),  # 11 remaining
        (10, True),  # 10 remaining, exactly the maximum
        (11, True),  # 9 remaining
    ])
    def test_max_remaining(self, site, allowed):
        assert self.make_rule(max_remaining=10).allows_cleavage(site, 20) is allowed

    @pytest.mark.parametrize("site,allowed", [
        (9, False),
        (10, True),
        (12, True),
        (15, True),
        (16, False),
    ])
    def test_window(self, site, allowed):
        rule = self.make_rule(min_remaining=5, max_remaining=10)
        assert rule.allows_cleavage(site, 20) is allowed

    def test_exact_remaining(self):
        rule = self.make_rule(min_remaining=5, max_remaining=5)
        assert [site for site in range(1, 20) if rule.allows_cleavage(site, 20)] == [15]

    def test_relative_to_length(self):
        rule = self.make_rule(min_remaining=5, max_remaining=10)
        assert rule.allows_cleavage(10, 20)
        assert not rule.allows_cleavage(10, 30)
        assert rule.allows_cleavage(20, 30)

    def test_independent_of_anchor_and_offset(self):
        plain = self.make_rule(min_remaining=5, max_remaining=10)
        shifted = replace(plain, anchor=base.CleavageAnchor.START, offset=3)
        for site in range(1, 20):
            assert plain.allows_cleavage(site, 20) == shifted.allows_cleavage(site, 20)


class TestLengthFallbackGetSiteIdx:
    @pytest.mark.parametrize("length,expected", [
        (20, 10),
        (21, 10),  # partial residues are rounded down
        (40, 20),
    ])
    def test_fraction(self, length, expected):
        assert base.LengthFallback(0.5).get_site_idx(length) == expected

    def test_asymmetric_fraction(self):
        assert base.LengthFallback(0.25).get_site_idx(20) == 5

    @pytest.mark.parametrize("offset,expected", [
        (3, 13),
        (-3, 7),
    ])
    def test_offset(self, offset, expected):
        assert base.LengthFallback(0.5, offset=offset).get_site_idx(20) == expected

    @pytest.mark.parametrize("fallback", [
        base.LengthFallback(0.),
        base.LengthFallback(1.),
        base.LengthFallback(0.5, offset=-20),
        base.LengthFallback(0.5, offset=20),
        base.LengthFallback(0.01),
        base.LengthFallback(0.99),
    ])
    @pytest.mark.parametrize("length", [2, 3, 10, 20])
    def test_always_leaves_leader_and_core(self, fallback, length):
        site = fallback.get_site_idx(length)
        assert 1 <= site <= length - 1
