# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

from dataclasses import replace
import itertools
from pathlib import Path
import unittest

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


class TestBasics(unittest.TestCase):
    def test_good_name(self):
        for name in ["test", "test-2", "t"]:
            assert make_type(name=name)

    def test_bad_name(self):
        for name in ["", "Test", "2test", "-test", "test_type", "test type"]:
            with self.subTest(name=name):
                with self.assertRaisesRegex(ValueError, "name must be lowercase *."):
                    make_type(name=name)

    def test_empty_description(self):
        with self.assertRaisesRegex(ValueError, "description must be non-empty"):
            make_type(description="")

    def test_threshold(self):
        assert make_type(threshold=0.1)
        with self.assertRaisesRegex(ValueError, "threshold must be > 0"):
            make_type(threshold=-0.1)
        with self.assertRaisesRegex(ValueError, "threshold must be > 0"):
            make_type(threshold=0.)

    def test_empty_products(self):
        with self.assertRaisesRegex(ValueError, "at least one product"):
            make_type(products=frozenset())


class TestCandidates(unittest.TestCase):
    @staticmethod
    def make_candidates(**overrides) -> base.CandidateConstraints:
        candidates = base.CandidateConstraints(min_length=5, max_length=20)
        return replace(candidates, **overrides)

    def test_valid(self):
        assert self.make_candidates()

    def test_boundaries_valid(self):
        for kwargs in [
            {"min_length": 1},
            {"min_length": 5, "max_length": 5},
            {"max_distance_to_anchor": 0},
        ]:
            with self.subTest(kwargs=kwargs):
                assert self.make_candidates(**kwargs)

    def test_min_length_too_small(self):
        self.make_candidates(min_length=1)
        with self.assertRaisesRegex(ValueError, "min_length must be >= 1"):
            self.make_candidates(min_length=0)

    def test_max_length_below_min_length(self):
        for max_length in [4, 0, -1]:
            with self.subTest(max_length=max_length):
                with self.assertRaisesRegex(ValueError, "max_length.* must be >=.*"):
                    self.make_candidates(max_length=max_length)

    def test_negative_distance_to_anchor(self):
        with self.assertRaisesRegex(ValueError, "must be >= 0"):
            self.make_candidates(max_distance_to_anchor=-1)


class TestIsValidCandidate(unittest.TestCase):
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

    def test_length(self):
        for length, valid in [(4, False), (5, True), (20, True), (21, False)]:
            with self.subTest(length=length, valid=valid):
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

    def test_max_distance(self):
        for distance, valid in [(0, True), (100, True), (101, False)]:
            with self.subTest(distance=distance, valid=valid):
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


class TestFindClosestAnchor(unittest.TestCase):
    def test_empty(self):
        with self.assertRaises(ValueError):
            base.find_closest_anchor(DummyCDS(), [], lambda a, b: 0)

    def test_closest(self):
        query = DummyCDS(locus_tag="query")
        anchors = [DummyCDS(locus_tag=name) for name in ["a", "b", "c"]]
        table = {"a": 30, "b": 10, "c": 20}
        info = base.find_closest_anchor(
            query, anchors, lambda cds, other: table[other.get_name()])
        assert info.feature is anchors[1]
        assert info.distance == 10


class TestScoringRequirements(unittest.TestCase):
    def test_no_requirements(self):
        with self.assertRaisesRegex(ValueError, "at least one requirement"):
            base.Scoring(requirements=tuple(), threshold=1.)

    def test_only_generic(self):
        generic = make_regex("generic-re", generic=True)
        with self.assertRaisesRegex(ValueError, "at least one specific"):
            base.Scoring((generic,), threshold=1.)

    def test_generic_with_specific(self):
        generic = make_regex("generic-re", generic=True)
        assert base.Scoring((generic, make_regex()), threshold=1.)

    def test_duplicate_id_different_requirement(self):
        reqs = (make_regex("dup", "AAA"), make_regex("dup", "CCC"))
        with self.assertRaisesRegex(ValueError, "requirement .* is not unique"):
            make_type(requirements=reqs)

    def test_equal_requirements_same_id(self):
        # same id with identical evidence is fine, even if built separately
        first = make_regex()
        second = make_regex()
        assert first is not second and first.id == second.id
        with self.assertRaisesRegex(ValueError, "is not unique"):
            base.Scoring((first, second), threshold=1.)

    def test_anchored_regex_with_width(self):
        for pattern in ["^M", "C$", "(?<=A)C", "C(?=A)", "C+", "A|CC", "[ST]..C"]:
            with self.subTest(pattern=pattern):
                assert make_regex(pattern=pattern)

    def test_non_zero_scores(self):
        assert base.Scoring((make_regex(score=-1.),), threshold=1.)
        with self.assertRaisesRegex(ValueError, "must have a non-zero score"):
            base.Scoring((make_regex(score=0.),), threshold=1.)

    def test_dynamic_valid(self):
        req = base.DynamicRequirement("fake-dynamic", lambda _: (0, 1), score=2.)
        assert make_type(requirements=(req,))

    def test_dynamic_invalid_id(self):
        with self.assertRaisesRegex(ValueError, "id must be lowercase .*"):
            base.DynamicRequirement("INVALID", lambda _: (0, 1), score=2.)


class TestLeaderTail(unittest.TestCase):
    def test_valid(self):
        leader = base.CleavageRule(make_regex("leader-re", "GG"), min_remaining=5)
        tail = base.CleavageRule(make_regex("tail-re", "PP"), max_remaining=10)
        core = base.LeaderTail(leader=(leader,), tail=(tail,))
        assert make_type(core=core)

    def test_fallback_only(self):
        core = base.LeaderTail(fallback=base.LengthFallback(0.5))
        assert make_type(core=core)

    def test_neither_leader_nor_fallback(self):
        tail = base.CleavageRule(make_regex("tail-re", "PP"))
        with self.assertRaisesRegex(ValueError, "At least one leader rule or a fallback"):
            make_type(core=base.LeaderTail(tail=(tail,)))

    def test_invalid_fallback(self):
        for fraction in [-0.1, 1.1]:
            with self.subTest(fraction=fraction):
                with self.assertRaisesRegex(ValueError, "fraction must be between"):
                    base.LengthFallback(fraction)

    def test_snap(self):
        snap = base.SnapToMotif(make_regex("snap-re", "C"), min_remaining=5, max_remaining=10)
        core = base.LeaderTail(fallback=base.LengthFallback(0.5), snap=snap)
        assert make_type(core=core)

    def test_rule_reuses_scoring_requirement(self):
        scoring = make_regex()
        core = base.LeaderTail(leader=(base.CleavageRule(scoring),))
        assert make_type(requirements=(scoring,), core=core)

    def test_rule_id_clashes_with_scoring(self):
        clash = make_regex(pattern="OTHER", score=0.)
        core = base.LeaderTail(leader=(base.CleavageRule(clash),))
        with self.assertRaisesRegex(ValueError, "not unique"):
            assert make_type(core=core)

    def test_rule_ids_clash_with_each_other(self):
        leader = base.CleavageRule(make_regex("pos-re", "GG", score=0.))
        tail = base.CleavageRule(make_regex("pos-re", "PP", score=0.))
        with self.assertRaisesRegex(ValueError, "not unique"):
            make_type(core=base.LeaderTail(leader=(leader,), tail=(tail,)))

    def test_snap_id_clashes_with_scoring(self):
        snap = base.SnapToMotif(make_regex(pattern="C", score=0.), min_remaining=5,
                                max_remaining=10)
        core = base.LeaderTail(fallback=base.LengthFallback(0.5), snap=snap)
        with self.assertRaisesRegex(ValueError, "not unique"):
            make_type(core=core)

    def test_equal_rule_requirements_same_id(self):
        leader = base.CleavageRule(make_regex("pos-re", "GG", score=0.))
        tail = base.CleavageRule(make_regex("pos-re", "GG", score=0.))
        core = base.LeaderTail(leader=(leader,), tail=(tail,))
        assert make_type(core=core)

    def test_equal_snap_and_rule_same_id(self):
        leader = base.CleavageRule(make_regex("pos-re", "C", score=0.))
        snap = base.SnapToMotif(make_regex("pos-re", "C", score=0.), min_remaining=5,
                                max_remaining=10)
        core = base.LeaderTail(leader=(leader,), snap=snap)
        assert make_type(core=core)

    def test_zero_length_regex(self):
        for pattern in [
            "^", "$", ".*",
        ]:
            leader = base.CleavageRule(make_regex("pos-re", pattern, score=0.))
            with self.subTest(pattern=pattern):
                with self.assertRaisesRegex(ValueError, "can match an empty sequence"):
                    base.LeaderTail(leader=(leader,))

            with self.subTest(pattern=pattern):
                leader = base.CleavageRule(make_regex("pos-re", "C", score=0.))
                with self.assertRaisesRegex(ValueError, "can match an empty sequence"):
                    base.LeaderTail(leader=(leader,),
                                    tail_blocker=make_regex(pattern=pattern))


class TestValidateMultiCore(unittest.TestCase):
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
        assert make_type(core=self.make_core())

    def test_single_length(self):
        assert make_type(core=self.make_core(min_length=5, max_length=5))

    def test_invalid_lengths(self):
        with self.assertRaisesRegex(ValueError, "min_length must be >= 1"):
            self.make_core(min_length=0, max_length=10)
        with self.assertRaisesRegex(ValueError, "max_length .* must be >= min_length"):
            self.make_core(min_length=10, max_length=5)

    def test_reuses_scoring_requirement(self):
        scoring = make_regex()
        core = self.make_core(start=scoring)
        assert make_type(requirements=(scoring,), core=core)

    def test_id_clashes_with_scoring_requirement(self):
        core = self.make_core(end=make_regex(pattern="OTHER", score=0.))
        with self.assertRaisesRegex(ValueError, "not unique"):
            make_type(core=core)

    def test_start_and_end_ids_clash(self):
        core = self.make_core(end=make_regex("start-re", "OTHER", score=0.))
        with self.assertRaisesRegex(ValueError, "not unique"):
            make_type(core=core)

    def test_equal_start_and_end_same_id(self):
        core = self.make_core(start=make_regex("motif-re", "G", score=0.),
                              end=make_regex("motif-re", "G", score=0.))
        assert make_type(core=core)


class TestValidateContextAndDisplay(unittest.TestCase):
    def test_context_valid(self):
        assert make_type(context=base.ContextScoring())

    def test_context_needs_anchor(self):
        candidates = replace(make_type().constraints, anchor_domains=frozenset())
        assert make_type(constraints=candidates)
        with self.assertRaisesRegex(ValueError, "requires at least one anchor"):
            make_type(constraints=candidates, context=base.ContextScoring())

    def test_invalid_context(self):
        for keyword in ["adjacent_distance", "near_distance", "far_distance"]:
            with self.subTest(keyword=keyword):
                with self.assertRaisesRegex(ValueError, f"{keyword} must be >= 0"):
                    base.ContextScoring(**{keyword: -1})
        with self.subTest(keyword=keyword):
            with self.assertRaisesRegex(ValueError, "near_distance .* must be >= adjacent_distance"):
                base.ContextScoring(near_distance=100, adjacent_distance=200)
        with self.subTest(keyword=keyword):
            with self.assertRaisesRegex(ValueError, "far_distance .* must be >= near_distance"):
                base.ContextScoring(far_distance=100, near_distance=200)

    def test_display_default(self):
        assert make_type(display=base.DisplayModifier())


class TestColouredResidue(unittest.TestCase):
    def test_valid(self):
        colour = "#4169e1"
        assert base.ColouredResidue("C", colour.lower(), "Cysteine")
        assert base.ColouredResidue("C", colour.upper(), "Cysteine")

    def test_invalid_colour(self):
        for colour in [
            "4169e1",  # missing hash
            "#4169e",  # too short
            "#4169e1f",  # too long
            "#zzzzzz",  # not hex
            "#;}<x>",  # would break out of the generated CSS
            "royalblue",  # named colours aren't supported
            "",
        ]:
            with self.subTest(colour=colour):
                with self.assertRaisesRegex(ValueError, "colour"):
                    base.ColouredResidue("C", colour, "Cysteine")

    def test_invalid_residue(self):
        for residue in ["", "CC"]:
            with self.subTest(residue=residue):
                with self.assertRaisesRegex(ValueError, "residue must be a single character"):
                    base.ColouredResidue(residue, "#4169e1", "Cysteine")
        for residue in ["X", "c", "1"]:
            with self.subTest(residue=residue):
                with self.assertRaisesRegex(ValueError, "residue must be one of"):
                    base.ColouredResidue(residue, "#4169e1", "Cysteine")

    def test_empty_label(self):
        with self.assertRaisesRegex(ValueError, "label must be non-empty"):
            base.ColouredResidue("C", "#4169e1", "")


class TestSubstitution(unittest.TestCase):
    def test_valid(self):
        assert base.Substitution("S", "Dha", "Didehydroalanine")

    def test_invalid_residue(self):
        for residue in ["", "ST"]:
            with self.subTest(residue=residue):
                with self.assertRaisesRegex(ValueError, "residue must be a single character"):
                    base.Substitution(residue, "Dha", "Didehydroalanine")
        for residue in ["X", "s"]:
            with self.subTest(residue=residue):
                with self.assertRaisesRegex(ValueError, "residue must be one of"):
                    base.Substitution(residue, "Dha", "Didehydroalanine")

    def test_empty_display(self):
        with self.assertRaisesRegex(ValueError, "display must be non-empty"):
            base.Substitution("S", "", "Didehydroalanine")

    def test_empty_label(self):
        with self.assertRaisesRegex(ValueError, "label must be non-empty"):
            base.Substitution("S", "Dha", "")


class TestAlternativeView(unittest.TestCase):
    def test_valid(self):
        assert base.AlternativeView("Core with dehydrations", (
            base.Substitution("S", "Dha", "Didehydroalanine"),
            base.Substitution("T", "Dhb", "Didehydrobutyrine"),
        ))

    def test_duplicate_residue(self):
        with self.assertRaisesRegex(ValueError, "duplicate substitution"):
            base.AlternativeView("Core with dehydrations", (
                base.Substitution("S", "Dha", "Didehydroalanine"),
                base.Substitution("S", "Ser", "Serine"),
            ))

    def test_invalid(self):
        with self.assertRaisesRegex(ValueError, "label must be non-empty"):
            base.AlternativeView("", tuple())


class TestDisplayModifier(unittest.TestCase):
    def make_display(self, **kwargs) -> base.DisplayModifier:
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

    def test_same_residue_in_different_views(self):
        # each view is displayed separately, so substituting the same residue is fine
        views = tuple(base.AlternativeView(label, (base.Substitution("S", display, label),))
                      for label, display in [("Dehydrated", "Dha"), ("Methylated", "MeS")])
        assert self.make_display(alternative_views=views)

    def test_coloured_and_substituted(self):
        # a residue can be both coloured and substituted
        assert self.make_display(
            coloured_residues=(base.ColouredResidue("S", "#3cb371", "Serine"),),
            alternative_views=(base.AlternativeView("Dehydrated", (
                base.Substitution("S", "Dha", "Didehydroalanine"),)),),
        )

    def test_duplicate_in_section(self):
        with self.assertRaisesRegex(ValueError, "duplicate coloured residue"):
            self.make_display(coloured_residues=(
                base.ColouredResidue("C", "#123456", "name"),
                base.ColouredResidue("C", "#654321", "name"),
            ))


class TestGetAllRequirements(unittest.TestCase):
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
        with self.assertRaisesRegex(ValueError, "min_remaining"):
            base.SnapToMotif(snap_req, min_remaining=15, max_remaining=10)
        with self.assertRaisesRegex(ValueError, "min_remaining"):
            base.SnapToMotif(snap_req, min_remaining=-1, max_remaining=10)
        with self.assertRaisesRegex(ValueError, "max_remaining"):
            base.SnapToMotif(snap_req, min_remaining=15, max_remaining=-2)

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


class TestCleavageRuleAllowsCleavage(unittest.TestCase):
    @staticmethod
    def make_rule(**kwargs) -> base.CleavageRule:
        return base.CleavageRule(make_regex("leader-re", "GG", score=0.), **kwargs)

    def test_unconstrained(self):
        for site in [1, 10, 19]:
            with self.subTest(site=site):
                assert self.make_rule().allows_cleavage(site, 20)

    def test_min_remaining(self):
        for site, allowed in [
            (14, True),  # 6 remaining
            (15, True),  # 5 remaining, exactly the minimum
            (16, False),  # 4 remaining
        ]:
            with self.subTest(site=site, allowed=allowed):
                assert self.make_rule(min_remaining=5).allows_cleavage(site, 20) is allowed

    def test_max_remaining(self):
        for site, allowed in [
            (9, False),  # 11 remaining
            (10, True),  # 10 remaining, exactly the maximum
            (11, True),  # 9 remaining
        ]:
            with self.subTest(site=site, allowed=allowed):
                assert self.make_rule(max_remaining=10).allows_cleavage(site, 20) is allowed

    def test_window(self):
        rule = self.make_rule(min_remaining=5, max_remaining=10)
        for site, allowed in [
            (9, False),
            (10, True),
            (12, True),
            (15, True),
            (16, False),
        ]:
            with self.subTest(site=site, allowed=allowed):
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


class TestLengthFallbackGetSiteIdx(unittest.TestCase):
    def test_fraction(self):
        for length, expected in [
            (20, 10),
            (21, 10),  # partial residues are rounded down
            (40, 20),
        ]:
            with self.subTest(length=length, expected=expected):
                assert base.LengthFallback(0.5).get_site_idx(length) == expected

    def test_asymmetric_fraction(self):
        assert base.LengthFallback(0.25).get_site_idx(20) == 5

    def test_offset(self):
        for offset, expected in [
            (3, 13),
            (-3, 7),
        ]:
            with self.subTest(offset=offset, expected=expected):
                assert base.LengthFallback(0.5, offset=offset).get_site_idx(20) == expected

    def test_always_leaves_leader_and_core(self):
        fallbacks = [
            base.LengthFallback(0.),
            base.LengthFallback(1.),
            base.LengthFallback(0.5, offset=-20),
            base.LengthFallback(0.5, offset=20),
            base.LengthFallback(0.01),
            base.LengthFallback(0.99),
        ]
        for fallback, length in itertools.product(fallbacks, [2, 3, 10, 20]):
            with self.subTest(fallback=fallback, length=length):
                site = fallback.get_site_idx(length)
                assert 1 <= site <= length - 1
