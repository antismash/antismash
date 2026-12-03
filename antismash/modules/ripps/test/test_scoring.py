# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

import unittest
from pathlib import Path

import pytest

from antismash.modules.ripps.scoring import (
    ContextScoreComponent,
    score_candidate,
    score_context,
    score_evidence,
)
from antismash.modules.ripps.types import GenomicContext, Hit
from antismash.modules.ripps.types._base import (
    ContextScoring,
    DynamicRequirement,
    ProfileRequirement,
    RegexRequirement,
    Scoring,
)

# hits are built by hand, so profiles, patterns and callbacks are never run
PROFILE = ProfileRequirement("profile", Path("unused.hmm"), threshold=10., score=25.)
REGEX = RegexRequirement("regex", "AAA", score=3.)
GENERIC = RegexRequirement("generic", "GGG", score=5., generic=True)
LEADER_RE = RegexRequirement("leader-re", "LEAD")

NEAR = ContextScoreComponent.NEAR
ADJACENT = ContextScoreComponent.ADJACENT

# distinct scores, so each component is identifiable by its value as well
CONTEXT_SCORING = ContextScoring(
    far_distance=1000, near_distance=500, adjacent_distance=150,
    far_score=-2., near_score=1., adjacent_score=0.5,
    same_strand_score=0.25, alternative_start_score=0.125,
)


def hit(requirement, score: float | None = None, start: int = 0, end: int = 3) -> Hit:
    if score is None:
        score = requirement.score
    assert isinstance(score, float)
    return Hit(requirement, start, end, score)


def context(distance: int | None = 600, same_strand: bool | None = None,
            start_codon: str = "ATG") -> GenomicContext:
    if distance is not None and same_strand is None:
        same_strand = False
    return GenomicContext(domains=(), start_codon=start_codon,
                          anchor_distance=distance, same_strand_as_anchor=same_strand)


def make_scoring(requirements=(REGEX,), threshold: float = 5.,
                 context_scoring: ContextScoring | None = None) -> Scoring:
    return Scoring(requirements=tuple(requirements), threshold=threshold, context=context_scoring)


class TestEvidence(unittest.TestCase):
    DYNAMIC = DynamicRequirement("dynamic", lambda _: (0, 3), score=4.)
    UNRELATED = RegexRequirement("unrelated", "NOPE", score=100.)

    def test_fixed_score_requirements(self):
        for requirement in [REGEX, self.DYNAMIC]:
            with self.subTest(requirement=requirement.id):
                assert score_evidence([requirement], [hit(requirement)]) == {
                    requirement.id: pytest.approx(requirement.score),
                }

    def test_profile_uses_fixed_score(self):
        # the raw bitscore doesn't affect the evidence score
        assert score_evidence([PROFILE], [hit(PROFILE, 100.)]) == {"profile": pytest.approx(25.)}
        assert score_evidence([PROFILE], [hit(PROFILE, 10.)]) == {"profile": pytest.approx(25.)}

    def test_multiple_hits_count_once(self):
        hits = [hit(PROFILE, 10.), hit(PROFILE, 30.), hit(PROFILE, 20.)]
        assert score_evidence([PROFILE], hits) == {"profile": pytest.approx(25.)}

    def test_hits_of_other_requirements_ignored(self):
        hits = [hit(REGEX), hit(self.UNRELATED), hit(LEADER_RE, 0.)]
        assert score_evidence([REGEX], hits) == {"regex": pytest.approx(3.)}

    def test_no_hits_no_component(self):
        assert score_evidence([REGEX, self.DYNAMIC], [hit(self.DYNAMIC)]) == {
            "dynamic": pytest.approx(4.),
        }

    def test_no_hits(self):
        assert score_evidence([REGEX, self.DYNAMIC, PROFILE], []) == {}

    def test_multiple_requirements(self):
        hits = [hit(PROFILE, 10.), hit(REGEX), hit(self.DYNAMIC), hit(GENERIC)]
        assert score_evidence([PROFILE, REGEX, self.DYNAMIC, GENERIC], hits) == {
            "profile": pytest.approx(25.),
            "regex": pytest.approx(3.),
            "dynamic": pytest.approx(4.),
            "generic": pytest.approx(5.),
        }


class TestContext(unittest.TestCase):
    FAR = ContextScoreComponent.FAR
    SAME_STRAND = ContextScoreComponent.SAME_STRAND
    ALT_START = ContextScoreComponent.ALTERNATIVE_START

    def score(self, ctx: GenomicContext, scoring: ContextScoring = CONTEXT_SCORING):
        return score_context(scoring, ctx)

    def test_distances(self):
        for distance, expected in [
            (0, {NEAR: 1., ADJACENT: 0.5}),
            (149, {NEAR: 1., ADJACENT: 0.5}),
            (150, {NEAR: 1.}),
            (499, {NEAR: 1.}),
            (500, {}),
            (750, {}),
            (1000, {}),
            (1001, {self.FAR: -2.}),
        ]:
            with self.subTest(distance=distance, expected=expected):
                assert self.score(context(distance)) == pytest.approx(expected)

    def test_no_anchor_is_far(self):
        assert self.score(context(None)) == pytest.approx({self.FAR: -2.})

    def test_same_strand(self):
        assert self.score(context(750, same_strand=True)) == pytest.approx({self.SAME_STRAND: 0.25})
        assert self.score(context(750, same_strand=False)) == {}

    def test_alternative_start(self):
        for codon in ["GTG", "TTG", "gtg"]:
            with self.subTest(codon=codon):
                assert self.score(context(750, start_codon=codon)) == pytest.approx({
                    self.ALT_START: 0.125,
                })

    def test_lowercase_atg_is_not_alternative(self):
        assert self.score(context(750, start_codon="atg")) == {}

    def test_components_combine(self):
        ctx = context(100, same_strand=True, start_codon="TTG")
        assert self.score(ctx) == pytest.approx({
            NEAR: 1., ADJACENT: 0.5, self.SAME_STRAND: 0.25, self.ALT_START: 0.125,
        })

    def test_zero_scores_kept(self):
        # met conditions are reported even when they don't change the score
        context_scoring = ContextScoring(near_score=0., same_strand_score=0.,
                                         alternative_start_score=0.)
        ctx = context(400, same_strand=True, start_codon="GTG")
        assert self.score(ctx, context_scoring) == {
            NEAR: 0., self.SAME_STRAND: 0., self.ALT_START: 0.,
        }


class TestCandidate(unittest.TestCase):
    def test_components(self):
        scoring = make_scoring([PROFILE, REGEX], context_scoring=CONTEXT_SCORING)
        score = score_candidate(scoring, [hit(PROFILE, 10.)], context(100))
        assert score.evidence == {"profile": pytest.approx(25.)}
        assert score.context == pytest.approx({NEAR: 1., ADJACENT: 0.5})

    def test_total(self):
        scoring = make_scoring([PROFILE, REGEX], context_scoring=CONTEXT_SCORING)
        score = score_candidate(scoring, [hit(PROFILE, 10.), hit(REGEX)], context(2000))
        assert score.total == pytest.approx(25. + 3. - 2.)

    def test_no_context_scoring(self):
        score = score_candidate(make_scoring([REGEX]), [hit(REGEX)], context(100, same_strand=True))
        assert score.context == {}
        assert score.total == pytest.approx(3.)

    def test_positioning_only_hits_ignored(self):
        scoring = make_scoring([REGEX])
        score = score_candidate(scoring, [hit(LEADER_RE, 0.)], context())
        assert score.evidence == {}

    def test_positioning_and_scoring_counts_once(self):
        scoring = make_scoring([REGEX])
        score = score_candidate(scoring, [hit(REGEX, start=0), hit(REGEX, start=5, end=8)],
                                context())
        assert score.evidence == {"regex": pytest.approx(3.)}
        assert score.total == pytest.approx(3.)

    def test_generic_not_specific(self):
        scoring = make_scoring([REGEX, GENERIC])
        score = score_candidate(scoring, [hit(REGEX), hit(GENERIC)], context())
        assert score.total == pytest.approx(8.)
        assert score.specific == pytest.approx(3.)

    def test_only_generic_evidence(self):
        scoring = make_scoring([REGEX, GENERIC])
        score = score_candidate(scoring, [hit(GENERIC)], context())
        assert score.evidence == {"generic": pytest.approx(5.)}
        assert score.specific == 0.

    def test_context_not_specific(self):
        scoring = make_scoring([REGEX], context_scoring=CONTEXT_SCORING)
        score = score_candidate(scoring, [hit(REGEX)], context(100))
        assert score.specific == pytest.approx(3.)


class TestHasEvidence(unittest.TestCase):
    def test_no_evidence(self):
        score = score_candidate(make_scoring(), [], context())
        assert not score.has_evidence

    def test_positive_evidence(self):
        score = score_candidate(make_scoring(), [hit(REGEX)], context())
        assert score.has_evidence

    def test_penalty_only(self):
        penalty = RegexRequirement("penalty", "CC", score=-2., generic=True)
        score = score_candidate(make_scoring([REGEX, penalty]), [hit(penalty)], context())
        assert score.evidence
        assert not score.has_evidence

    def test_context_is_not_evidence(self):
        context_scoring = ContextScoring(near_score=50., adjacent_score=50.)
        score = score_candidate(make_scoring(context_scoring=context_scoring), [], context(100))
        assert score.context
        assert not score.has_evidence


class TestPasses(unittest.TestCase):
    def test_context_alone_fails(self):
        context_scoring = ContextScoring(near_score=50., adjacent_score=50.)
        scoring = make_scoring([REGEX], threshold=1., context_scoring=context_scoring)
        score = score_candidate(scoring, [], context(100))
        assert score.total >= scoring.threshold
        assert not score.passes(scoring.threshold)

    def test_penalty_is_not_positive_evidence(self):
        penalty = RegexRequirement("penalty", "CC", score=-2., generic=True)
        context_scoring = ContextScoring(near_score=50., adjacent_score=50.)
        scoring = make_scoring([REGEX, penalty], threshold=1., context_scoring=context_scoring)
        score = score_candidate(scoring, [hit(penalty)], context(100))
        assert score.total >= scoring.threshold
        assert not score.passes(scoring.threshold)

    def test_repeated_penalty_applies_once(self):
        penalty = RegexRequirement("penalty", "CC", score=-2., generic=True)
        scoring = make_scoring([REGEX, penalty], threshold=2.)
        score = score_candidate(scoring, [hit(REGEX), hit(penalty), hit(penalty, start=4, end=6)],
                                context())
        assert score.total == pytest.approx(1.)
        assert not score.passes(scoring.threshold)

    def test_threshold_inclusive(self):
        for threshold, passes in [(2.9, True), (3., True), (3.1, False)]:
            with self.subTest(threshold=threshold, passes=passes):
                scoring = make_scoring([REGEX], threshold=threshold)
                score = score_candidate(scoring, [hit(REGEX)], context())
                assert score.passes(scoring.threshold) is passes

    def test_generic_evidence_counts(self):
        scoring = make_scoring([REGEX, GENERIC], threshold=5.)
        score = score_candidate(scoring, [hit(GENERIC)], context())
        assert score.passes(scoring.threshold)

    def test_negative_context_can_fail(self):
        scoring = make_scoring([REGEX], threshold=2., context_scoring=CONTEXT_SCORING)
        score = score_candidate(scoring, [hit(REGEX)], context(2000))
        assert not score.passes(scoring.threshold)
