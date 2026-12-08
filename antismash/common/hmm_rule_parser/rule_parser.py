# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

"""

Rules must be provided to Parser as a single strings, one string for each rule.
All whitespace is treated only as a separator for symbols, so spaces or tabs are
fine. Having extra whitespace is also ok.

Line comments are possible with #, e.g. 'rule #comment'. Commented sections last
until a newline character is found (if any).

The minimum condition is always at the cluster level, if the count required is
great than the number of options, multiple clusters will have to provide one
of the options. A negated minimum is the equivalent of requiring less than the
given number of options.
Duplicate ids in the list will cause an error.

The minscore condition requires the presence of a signature with a bitscore
greater than or equal to the provided value, e.g.:
    minscore(a, 150)
A negated minscore condition will be true for a CDS if the signature is present
and has a score less than the value or the signature is is not present at all.

And and or both operate at both a CDS and cluster level. To limit to within a
single CDS use the cds options, e.g.:
    cds(a and b)
    cds(a and b) and c
    cds(a and (b or c))

cds(a and b) and cds(b and c) would be satisfied by two unique CDSs or a
single CDS with a, b and c

The logical operator precedence is 'not' > 'and' > 'or'. If you need to,
adding groups can collect lower precedence operators first, e.g.:
    a and (b or c).

The symbol 'cluster' cannot be a valid identifier to prevent confusion with the
old rule system where 'cluster' was a keyword. Using it will raise an error.

Rules cannot contain entirely negated conditions, as these cannot anchor clusters.
At least one positive requirement must exist.
Examples of negated rules:
    not a
    not a and not c
    not (a or c)
Examples of rules with positive requirements:
    a
    a and not c
    (a or c)
    (a or not c) # an 'or not' combination is effectively ignored for anchoring

The optional RELATED section of a rule is intended to contain a list of profile
identifiers that are not required for detection but are considered related. This
aims to have every profile either belonging to a CONDITIONS section or
RELATED section of at least one rule.

Rule can optionally specify an SUPERIORS flag with a list of other rule identifiers
to which the current rule is considered inferior to. If an inferior rule does
not cover more than one or more of its superiors, then it will be discarded.
Duplicate ids in the list will cause an error.

Simple replacement aliases can be defined and used like so
DEFINE label AS conditions
...
CONDITIONS a and conditions() or minimum(2, conditions)

These replacements are made prior to validating a rule, so while a partial
construct could be made to include only one parenthesis of a pair, as an example,
this kind of awkward construct is not recommended as it decreases the
readability of a rule.

Labels for these replacements may not be used as RULE identifiers or be present
in the list of signature identifiers.

Grammar hints:
    (e) -> all of
    [e] -> optional
    {e} -> repeated (+ >=1, * >= 0)
    label:e -> reference label for e

The grammar itself:
    LIST_OPEN = '['
    LIST_CLOSE = ']'
    GROUP_OPEN = '('
    GROUP_CLOSE = ')'
    INT = [1-9]{[0-9]}*
    ID = [a-zA-Z]{[a-zA-Z0-9_-]}*
    TEXT = {[a-zA-Z0-9_-.()]}
    MINIMUM_LABEL = 'minimum'
    REPEATABLE_LABEL = 'repeatable'
    CDS_LABEL = 'cds'
    SCORE_LABEL = 'minscore'
    REFERENCE_IDENTIFIER = {a-zA-Z0-9_-.()]}+

    BINARY_OP = ('and' | 'or')
    UNARY_OP = 'not'
    OPS = BINARY_OP | UNARY_OP

    RULE_MARKER = "RULE"
    DESCRIPTION_MARKER = "DESCRIPTION"
    EXAMPLE_MARKER = "EXAMPLE"
    REFERENCE_MARKER = "REFERENCE"
    RELATED_MARKER = "RELATED"
    CUTOFF_MARKER = "CUTOFF"
    NEIGHBOURHOOD_MARKER = "NEIGHBOURHOOD"
    CONDITIONS_MARKER = "CONDITIONS"
    SUPERIORS_MARKER = "SUPERIORS"
    CATEGORY_MARKER = "CATEGORY"
    DEFINE_MARKER = 'DEFINE'
    EXTENDERS_MARKER = "EXTENDERS"
    AS_MARKER = 'AS'

    REFERENCE_TYPE = ("doi" | "pubmed")

    REFERENCE_OR_EXAMPLE = EXAMPLE_MARKER:EXAMPLE | REFERENCE_MARKER:REFERENCE

    RULE = RULE_MARKER classification:ID
            CATEGORY_MARKER category:ID
            [DESCRIPTION_MARKER:DESCRIPTIONS]
            [REFERENCE_OR_EXAMPLE [REFERENCE_OR_EXAMPLE ...]]
            [RELATED_MARKER related_profiles:COMMA_SEPARATED_IDS]
            [SUPERIORS_MARKER superiors:COMMA_SEPARATED_IDS]
            CUTOFF_MARKER cutoff:INT NEIGHBOURHOOD_MARKER neighbourhood:INT
            CONDITIONS_MARKER conditions:CONDITIONS
            EXTENDERS_MARKER condition:(ID | CDS_CONDITION)

    CONDITIONS = CONDITION {BINARY_OP CONDITIONS}*;
    CONDITION =  [UNARY_OP] ( ID | CDS | MINIMUM | CONDITION_GROUP );
    CDS_CONDITION = [UNARY_OP] ID {BINARY_OP [UNARY_OP] ID}*;
    CONDITION_GROUP = GROUP_OPEN CONDITIONS GROUP_CLOSE;
    OPTION_GROUP = GROUP_OPEN
                    count:INT COMMA
                    LIST
                   GROUP_CLOSE;
    MINIMUM = MINIMUM_LABEL OPTION_GROUP;
    REPEATABLE = REPEATABLE_LABEL OPTION_GROUP;
    SCORE = SCORE_LABEL GROUP_OPEN
                ID COMMA
                score:INT
              GROUP_CLOSE;
    LIST = LIST_OPEN contents:COMMA_SEPARATED_IDS LIST_CLOSE;
    COMMA_SEPARATED_IDS = ID {COMMA ID}*;
    CDS = GROUP_OPEN [UNARY_OP] ID BINARY_OP CDS_CONDITION GROUP_CLOSE;
    EXAMPLE = ID ID DOT INT INT-INT [compound_name:TEXT]
    REFERENCE = REFERENCE_TYPE REFERENCE_IDENTIFIER comment:TEXT
    ALIAS = DEFINE_MARKER label:ID AS_MARKER value:TEXT

Condition examples:
    a
    a and b
    (a and b)
    a or b
    not a and b
    not (a and b)
    a and not b
    not (a and not b)
    a or (b and c)
    (a or b) and cds(x and y)
    cds(x and (b or c))
    cds(a and b) and not a and not cds(b or c))
    minimum(3, [a,b,c,d]) and (a or b) # 3 of a,b,c or d, with one being a or b
    minimum(3, [a,b,c,d]) and a and b # 3 of a,b,c or d, with one being a and one being b

SUPERIORS examples:
    RULE a
        CATEGORY c
        CUTOFF 10
        ...

    RULE b
        CATEGORY c
        SUPERIORS a
        CUTOFF 20
        ...

Complete examples:
    RULE t1pks
        CATEGORY PKS
        CUTOFF 20
        NEIGHBOURHOOD 20
        CONDITIONS cds(PKS_AT and (PKS_KS or ene_KS
                                   or mod_KS or hyb_KS
                                   or itr_KS or tra_KS))

"""

from collections import defaultdict
from dataclasses import dataclass
from enum import IntEnum, StrEnum, auto
from operator import xor  # so type hints can be bool and not int
import string
from typing import Any, Dict, List, Optional, Set, Tuple, Type, Union

from antismash.common.secmet import CDSFeature, FeatureLocation
from antismash.common.secmet.locations import get_distance_between_locations

from .structures import Multipliers, ProfileHit


class RuleSyntaxError(SyntaxError):
    """ Specifically for errors resulting from bad syntax in the rules being
        parsed.
    """
    pass  # pylint: disable=unnecessary-pass


class TokenTypes(IntEnum):
    """ Creates distinct values for each token. Each terminal has a value,
        along with variables like identifiers and numerical values
    """
    GROUP_OPEN = 1
    GROUP_CLOSE = 2
    LIST_OPEN = 3
    LIST_CLOSE = 4
    IDENTIFIER = 6
    MINIMUM = 7
    CDS = 8
    AND = 9
    OR = 10
    NOT = 11
    INT = 12
    COMMA = 13
    SCORE = 14
    DOT = 15
    RULE = 100
    DESCRIPTION = 101
    CUTOFF = 102
    NEIGHBOURHOOD = 103
    CONDITIONS = 104
    SUPERIORS = 105
    RELATED = 106
    TEXT = 107  # covers words that aren't valid identifiers for use in rule DESCRIPTION fields
    CATEGORY = 108  # assigns the rule to a category, allowing to group related rules
    DEFINE = 109
    AS = 110
    EXAMPLE = 111
    EXTENDERS = 112
    REPEATABLE = 113
    REFERENCE = 114

    def __repr__(self) -> str:
        return self.__str__()

    def __str__(self) -> str:
        return str(self.name).lower()  # the str() is for pylint's sake

    def get_hit_string(self) -> str:
        """ Returns a string for marking which sections of a rule were satisfied """
        return str(self)

    @classmethod
    def classify(cls: Type["TokenTypes"], text: str) -> "TokenTypes":
        """ Returns the type of a token or raises an error if no classification
            possible
        """
        classification = Tokeniser.mapping.get(text)
        if classification is None:
            if text.isdigit():
                classification = cls.INT
            elif is_legal_identifier(text):
                classification = cls.IDENTIFIER
            else:
                classification = cls.TEXT
        return classification

    def is_a_rule_keyword(self) -> bool:
        """ Returns True if the token is a rule structure keyword such as
            RULE, DESCRIPTION, CONDITIONS, etc
        """
        return self.RULE <= self.value and self.value != self.TEXT

    def is_text_like(self) -> bool:
        """ Returns True if the token can both a keyword and contained in free
            text fields
        """
        return self in {
            TokenTypes.IDENTIFIER,
            TokenTypes.AND,
            TokenTypes.CDS,
            TokenTypes.INT,
            TokenTypes.NOT,
            TokenTypes.OR,
            TokenTypes.TEXT,
        }


class Tokeniser:  # pylint: disable=too-few-public-methods
    """ Converts a text block into a list of tokens
    """
    mapping = {"(": TokenTypes.GROUP_OPEN, ")": TokenTypes.GROUP_CLOSE,
               "[": TokenTypes.LIST_OPEN, "]": TokenTypes.LIST_CLOSE,
               "and": TokenTypes.AND, "or": TokenTypes.OR,
               "not": TokenTypes.NOT, ",": TokenTypes.COMMA,
               ".": TokenTypes.DOT,
               "minimum": TokenTypes.MINIMUM, "cds": TokenTypes.CDS,
               "minscore": TokenTypes.SCORE, "RULE": TokenTypes.RULE,
               "CONDITIONS": TokenTypes.CONDITIONS,
               "DESCRIPTION": TokenTypes.DESCRIPTION, "CUTOFF": TokenTypes.CUTOFF,
               "NEIGHBOURHOOD": TokenTypes.NEIGHBOURHOOD, "SUPERIORS": TokenTypes.SUPERIORS,
               "RELATED": TokenTypes.RELATED, "CATEGORY": TokenTypes.CATEGORY,
               "DEFINE": TokenTypes.DEFINE, "AS": TokenTypes.AS, "EXAMPLE": TokenTypes.EXAMPLE,
               "EXTENDERS": TokenTypes.EXTENDERS, "repeatable": TokenTypes.REPEATABLE,
               "REFERENCE": TokenTypes.REFERENCE,
               }

    def __init__(self, text: str) -> None:
        self.text = text
        self.tokens: List[Token] = []
        self.current_symbol: List[str] = []
        self.tokenise()

    def tokenise(self) -> None:
        """ Does the work of separating tokens """
        self.current_symbol.clear()
        global_position = 0
        position = 0
        line = 1
        while global_position < len(self.text):
            char = self.text[global_position]
            # whitespace of any kind separates symbols of interest
            if char in string.whitespace:
                self._finalise(line, position)
                if char == "\n":
                    position = 0
                    line += 1
                else:
                    position += 1
                global_position += 1
                continue
            # these are their own tokens always, and always single chars
            if char in Tokeniser.mapping:
                self._finalise(line, position)
                self.tokens.append(Token(char, line, position))
            # part of a multi-char symbol
            elif char.isalnum() or char in ['-', '_', '.']:
                self.current_symbol.append(char)
            # a comment, don't parse anything in the line
            elif char == "#":
                self._finalise(line, position)
                try:
                    # skip to after a newline if it exists
                    global_position = self.text.index('\n', global_position)
                    assert self.text[global_position] == "\n"
                    continue
                except ValueError:
                    # no newline after #, so we're finished
                    return
            # handle URLs in comments
            elif self.current_symbol and char in ":/":
                self.current_symbol.append(char)
            else:
                line_text = self.text.splitlines()[line - 1]
                raise RuleSyntaxError(f"Unexpected character in rule: {char}\n{line_text}\n{' ' * position}^")
            position += 1
            global_position += 1
        self._finalise(line, len(self.text))

    def _finalise(self, line_number: int, position: int) -> None:
        """ convert the current collection of chars into a Token """
        if not self.current_symbol:
            return
        self.tokens.append(Token("".join(self.current_symbol), line_number, position))
        self.current_symbol.clear()


class Token:
    """ Keeps the token details, the text, where it is in the total text block,
        and what type it is """
    def __init__(self, token_text: str, line_number: int, position: int,
                 aliased: bool = False) -> None:
        self.token_text = token_text
        self.type = TokenTypes.classify(token_text)
        self.line_number = line_number
        self.position = int(position)
        if len(token_text) > 1:
            self.position -= len(token_text)
        self.aliased = aliased

    def __getattr__(self, key: str) -> Any:
        if key == 'value':
            if self.type != TokenTypes.INT:
                raise AttributeError("Token is not numeric")
            return int(self.token_text)
        if key == 'identifier':
            if self.type != TokenTypes.IDENTIFIER:
                raise AttributeError("Token has no identifier")
            return self.token_text
        return self.__dict__[key]

    def __repr__(self) -> str:
        if self.type == TokenTypes.IDENTIFIER:
            return repr(self.token_text)
        if self.type == TokenTypes.INT:
            return self.token_text
        return str(self.type)


class Details:
    """ Keeps together a collection of useful contextual information when
        parsing
    """
    def __init__(self, cds_name: str, feats: Dict[str, CDSFeature],
                 results: Dict[str, List[ProfileHit]], cutoff: int, circular_origin: int = None) -> None:
        self.cds = cds_name  # str, name of cds that is being classified
        self.features_by_id = feats  # { id : feature }
        self.results_by_id = results  # { id : HSP list }
        self.possibilities = set(res.query_id for res in results.get(cds_name, []))
        self.cutoff = int(cutoff)
        self.circular_origin = circular_origin

    def in_range(self, cds: FeatureLocation, other: FeatureLocation) -> bool:
        """ returns True if the two Locations are within cutoff distance

            this may be redundant if inputs are already limited, but here
            for safety
        """
        if self.circular_origin:
            distance = get_distance_between_locations(cds, other, wrap_point=self.circular_origin)
        else:
            distance = get_distance_between_locations(cds, other)
        return distance < self.cutoff

    def just_cds(self, cds_of_interest: str) -> "Details":
        """ creates a new Details object with cds_of_interest as the focus

            the largest impact is Details.possibilities is updated
        """
        return Details(cds_of_interest, self.features_by_id, self.results_by_id,
                       self.cutoff, circular_origin=self.circular_origin)

    def __str__(self) -> str:
        return f"Details(cds={self.cds}, possibilities={self.possibilities})"


class ConditionMet:
    """ A container for tracking whether a condition was satisfied along with
        what specific subsections of the condition were matched
    """
    def __init__(self, met: bool, matches: Union[Set, "ConditionMet"] = None,
                 ancillary_hits: Dict[str, Set[str]] = None) -> None:
        assert isinstance(met, bool)
        self.met = met
        self.matches: Set[str] = set()
        self.ancillary_hits = ancillary_hits or defaultdict(set)
        if isinstance(matches, ConditionMet):
            self.matches = matches.matches
        elif matches:
            self.matches = matches
        assert isinstance(self.matches, set), type(matches)

    def __bool__(self) -> bool:
        return self.met

    def __str__(self) -> str:
        return (
            f"satisfied: {self.met}"
            f", with hits: {self.matches or 'none'}"
            f" and with others: {self.ancillary_hits or 'none'}"
        )


class Conditions:
    """ The base condition case. Can, and probably will, contain sub conditions
        (e.g. (a and b or c) style groups).
    """
    def __init__(self, negated: bool,
                 sub_conditions: Optional[List[Union[TokenTypes, "Conditions"]]] = None
                 ) -> None:
        self.negated = negated
        self.hits = 0
        assert self.negated in [False, True]
        if sub_conditions is None:
            sub_conditions = []
        self.sub_conditions = sub_conditions
        # just make sure that it's empty or that we have binary ops (a OR b..)
        assert not sub_conditions or len(sub_conditions) % 2 == 1

        self._operands: List[Conditions] = []
        for sub in self.sub_conditions[::2]:
            assert isinstance(sub, Conditions)
            self._operands.append(sub)

        self._operators: List[TokenTypes] = []
        for sub in self.sub_conditions[1::2]:
            assert isinstance(sub, TokenTypes)
            assert sub in [TokenTypes.AND, TokenTypes.OR]
            self._operators.append(sub)

        unique_operands: Set[str] = set()
        for operand in map(str, self.operands):
            if operand in unique_operands:
                raise ValueError(f"Rule contains repeated condition: {operand}\nfrom rule {self}")
            unique_operands.add(operand)

    @property
    def operands(self) -> List["Conditions"]:
        """ All operands from the conditions in the instance """
        return self._operands

    @property
    def operators(self) -> List[TokenTypes]:
        """ All operators from the conditions in the instance """
        return self._operators

    @property
    def profiles(self) -> Set[str]:
        """ All profiles used from the conditions in the instance """
        used: Set[str] = set()
        for sub in self._operands:
            used = used.union(sub.profiles)
        return used

    def are_subconditions_satisfied(self, details: Details, local_only: bool = False) -> ConditionMet:
        """ Returns whether all subconditions are satisfied.

            local_only limits the search to the single CDS in details
        """
        if len(self.sub_conditions) == 1:
            assert isinstance(self.sub_conditions[0], Conditions)
            return self.sub_conditions[0].get_satisfied(details, local_only)

        # since ANDs are bound together, all subconditions we have here are ORs
        assert all(operator == TokenTypes.OR for operator in self.operators)
        # which means a simple any() will cover us
        sub_results = [sub.get_satisfied(details, local_only) for sub in self.operands]
        matching: Set[str] = set()
        met = False
        ancillary_hits: Dict[str, Set[str]] = defaultdict(set)
        for sub_result in sub_results:
            matching |= sub_result.matches
            met |= sub_result.met
            for name, anc_hits in sub_result.ancillary_hits.items():
                ancillary_hits[name].update(anc_hits)
        return ConditionMet(met, matching, ancillary_hits)

    def get_satisfied(self, details: Details, local_only: bool = False) -> ConditionMet:
        """ Increments hit counter if satisfied and returns whether or not all
            conditions were satisfied.
        """
        satisfied = self.is_satisfied(details, local_only)
        if satisfied and satisfied.matches:
            self.hits += 1
        return satisfied

    def is_satisfied(self, details: Details, local_only: bool = False) -> ConditionMet:
        """ Returns True if this condition is satisfied.
            Should be overridden in subclasses to suit their specific case.
        """
        subs = self.are_subconditions_satisfied(details, local_only)
        return ConditionMet(xor(self.negated, subs.met), subs, subs.ancillary_hits)

    def get_hit_string(self) -> str:
        """ Returns a string representation of the condition marking how many
            times each subsection was satisfied.
        """
        prefix = "not " if self.negated else ""
        if len(self.sub_conditions) == 1 \
                and not isinstance(self.sub_conditions[0], AndCondition):
            return f"{self.hits}*({prefix}{self.sub_conditions[0].get_hit_string()})"
        return f"{self.hits}*({prefix}{' '.join(sub.get_hit_string() for sub in self.sub_conditions)})"

    def contains_positive_condition(self) -> bool:
        """ Returns True if at least one non-negated subcondition is satisfied """
        # don't bother checking subs if this itself is negated
        if self.negated:
            return False
        # if no subconditions no need to check
        if not self.sub_conditions:
            return True
        return any(sub.contains_positive_condition() for sub in self.operands)

    def __repr__(self) -> str:
        return self.__str__()

    def __str__(self) -> str:
        prefix = "not " if self.negated else ""
        if len(self.sub_conditions) == 1 \
                and not isinstance(self.sub_conditions[0], AndCondition):
            return f"{prefix}{self.sub_conditions[0]}"
        return f"{prefix}({' '.join(map(str, self.sub_conditions))})"


class AndCondition(Conditions):
    """ Represents any number of chained AND operators.

        AndConditions can't be negated, as that is based on their operands, e.g.
        'a not and b' is bad syntax and 'not (a and b)' is negating the parent
        conditions group 'not (...)'.
        'a and not b' is fine, but again negating the operand and not the and.
        """

    def __init__(self, subconditions: List[Union[Conditions, TokenTypes]]) -> None:
        super().__init__(False, subconditions)

    def is_satisfied(self, details: Details, local_only: bool = False) -> ConditionMet:
        results = [sub.get_satisfied(details, local_only) for sub in self.operands]
        matched: Set[str] = set()
        met = True
        ancillary_hits: Dict[str, Set[str]] = defaultdict(set)
        for result in results:
            matched |= result.matches
            met = met and result.met
            for name, anc_hits in result.ancillary_hits.items():
                ancillary_hits[name].update(anc_hits)
        return ConditionMet(met, matched, ancillary_hits)

    def get_hit_string(self) -> str:
        return f"{self.hits}*({' and '.join(op.get_hit_string() for op in self.operands)})"

    def __str__(self) -> str:
        return " and ".join(map(str, self.operands))


class _OptionCollectionValidationError(ValueError):
    pass


class _OptionCollectionCondition(Conditions):
    """ A base class for conditions which have multiple options and only require a subset of them.
    """
    def __init__(self, negated: bool, count: int, options: list[str]) -> None:
        self.count = count
        self.options = set(options)
        if len(self.options) != len(options):
            raise _OptionCollectionValidationError("conditions cannot have repeated options")
        if count < 1:
            raise _OptionCollectionValidationError("conditions must have a required count > 0")
        super().__init__(negated)

    # local_only is ignored here, since a condition of this type can't be inside a CDSCondition
    def _is_satisfied(self, details: Details, local_only: bool = False,  # pylint: disable=unused-argument
                      *, require_distinct: bool = False,
                      ) -> ConditionMet:
        hits = self.options.intersection(set(details.possibilities))
        hit_count = len(hits)
        if hit_count >= self.count:
            return ConditionMet(not self.negated, hits)

        current_cds = details.features_by_id[details.cds]

        # track other CDS hits in case the minimum is part of another condition
        # that would extend the search distance
        other_cds_hits: Dict[str, Set[str]] = defaultdict(set)

        # keep distinct profiles that are hit
        unique_ids = set(details.possibilities)

        # check to see if the remaining hits are in nearby CDSs
        for other_id, other_feature in details.features_by_id.items():
            if other_id == details.cds:
                continue
            if not details.in_range(current_cds.location, other_feature.location):
                continue
            other_options = {r.query_id for r in details.results_by_id.get(other_id, [])}
            other_hits = self.options.intersection(other_options)
            unique_ids.update(other_hits)
            if other_hits:
                other_cds_hits[other_id] = other_hits
                hit_count += len(other_hits)
        if require_distinct:
            if len(unique_ids.intersection(self.options)) >= self.count:
                return ConditionMet(not self.negated, hits, other_cds_hits)
        elif hit_count >= self.count:
            return ConditionMet(not self.negated, hits, other_cds_hits)

        return ConditionMet(self.negated, hits)

    def get_hit_string(self) -> str:
        return f"{self.hits}*{self}"

    @property
    def profiles(self) -> Set[str]:
        return self.options


class MinimumCondition(_OptionCollectionCondition):
    """ Represents the minimum() condition type"""
    def __init__(self, negated: bool, count: int, options: List[str]) -> None:
        try:
            super().__init__(negated, count, options)
        except _OptionCollectionValidationError as err:
            raise ValueError(f"Minimum {str(err)}")

    def is_satisfied(self, details: Details, local_only: bool = False) -> ConditionMet:
        return super()._is_satisfied(details, local_only=local_only, require_distinct=True)

    def __str__(self) -> str:
        prefix = "not " if self.negated else ""
        return f"{prefix}minimum({self.count}, [{', '.join(sorted(self.options))}])"


class RepeatableMinimumCondition(_OptionCollectionCondition):
    """ Represents the repeatable() condition type"""
    def __init__(self, negated: bool, count: int, options: list[str]) -> None:
        try:
            super().__init__(negated, count, options)
        except _OptionCollectionValidationError as err:
            raise ValueError(f"Repeatable {str(err)}")

    def is_satisfied(self, details: Details, local_only: bool = False) -> ConditionMet:
        return super()._is_satisfied(details, local_only=local_only, require_distinct=False)

    def __str__(self) -> str:
        prefix = "not " if self.negated else ""
        return f"{prefix}repeatable({self.count}, [{', '.join(sorted(self.options))}])"


class CDSCondition(Conditions):
    """ Represents the cds() condition type """
    def is_satisfied(self, details: Details, local_only: bool = False) -> ConditionMet:
        # all child conditions have to be within a single CDS
        # so we force local_only to True
        satisfied_internally = super().are_subconditions_satisfied(details.just_cds(details.cds),
                                                                   local_only=True)
        # start with the current cds (and end if local_only or satisfied)
        if local_only or satisfied_internally:
            return ConditionMet(xor(self.negated, satisfied_internally.met), satisfied_internally)

        # otherwise look for a neighbouring CDS that satisfies all subconditions
        # on its own, and attribute the matched domains to that CDS (not the anchor)
        # via ancillary hits, the same way SingleCondition reports neighbour hits
        start_feature = details.features_by_id[details.cds]
        ancillary: dict[str, set[str]] = {}
        for cds, feature in details.features_by_id.items():
            if details.cds == cds:
                continue
            if not details.in_range(start_feature.location, feature.location):
                continue
            neighbour = super().are_subconditions_satisfied(details.just_cds(cds), local_only=True)
            if neighbour.met:
                ancillary[cds] = set(neighbour.matches)

        if ancillary:
            return ConditionMet(not self.negated, ancillary_hits=ancillary)

        return ConditionMet(self.negated)

    def get_hit_string(self) -> str:
        prefix = "not " if self.negated else ""
        return f"{self.hits}*({prefix}cds({' '.join(sub.get_hit_string() for sub in self.sub_conditions)}))"

    def __str__(self) -> str:
        prefix = "not " if self.negated else ""
        return f"{prefix}cds({' '.join(map(str, self.sub_conditions))})"


class SingleCondition(Conditions):
    """ Represents a single domain type that must be present """
    def __init__(self, negated: bool, name: str) -> None:
        self.name = name
        super().__init__(negated)

    def is_satisfied(self, details: Details, local_only: bool = False) -> ConditionMet:
        found_in_cds = self.name in details.possibilities
        # do we only care about this CDS? then use the smaller set
        if local_only or found_in_cds:
            return ConditionMet(xor(self.negated, found_in_cds), {self.name}.intersection(set(details.possibilities)))

        # we found all we were looking for, or we aren't allowed to look further
        if found_in_cds:
            cond = ConditionMet(xor(self.negated, found_in_cds), set([self.name]))
            return cond

        cds_feature = details.features_by_id[details.cds]
        # look at neighbours in range
        ancillary = {}
        for other, other_hits in details.results_by_id.items():
            if other == details.cds:
                continue
            other_location = details.features_by_id[other].location
            if not details.in_range(cds_feature.location, other_location):
                continue
            other_possibilities = [res.query_id for res in other_hits]
            if self.name in other_possibilities:
                ancillary[other] = {self.name}
        if ancillary:
            return ConditionMet(not self.negated, ancillary_hits=ancillary)

        # if negated and we failed to find anything, that's a good thing
        return ConditionMet(self.negated)

    @property
    def profiles(self) -> Set[str]:
        return {self.name}

    def get_hit_string(self) -> str:
        if self.negated:
            return f"{self.hits}*({self.name})"
        return f"{self.hits}*{self.name}"

    def __str__(self) -> str:
        return f"{'not ' if self.negated else ''}{self.name}"


class ScoreCondition(Conditions):
    """ Represents the minscore() condition """
    def __init__(self, negated: bool, name: str, score: int) -> None:
        if score < 0:
            raise ValueError("minimum scores cannot be negative")
        self.name = name
        self.score = score
        super().__init__(negated)

    def is_satisfied(self, details: Details, local_only: bool = False) -> ConditionMet:
        """ local_only is ignored since a ScoreCondition can't be inside a
            CDSCondition
        """
        # do we only care about this CDS? then use the smaller set
        found_in_cds = False
        match = set()
        if self.name in details.possibilities:
            for result in details.results_by_id[details.cds]:
                if result.query_id == self.name and result.bitscore >= self.score:
                    found_in_cds = True
                    match.add(self.name)
                    break

        if found_in_cds:
            return ConditionMet(not self.negated, match)

        cds_feature = details.features_by_id[details.cds]
        # look at neighbours in range
        for other, other_hits in details.results_by_id.items():
            other_location = details.features_by_id[other].location
            if not details.in_range(cds_feature.location, other_location):
                continue
            other_possibilities = [res.query_id for res in other_hits]
            if self.name in other_possibilities:
                for result in other_hits:
                    # a positive match, so we can exit early
                    if result.query_id == self.name and result.bitscore >= self.score:
                        return ConditionMet(not self.negated)

        # if negated and we failed to find anything, that's a good thing
        return ConditionMet(self.negated)

    @property
    def profiles(self) -> Set[str]:
        return {self.name}

    def get_hit_string(self) -> str:
        if self.negated:
            return "{self.hits}*({self})"
        return f"{self.hits}*{self}"

    def __str__(self) -> str:
        return f"{'not ' if self.negated else ''}minscore({self.name}, {self.score})"


class DetectionRule:
    """ Contains all information about a rule, i.e.
            name: the label given for the rule
            category: the category this rule belongs to
            cutoff: the cutoff used to construct clusters (in bases)
            neighbourhood: the neighbourhood to use to include nearby CDS features (in bases)
            conditions: the conditions that potential clusters have to satisfy
            description: a description of the rule
            examples: a list of sequence IDs and coordinates of an example record containing cluster hits by the rule
            superiors: a list of other rule names superior to this one
            related: a list of profile identifiers related to, but not required by, this rule
        """
    def __init__(self, name: str, category: str, cutoff: int, neighbourhood: int, conditions: Conditions,
                 description: str = "", examples: List["ExampleRecord"] = None, superiors: List[str] = None,
                 related: list[str] = None, extenders: Union[CDSCondition, SingleCondition] = None,
                 references: list["Reference"] = None,
                 ) -> None:
        self.name = name
        self.category = category
        self.cutoff = cutoff
        self.neighbourhood = neighbourhood
        self.conditions = conditions
        if not conditions.contains_positive_condition():
            raise ValueError("A rule's conditions must contain at least one positive requirement")
        self.description = description
        if examples is None:
            examples = []
        assert isinstance(examples, list)
        self.examples = examples
        self.references = references
        self.hits = 0
        if superiors is None:
            superiors = []
        assert isinstance(superiors, list)
        self.superiors = superiors
        self.related = related or []
        if extenders:
            if not extenders.contains_positive_condition():
                raise ValueError("A rule's extenders must contain at least one positive requirement")
        self.extenders = extenders

    def contains_positive_condition(self) -> bool:
        """ Returns True if at least one non-negated condition of the rule is
            satisfied.

            This is important since any rule which only satisfied negated
            conditions (e.g. 'not LANC-like') should not be considered satisfied.
        """
        return self.conditions.contains_positive_condition()

    def detect(self, cds_name: str, feature_by_id: Dict[str, CDSFeature],
               results_by_id: Dict[str, List[ProfileHit]], circular_origin: int = None) -> ConditionMet:
        """ Returns True if a cluster can be formed around this CDS
            using this rule
        """
        details = Details(cds_name, feature_by_id, results_by_id, self.cutoff, circular_origin)
        results = self.conditions.get_satisfied(details)
        if results and results.matches:
            self.hits += 1
        return results

    def can_extend_to(self, cds: CDSFeature, hits: list[ProfileHit]) -> Optional[ConditionMet]:
        """ Returns True if the rules extension conditions are satisfied by the
            given CDS and its hits
        """
        if not self.extenders:
            return None
        name = cds.get_name()
        details = Details(name, {name: cds}, {name: hits}, self.cutoff)
        return self.extenders.get_satisfied(details)

    def __repr__(self) -> str:
        return self.__str__()

    def __str__(self) -> str:
        condition_text = str(self.conditions)
        # strip off outer parens if they exist
        if condition_text[0] == "(" and condition_text[-1] == ')':
            condition_text = condition_text[1:-1]
        return f"{self.name}\t{self.category}\t{self.cutoff // 1000}\t{self.neighbourhood // 1000}\t{condition_text}"

    def reconstruct_rule_text(self) -> str:
        """ Generate a string that can be tokenised and parsed to recreate this
            rule
        """
        condition_text = str(self.conditions)
        # strip off outer parens if they exist
        if condition_text[0] == "(" and condition_text[-1] == ')':
            condition_text = condition_text[1:-1]
        comments = ""
        if self.description:
            comments = f"DESCRIPTION {self.description} "
        for example in self.examples:
            comments += f"EXAMPLE {example} "
        return (
            f"RULE {self.name} "
            f"CATEGORY {self.category} "
            f"{comments}"  # no trailing space because 'comments' includes it above
            f"CUTOFF {self.cutoff // 1000} "
            f"NEIGHBOURHOOD {self.neighbourhood // 1000} "
            f"CONDITIONS {condition_text}"
        )

    def get_hit_string(self) -> str:
        """ Returns a string representation of the rule, marking how many times
            each subsection was satisfied.
        """
        return self.conditions.get_hit_string()[3:-1]


class ExampleRecord:
    """ A reference to a record containing a cluster described by a rule. """
    def __init__(self, database: str, accession: str, version: int, start: int, end: int,
                 compound_name: Optional[str] = None) -> None:
        if database not in ("NCBI", ):
            raise AttributeError(f"Invalid reference database {database}")
        self.database = database

        self.accession = accession

        if version < 1:
            raise AttributeError(f"Record version must be >= 1 but is {version}")
        self.version = version

        if not 0 <= start <= end:
            raise AttributeError(f"Invalid start {start} or end {end} values")

        self.start = start
        self.end = end

        self.compound_name = compound_name

    def __str__(self) -> str:
        compound = ""
        if self.compound_name:
            compound = f" {self.compound_name}"
        return f"{self.database} {self.accession}.{self.version} {self.start}-{self.end}{compound}"


class ReferenceType(StrEnum):
    """ Allowable reference types/identifier categories """
    DOI = auto()
    PUBMED = auto()

    def __str__(self) -> str:
        return super().upper()


@dataclass
class Reference:
    """ A paper/article reference within a rule """
    reference_type: ReferenceType
    identifier: str
    comment: Optional[str]

    def __str__(self) -> str:
        return f"{self.reference_type.upper()} {self.identifier}{' ' + self.comment if self.comment else ''}"


# a typedef, even positions will be a Conditions instance, odd will be TokenTypes
ConditionList = list[Union[Conditions, TokenTypes]]

# tokens that mark the start and/or end of a RULE
_STARTERS = [TokenTypes.RULE, TokenTypes.DEFINE]


class Parser:  # pylint: disable=too-few-public-methods
    """ Responsible for parsing an entire block of text. Rules parsed from the
        text are stored in the .rules member.
    """
    def __init__(self, text: str, signature_names: Set[str],
                 valid_categories: Set[str],
                 existing_rules: List[DetectionRule] = None,
                 existing_aliases: Dict[str, List[Token]] = None,
                 multipliers: Multipliers = None,
                 ) -> None:
        if not existing_rules:
            existing_rules = []
        if multipliers is None:
            multipliers = Multipliers()
        self.signature_names = signature_names
        self.rules = list(existing_rules)
        self.rules_by_name = {rule.name: rule for rule in self.rules}
        self.valid_categories = valid_categories
        self.aliases = {} if existing_aliases is None else existing_aliases
        # only after storing existing rules, categories, and signatures, check the aliases
        for name, tokens in self.aliases.items():
            self._verify_alias_name(name)
            for token in tokens:
                token.aliased = True
        self.lines = text.splitlines()
        self.current_line = 1
        self.current_position = 1
        self.current_token = None
        tokens = Tokeniser(text.expandtabs()).tokens
        # start the iterator up for parsing
        self.tokens = iter(tokens)
        # keep track of tokens including inserts from aliases
        self._consumed_tokens: List[Token] = []
        try:
            self.current_token = next(self.tokens)
        except StopIteration:
            raise ValueError("No rules to parse")
        while self.current_token and self.current_token.type in _STARTERS:
            if self.current_token.type == TokenTypes.DEFINE:
                name, tokens = self._parse_alias()
                self._verify_alias_name(name)
                if name in self.aliases:
                    raise ValueError(f"multiple aliases defined by the same name: {name}")
                self.aliases[name] = tokens
                continue
            rule = self._parse_rule()
            rule.cutoff = int(rule.cutoff * multipliers.cutoff)
            rule.neighbourhood = int(rule.neighbourhood * multipliers.neighbourhood)
            if rule.name in self.rules_by_name:
                raise ValueError(f"Multiple rules specified for the same rule name: {rule.name}")
            self.rules_by_name[rule.name] = rule
            self.rules.append(rule)
        if self.current_token:
            raise self._build_syntax_error(f"Expected RULE but found {self.current_token.type}")
        # verify gathered signature identifiers exist as signatures
        identifiers = find_condition_identifiers(self._consumed_tokens)
        unknown = identifiers - self.signature_names
        if unknown:
            raise ValueError(f"Rules contained identifers without signatures: {', '.join(sorted(list(unknown)))}")

    def _build_syntax_error(self, description: str, context_lines: int = 1, token: Token = None
                            ) -> RuleSyntaxError:
        if context_lines == 0:
            raise RuleSyntaxError(description)
        if not token:
            token = self.current_token
        indicator = f"{' ' * token.position}^" if token else ""
        context = "\n".join(self.lines[self.current_line - context_lines:self.current_line])
        return RuleSyntaxError(f"{description}\n{context}\n{indicator}")

    def _verify_alias_name(self, name: str) -> None:
        """ Ensures an alias name doesn't conflict in any way that could cause
            confusion. A rule could still be defined with the name after the
            alias is defined, however that will result in a syntax error.
        """
        if TokenTypes.classify(name) != TokenTypes.IDENTIFIER:
            raise ValueError(f"invalid alias name {name}")
        if name in self.signature_names:
            raise ValueError(f"alias {name} duplicates a signature name")
        if name in self.rules_by_name:
            raise ValueError(f"alias {name} duplicates an existing rule name")
        if name in self.valid_categories:
            raise ValueError(f"alias {name} duplicates an existing rule category")

    def _consume(self, expected: TokenTypes) -> Token:
        if self.current_token is None:
            raise RuleSyntaxError(f"Unexpected end of rule, expected {expected}")
        self._consumed_tokens.append(self.current_token)
        if not self.current_token.aliased:
            self.current_line = self.current_token.line_number
            self.current_position = self.current_token.position
            error_message = "Expected %s but found %s (%s)"
        else:
            error_message = "Expected %s but found %s (%s) in alias"
        if self.current_token.type != expected:
            raise self._build_syntax_error(error_message % (expected, self.current_token.type, self.current_token),
                                           context_lines=5)
        consumed = self.current_token
        try:
            self.current_token = next(self.tokens)
        except StopIteration:
            self.current_token = None
            return consumed
        # if the token is an alias, substitute in the aliased tokens
        if (self.current_token.type == TokenTypes.IDENTIFIER
                and self.current_token.identifier in self.aliases):
            self.current_position = self.current_token.position
            self.current_line = self.current_token.line_number
            self.tokens = iter(self.aliases[self.current_token.identifier] + list(self.tokens))
            self.current_token = next(self.tokens)
        else:
            self.current_position = self.current_token.position
            self.current_line = self.current_token.line_number
        return consumed

    def _consume_int(self) -> int:
        return self._consume(TokenTypes.INT).value

    def _consume_identifier(self) -> str:
        return self._consume(TokenTypes.IDENTIFIER).identifier

    def _parse_alias(self) -> Tuple[str, List[Token]]:
        """ ALIAS = DEFINE_MARKER name:ID AS_MARKER tokens:TEXT
            The text is not strictly accurate, as they must be other
            valid non-text tokens.
        """
        self._consume(TokenTypes.DEFINE)
        if self.current_token and self.current_token.aliased:
            raise RuleSyntaxError("expected alias identifier but found existing alias")
        name = self._consume_identifier()
        self._consume(TokenTypes.AS)
        tokens = []
        while self.current_token and not self.current_token.type.is_a_rule_keyword():
            if self.current_token.type == TokenTypes.TEXT:
                raise ValueError(f"cannot use f{self.current_token} as replacement value in alias: f{name}")
            self.current_token.aliased = True
            tokens.append(self._consume(self.current_token.type))
        if not tokens:
            raise RuleSyntaxError(f"expected definition after '{str(TokenTypes.AS)}', but none found")
        return name, tokens

    def _parse_rule(self) -> DetectionRule:
        """ RULE = RULE_MARKER classification:ID CATEGORY_MARKER category:ID
                    [DESCRIPTION_MARKER:DESCRIPTION]
                    [EXAMPLE_MARKER:EXAMPLE [EXAMPLE_MARKER:EXAMPLE ...]]
                    CUTOFF_MARKER cutoff:INT NEIGHBOURHOOD_MARKER neighbourhood:INT
                    CONDITIONS_MARKER conditions:CONDITIONS
        """
        self._consume(TokenTypes.RULE)
        if self.current_token and self.current_token.aliased:
            raise RuleSyntaxError("aliases cannot be used for rule identifiers")
        rule_name = self._consume_identifier()
        if not self.current_token:
            raise RuleSyntaxError(f"expected {TokenTypes.CATEGORY} section after {TokenTypes.RULE}")
        description = ""
        self._consume(TokenTypes.CATEGORY)
        prev = TokenTypes.CATEGORY
        category = self._consume_identifier()
        if category not in self.valid_categories:
            valid_categories = ", ".join(self.valid_categories)
            raise RuleSyntaxError(f"Invalid category {category}, use one of {valid_categories}")
        if not self.current_token:
            raise RuleSyntaxError(f"expected {TokenTypes.DESCRIPTION}, {TokenTypes.EXAMPLE}, "
                                  f"{TokenTypes.SUPERIORS}, "
                                  "or {TokenTypes.CUTOFF} sections after {TokenTypes.CATEGORY}")
        if self.current_token.type == TokenTypes.DESCRIPTION:
            description = self._parse_description()
            prev = TokenTypes.DESCRIPTION
        examples: List["ExampleRecord"] = []
        references: list[Reference] = []
        while self.current_token.type in [TokenTypes.EXAMPLE, TokenTypes.REFERENCE]:
            prev = self.current_token.type
            if self.current_token.type == TokenTypes.EXAMPLE:
                example = self._parse_example()
                examples.append(example)
            elif self.current_token.type == TokenTypes.REFERENCE:
                references.append(self._parse_reference())
        related: List[str] = []
        if self.current_token.type == TokenTypes.RELATED:
            related = self._parse_related()
            prev = TokenTypes.RELATED
        if not self.current_token:
            raise RuleSyntaxError(f"expected {TokenTypes.SUPERIORS} or {TokenTypes.CUTOFF} sections after {prev}")
        superiors = None
        if self.current_token.type == TokenTypes.SUPERIORS:
            superiors = self._parse_superiors()
        self._consume(TokenTypes.CUTOFF)
        cutoff = self._consume_int() * 1000  # convert from kilobases
        self._consume(TokenTypes.NEIGHBOURHOOD)
        neighbourhood = self._consume_int() * 1000
        self._consume(TokenTypes.CONDITIONS)
        conditions = Conditions(False, self._parse_conditions())
        extenders = self._parse_extenders()

        if self.current_token is not None and self.current_token.type not in _STARTERS:
            raise self._build_syntax_error(f"Unexpected symbol {self.current_token.type}", context_lines=5)
        return DetectionRule(rule_name, category, cutoff, neighbourhood, conditions,
                             description=description, examples=examples, superiors=superiors, related=related,
                             extenders=extenders, references=references,
                             )

    def _parse_free_text(self, parent_keyword: TokenTypes,
                         *, mergeable_types: set[TokenTypes] = None) -> str:
        if mergeable_types is None:
            mergeable_types = set()

        mergeable_types.update({
            TokenTypes.GROUP_OPEN,
            TokenTypes.GROUP_CLOSE,
            TokenTypes.DOT,
            TokenTypes.COMMA,
        })

        tokens: list[Token] = []

        def check(token: Token | None) -> bool:
            if not token:
                return False
            if token.type.is_text_like() or token.type in mergeable_types:
                return True
            if token.type.is_a_rule_keyword():
                return not token.token_text.isupper()
            return False

        while check(self.current_token):
            assert self.current_token
            tokens.append(self.current_token)
            try:
                self.current_token = next(self.tokens)
            except StopIteration:
                raise RuleSyntaxError(f"Unexpected end of input in {parent_keyword} block")

        if not tokens:
            return ""

        previous_token = tokens[0]
        text_chunks = [tokens[0].token_text]
        previous_mergeable = previous_token.type in mergeable_types
        previous_end_position = previous_token.position + len(previous_token.token_text)
        for token in tokens[1:]:
            if token.type in mergeable_types or previous_mergeable:
                previous_mergeable = True
                if previous_end_position == token.position:
                    text_chunks[-1] += token.token_text
                    previous_end_position = token.position + len(token.token_text)
                    continue  # don't update previous token
                previous_end_position = token.position + len(token.token_text)
                text_chunks.append(token.token_text)
            elif previous_mergeable and previous_end_position == token.position - 1:
                text_chunks[-1] += token.token_text
                previous_end_position = token.position + len(token.token_text)
                continue  # don't update previous token
            else:
                text_chunks.append(token.token_text)
            previous_end_position = token.position + len(token.token_text)
            previous_token = token

        return " ".join(text_chunks)

    def _parse_description(self) -> str:
        """ DESCRIPTION = DESCRIPTION_MARKER description
        """
        self._consume(TokenTypes.DESCRIPTION)
        return self._parse_free_text(TokenTypes.DESCRIPTION)

    def _parse_example(self) -> "ExampleRecord":
        """ EXAMPLE = EXAMPLE_MARKER ID ID DOT INT INT-INT [compound_name:TEXT]"""
        self._consume(TokenTypes.EXAMPLE)
        database = self._consume_identifier()
        accession = self._consume_identifier()
        self._consume(TokenTypes.DOT)
        version = self._consume_int()
        range_str = self._consume(TokenTypes.TEXT).token_text
        parts = range_str.split("-")
        compound_name: Optional[str] = self._parse_free_text(TokenTypes.EXAMPLE) or None

        if len(parts) != 2:
            raise RuleSyntaxError(f"Invalid range in {TokenTypes.EXAMPLE}: {range_str}")

        try:
            start = int(parts[0])
        except ValueError:
            raise RuleSyntaxError(f"Invalid range start {parts[0]} in {TokenTypes.EXAMPLE}")

        try:
            end = int(parts[1])
        except ValueError:
            raise RuleSyntaxError(f"Invalid range end {parts[1]} in {TokenTypes.EXAMPLE}")

        return ExampleRecord(database, accession, version, start, end, compound_name)

    def _parse_reference(self) -> Reference:
        """ REFERENCE = REFERENCE_TYPE REFERENCE_IDENTIFIER comment:TEXT """
        self._consume(TokenTypes.REFERENCE)
        reference_type = self._consume(TokenTypes.IDENTIFIER)
        try:
            reference_source = ReferenceType[reference_type.token_text.upper()]
        except KeyError:
            raise RuleSyntaxError(f"Unknown reference type {reference_type.token_text}")

        reference_tokens = self._parse_until_whitespace()
        reference_text = "".join(token.token_text for token in reference_tokens)
        comment = self._parse_free_text(TokenTypes.REFERENCE)

        return Reference(reference_source, reference_text, comment)

    def _parse_related(self) -> List[str]:
        """ RELATED = RELATED_MARKER related:COMMA_SEPARATED_IDS
        """
        self._consume(TokenTypes.RELATED)
        return self._parse_comma_separated_ids()

    def _is_not(self) -> bool:
        """ [UNARY_OP]
        """
        negated = self.current_token is not None and self.current_token.type == TokenTypes.NOT
        if negated:
            self._consume(TokenTypes.NOT)
        return negated

    def _parse_ands(self, lvalue: Conditions, allow_cds: bool) -> AndCondition:
        """ CONDITION and CONDITION { and CONDITION}
            ^ lvalue being passed in
        """
        and_conditions: List[Union[Conditions, TokenTypes]] = [lvalue]
        and_conditions.append(self._consume(TokenTypes.AND).type)
        and_conditions.append(self._parse_single_condition(allow_cds))
        while self.current_token and self.current_token.type == TokenTypes.AND:
            and_conditions.append(self._consume(TokenTypes.AND).type)
            next_condition = self._parse_single_condition(allow_cds)
            and_conditions.append(next_condition)
        return AndCondition(and_conditions)

    def _parse_conditions(self, allow_cds: bool = True, is_group: bool = False) -> ConditionList:
        """    CONDITIONS = CONDITION {BINARY_OP CONDITIONS}*;
        """
        conditions: List[Union[Conditions, TokenTypes]] = []
        if self.current_token is None:
            raise self._build_syntax_error("Unexpected end of rule, expected conditions")
        lvalue = self._parse_single_condition(allow_cds)
        append_lvalue = True  # capture the lvalue if it's the only thing
        while self.current_token and self.current_token.type in [TokenTypes.AND,
                                                                 TokenTypes.OR]:
            if self.current_token.type == TokenTypes.AND:
                conditions.append(self._parse_ands(lvalue, allow_cds))
                append_lvalue = False
            else:
                if append_lvalue:
                    conditions.append(lvalue)
                self._consume(TokenTypes.OR)
                conditions.append(TokenTypes.OR)
                lvalue = self._parse_single_condition(allow_cds)
                append_lvalue = True
        if append_lvalue:
            conditions.append(lvalue)

        if is_group:
            if self.current_token is None:
                raise self._build_syntax_error("Unexpected end of rule, expected ')'")
            if self.current_token.type != TokenTypes.GROUP_CLOSE:
                raise self._build_syntax_error(f"Expected the end of a group, found {self.current_token}")
        elif self.current_token and self.current_token.type in [TokenTypes.RULE, TokenTypes.DEFINE]:
            # this rule has ended since another is beginning
            return conditions
        elif self.current_token is not None and self.current_token.type != TokenTypes.EXTENDERS:
            raise self._build_syntax_error(f"Unexpected symbol, found {self.current_token.token_text}")
        return conditions

    def _parse_single_condition(self, allow_cds: bool) -> Conditions:
        """
            CONDITION = [UNARY_OP] ( ID | CONDITION_GROUP | MINIMUM | CDS );
            or we're in a CDS (i.e. allow_cds == False)
            CDS_CONDITION = [UNARY_OP] ID {BINARY_OP CDS_CONDITION}*;

        """
        negated = self._is_not()
        if self.current_token is None:
            raise RuleSyntaxError("Rules cannot end in not")
        if self.current_token.type == TokenTypes.GROUP_OPEN:
            return Conditions(negated, self._parse_group(allow_cds))
        if allow_cds and self.current_token.type == TokenTypes.MINIMUM:
            return self._parse_minimum(negated=negated)
        if allow_cds and self.current_token.type == TokenTypes.REPEATABLE:
            return self._parse_repeatable(negated=negated)
        if allow_cds and self.current_token.type == TokenTypes.CDS:
            return CDSCondition(negated, self._parse_cds())
        if self.current_token.type == TokenTypes.SCORE:
            return self._parse_score(negated=negated)
        return SingleCondition(negated, self._consume_identifier())

    def _parse_score(self, negated: bool = False) -> ScoreCondition:
        """
            SCORE = minscore GROUP_OPEN ID COMMA INT GROUP_CLOSE
            e.g. minscore(trsC, 150)
        """
        self._consume(TokenTypes.SCORE)
        self._consume(TokenTypes.GROUP_OPEN)
        ident = self._consume_identifier()
        assert isinstance(ident, str)
        self._consume(TokenTypes.COMMA)
        score = self._consume_int()
        assert isinstance(score, int)
        self._consume(TokenTypes.GROUP_CLOSE)
        return ScoreCondition(negated, ident, score)

    def _parse_cds(self) -> ConditionList:
        """
            CDS = GROUP_OPEN CDS_CONDITION GROUP_CLOSE;
        """
        cds_token = self.current_token
        assert cds_token and cds_token.type == TokenTypes.CDS
        self._consume(TokenTypes.CDS)
        self._consume(TokenTypes.GROUP_OPEN)
        conditions = self._parse_conditions(allow_cds=False, is_group=True)
        if not conditions:
            raise self._build_syntax_error("cds conditions must have contents:", token=cds_token)
        if len(conditions) == 1 and isinstance(conditions[0], SingleCondition):
            raise self._build_syntax_error("cds conditions must contain more than a single identifier")
        self._consume(TokenTypes.GROUP_CLOSE)
        return conditions

    def _parse_extenders(self) -> Union[CDSCondition, SingleCondition, None]:
        """ EXTENDERS_MARKER condition:(ID | CDS_CONDITION)
        """
        extenders: Union[CDSCondition, SingleCondition, None] = None
        if not self.current_token or self.current_token.type != TokenTypes.EXTENDERS:
            return extenders
        self._consume(TokenTypes.EXTENDERS)
        if not self.current_token:
            raise self._build_syntax_error(f"unexpected end of input after '{TokenTypes.EXTENDERS}'")
        if self.current_token.type == TokenTypes.CDS:
            extenders = CDSCondition(False, self._parse_cds())
        elif self.current_token.type == TokenTypes.IDENTIFIER:
            single = self._parse_single_condition(allow_cds=False)
            assert isinstance(single, SingleCondition)
            extenders = single
            if self.current_token and self.current_token.type not in _STARTERS:
                raise self._build_syntax_error(
                    f"expected '{TokenTypes.CDS}'"
                    f" or single identifier after '{TokenTypes.EXTENDERS}'"
                )
        else:
            raise self._build_syntax_error(
                f"expected '{TokenTypes.CDS}'"
                f" or single identifier after '{TokenTypes.EXTENDERS}'"
            )
        return extenders

    def _parse_group(self, allow_cds: bool) -> ConditionList:
        """
            CONDITION_GROUP = GROUP_OPEN CONDITIONS GROUP_CLOSE;
        """
        self._consume(TokenTypes.GROUP_OPEN)
        conditions = self._parse_conditions(allow_cds, is_group=True)
        self._consume(TokenTypes.GROUP_CLOSE)
        return conditions

    def _parse_option_collection(self) -> tuple[int, list[str]]:
        """
            OPTION_GROUP = GROUP_OPEN
                             INT:count COMMA
                             LIST
                           GROUP_CLOSE;
        """
        self._consume(TokenTypes.GROUP_OPEN)
        count = self._consume_int()
        self._consume(TokenTypes.COMMA)
        options = self._parse_list()
        self._consume(TokenTypes.GROUP_CLOSE)
        if count < 0:
            raise self._build_syntax_error("group count must be greater than zero")
        return count, options

    def _parse_minimum(self, negated: bool = False) -> MinimumCondition:
        """
            MINIMUM = MINIMUM_LABEL GROUP_CONDITION;
        """
        initial_token = self.current_token
        assert initial_token and initial_token.type == TokenTypes.MINIMUM
        self._consume(TokenTypes.MINIMUM)
        count, options = self._parse_option_collection()
        return MinimumCondition(negated, count, options)

    def _parse_repeatable(self, negated: bool = False) -> RepeatableMinimumCondition:
        """
            REPEATABLE = REPEATABLE_LABEL GROUP_CONDITION;
        """
        initial_token = self.current_token
        assert initial_token and initial_token.type == TokenTypes.REPEATABLE
        self._consume(TokenTypes.REPEATABLE)
        count, options = self._parse_option_collection()
        return RepeatableMinimumCondition(negated, count, options)

    def _parse_list(self) -> List[str]:
        """
            LIST = LIST_OPEN contents:COMMA_SEPARATED_IDS LIST_CLOSE;
        """
        self._consume(TokenTypes.LIST_OPEN)
        contents = self._parse_comma_separated_ids()
        self._consume(TokenTypes.LIST_CLOSE)
        return contents

    def _parse_comma_separated_ids(self) -> List[str]:
        """
            COMMA_SEPARATED_IDS = ID {COMMA ID}*;
        """
        contents = [self._consume_identifier()]
        while self.current_token and self.current_token.type == TokenTypes.COMMA:
            self._consume(TokenTypes.COMMA)
            contents.append(self._consume_identifier())
        return contents

    def _parse_superiors(self) -> List[str]:
        """
            SUPERIORS = SUPERIORS_MARKER COMMA_SEPARATED_IDS
        """
        self._consume(TokenTypes.SUPERIORS)
        superiors = self._parse_comma_separated_ids()
        if len(superiors) != len(set(superiors)):
            raise ValueError("A rule's superiors cannot contain duplicates")

        transitive_superiors = set()
        for name in superiors:
            if name not in self.rules_by_name:
                raise ValueError(f"A rule's superior must already be defined. Unknown rule name: {name}")
            # all prior rules had to have defined superiors, so this rule can't
            # cause any cycles with the superiors and it's safe to fetch parents
            parent_superiors = self.rules_by_name[name].superiors
            if parent_superiors:
                transitive_superiors.update(parent_superiors)
        return sorted(set(superiors).union(transitive_superiors))

    def _parse_until_whitespace(self) -> list[Token]:
        if not self.current_token:
            return []

        tokens = [self.current_token]
        end_position = self.current_token.position + len(self.current_token.token_text)
        self.current_token = next(self.tokens)
        while self.current_token and self.current_token.position == end_position:
            tokens.append(self.current_token)
            end_position = self.current_token.position + len(self.current_token.token_text)
            self.current_token = next(self.tokens)
        return tokens


def is_legal_identifier(identifier: str) -> bool:
    """ Returns true if the identifier matches the form:
        {[a-zA-Z0-9_-]}*[a-zA-Z]{[a-zA-Z0-9_-]}*
    """
    if not any(i.isalpha() for i in identifier):
        return False
    for char in identifier:
        if not (char.isalpha() or char.isdigit() or char in ['_', '-']):
            return False
    # for now, keep cluster reserved to avoid confusion with previous system
    if identifier == "cluster":
        return False
    # to avoid confusion with minscore
    if identifier == "score":
        return False
    # keywords
    return True


def find_condition_identifiers(tokens: List[Token]) -> Set[str]:
    """ Finds and returns all identifiers within a condition or extenders section"""
    identifiers = set()
    in_conditions = False
    for token in list(tokens):
        if token.type in (TokenTypes.CONDITIONS, TokenTypes.EXTENDERS):
            in_conditions = True
        elif token.type.is_a_rule_keyword():
            in_conditions = False
        elif in_conditions and token.type == TokenTypes.IDENTIFIER:
            identifiers.add(token.identifier)
    return identifiers
