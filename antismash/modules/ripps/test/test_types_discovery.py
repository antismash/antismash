# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

from pathlib import Path
from types import ModuleType
import unittest
from unittest.mock import patch

from antismash.modules.ripps import types
from antismash.modules.ripps.types import _base as base

from .test_types_base import make_regex, make_type


def make_module(name: str, **attributes) -> ModuleType:
    module = ModuleType(f"fake_types.{name}")
    for key, value in attributes.items():
        setattr(module, key, value)
    return module


def make_named_type(name: str, **overrides) -> base.RiPPType:
    """ Builds a valid type whose name, products and requirement IDs don't
        clash with those of other types built by this function
    """
    fields = {
        "name": name,
        "products": frozenset({f"{name}-product"}),
        "requirements": (make_regex(id_=f"{name}-re"),),
    }
    fields.update(overrides)
    return make_type(**fields)


class TestCollectTypes(unittest.TestCase):
    def test_no_modules(self):
        assert types.collect_types([]) == {}

    def test_single(self):
        ripp_type = make_named_type("alpha")
        result = types.collect_types([make_module("alpha", ALPHA=ripp_type)])
        assert result == {"alpha": ripp_type}
        assert result["alpha"] is ripp_type

    def test_multiple_types_in_one_module(self):
        alpha = make_named_type("alpha")
        beta = make_named_type("beta")
        result = types.collect_types([make_module("both", ALPHA=alpha, BETA=beta)])
        assert result == {"alpha": alpha, "beta": beta}

    def test_keyed_by_type_name_not_variable_name(self):
        ripp_type = make_named_type("alpha")
        result = types.collect_types([make_module("mod", SOMETHING_ELSE=ripp_type)])
        assert list(result) == ["alpha"]

    def test_sorted_regardless_of_module_order(self):
        for module_order in [(0, 1, 2), (2, 1, 0), (1, 2, 0)]:
            with self.subTest(module_order=module_order):
                modules = [
                    make_module("c", TYPE=make_named_type("gamma")),
                    make_module("a", TYPE=make_named_type("alpha")),
                    make_module("b", TYPE=make_named_type("beta")),
                ]
                result = types.collect_types([modules[i] for i in module_order])
                assert list(result) == ["alpha", "beta", "gamma"]

    def test_other_attributes_ignored(self):
        ripp_type = make_named_type("alpha")
        module = make_module(
            "alpha",
            ALPHA=ripp_type,
            REQUIREMENT=make_regex(id_="unrelated"),
            CONSTANT=5,
            helper=lambda: None,
            Path=Path,
        )
        assert types.collect_types([module]) == {"alpha": ripp_type}

    def test_module_without_types(self):
        module = make_module("empty", CONSTANT=5)
        with self.assertRaisesRegex(ValueError, "empty"):
            types.collect_types([make_module("alpha", ALPHA=make_named_type("alpha")), module])

    def test_same_instance_in_multiple_modules(self):
        # e.g. one type module importing a type from another to share it
        for importer_first in [True, False]:
            with self.subTest(importer_first=importer_first):
                shared = make_named_type("alpha")
                definer = make_module("definer", ALPHA=shared)
                importer = make_module("importer", ALPHA=shared, BETA=make_named_type("beta"))
                modules = [importer, definer] if importer_first else [definer, importer]
                result = types.collect_types(modules)
                assert result["alpha"] is shared
                assert list(result) == ["alpha", "beta"]

    def test_same_instance_twice_in_one_module(self):
        ripp_type = make_named_type("alpha")
        module = make_module("alpha", ALPHA=ripp_type, ALIAS=ripp_type)
        assert types.collect_types([module]) == {"alpha": ripp_type}

    def test_duplicate_name_different_instances(self):
        first = make_module("first", TYPE=make_named_type("alpha"))
        second = make_module("second", TYPE=make_named_type("alpha", description="different"))
        with self.assertRaisesRegex(ValueError, "alpha"):
            types.collect_types([first, second])

    def test_duplicate_name_equal_instances(self):
        # two separately built types with the same name are still a clash,
        # even if they happen to be identical
        first = make_module("first", TYPE=make_named_type("alpha"))
        second = make_module("second", TYPE=make_named_type("alpha"))
        with self.assertRaisesRegex(ValueError, "alpha"):
            types.collect_types([first, second])

    def test_duplicate_product(self):
        alpha = make_named_type("alpha", products=frozenset({"shared-rule"}))
        beta = make_named_type("beta", products=frozenset({"shared-rule", "beta-rule"}))
        modules = [make_module("alpha", TYPE=alpha), make_module("beta", TYPE=beta)]
        with self.assertRaisesRegex(ValueError, "shared-rule"):
            types.collect_types(modules)

    def test_shared_requirement_instance(self):
        shared = make_regex(id_="shared-re")
        alpha = make_named_type("alpha", requirements=(shared, make_regex(id_="alpha-re")))
        beta = make_named_type("beta", requirements=(shared, make_regex(id_="beta-re")))
        modules = [make_module("alpha", TYPE=alpha), make_module("beta", TYPE=beta)]
        assert list(types.collect_types(modules)) == ["alpha", "beta"]

    def test_shared_requirement_id_equal(self):
        # the same ID has to mean the same requirement, not the same object
        alpha = make_named_type("alpha", requirements=(make_regex(id_="shared-re"), make_regex(id_="alpha-re")))
        beta = make_named_type("beta", requirements=(make_regex(id_="shared-re"), make_regex(id_="beta-re")))
        modules = [make_module("alpha", TYPE=alpha), make_module("beta", TYPE=beta)]
        assert list(types.collect_types(modules)) == ["alpha", "beta"]

    def test_shared_requirement_id_different(self):
        alpha = make_named_type("alpha", requirements=(make_regex(id_="shared-re", pattern="AAA"),))
        beta = make_named_type("beta", requirements=(make_regex(id_="shared-re", pattern="CCC"),))
        modules = [make_module("alpha", TYPE=alpha), make_module("beta", TYPE=beta)]
        with self.assertRaisesRegex(ValueError, "shared-re"):
            types.collect_types(modules)

    def test_requirement_id_clash_via_core_finder(self):
        # requirements only used for finding cores share the same ID space
        alpha = make_named_type("alpha", requirements=(make_regex(id_="motif"),))
        beta = make_named_type("beta", core=base.LeaderTail(
            leader=(base.CleavageRule(make_regex(id_="motif", pattern="GG", score=0.)),),
        ))
        modules = [make_module("alpha", TYPE=alpha), make_module("beta", TYPE=beta)]
        with self.assertRaisesRegex(ValueError, "motif"):
            types.collect_types(modules)

    def test_all_errors_reported_together(self):
        modules = [
            make_module("first", TYPE=make_named_type("alpha", products=frozenset({"shared-rule"}))),
            make_module("second", TYPE=make_named_type("alpha", description="different")),
            make_module("third", TYPE=make_named_type("beta", products=frozenset({"shared-rule"}))),
            make_module("no_types"),
        ]
        with self.assertRaises(ValueError) as error:
            types.collect_types(modules)
        message = str(error.exception)
        for expected in ["alpha", "shared-rule", "no_types"]:
            assert expected in message

    def test_does_not_prepare_data(self):
        # validation can need data files, so it's left to prerequisite checks
        # instead of failing on import
        missing = base.ProfileRequirement("missing", Path("/non/existent.hmm"), threshold=10., score=1.)
        with patch.object(types.RiPPType, "prepare_data", side_effect=RuntimeError):
            ripp_type = make_named_type("alpha", requirements=(missing,))
            assert types.collect_types([make_module("alpha", TYPE=ripp_type)]) == {"alpha": ripp_type}


class TestAllRiPPs(unittest.TestCase):
    def test_all_types_keyed_by_name(self):
        for name, ripp_type in types.ALL_RIPPS.items():
            assert isinstance(ripp_type, base.RiPPType)
            assert ripp_type.name == name

    def test_sorted(self):
        assert list(types.ALL_RIPPS) == sorted(types.ALL_RIPPS)
