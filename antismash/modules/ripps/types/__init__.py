# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" All supported RiPP types """

import importlib
import pkgutil
from collections.abc import Iterable
from types import ModuleType

from ._base import (
    AlternativeView,
    AnchorInfo,
    CandidateConstraints,
    CleavageAnchor,
    CleavageRule,
    ContextScoring,
    CoreFinder,
    DynamicRequirement,
    Hit,
    LeaderTail,
    MultiCore,
    NoCore,
    ProfileRequirement,
    RegexRequirement,
    Requirement,
    RiPPType,
    Scoring,
    Target,
    _prefixed,  # pylint: disable=unused-import  # noqa: F401
)
from ._product import (
    DomainDistance,
    GenomicContext,
    Product,
    ProductModel,
)

__all__ = [
    "AlternativeView",
    "AnchorInfo",
    "CandidateConstraints",
    "CleavageAnchor",
    "CleavageRule",
    "ContextScoring",
    "CoreFinder",
    "DomainDistance",
    "DynamicRequirement",
    "GenomicContext",
    "Hit",
    "LeaderTail",
    "MultiCore",
    "NoCore",
    "Product",
    "ProductModel",
    "ProfileRequirement",
    "RegexRequirement",
    "Requirement",
    "RiPPType",
    "Scoring",
    "Target",
]


def _find_type_modules() -> list[ModuleType]:
    """ Find all modules containing RiPPType instances. """
    modules: list[ModuleType] = []
    for info in pkgutil.iter_modules(__path__):
        # ignore packages or modules starting with _
        if info.ispkg or info.name.startswith("_"):
            continue
        modules.append(importlib.import_module(
            f"{__name__}.{info.name}"
        ))
    return modules


def collect_types(modules: Iterable[ModuleType]) -> dict[str, RiPPType]:
    """ Collect all RiPPType instances from the given modules. """
    errors: list[str] = []
    types: dict[str, RiPPType] = {}
    products: dict[str, RiPPType] = {}
    requirements: dict[str, Requirement] = {}

    for module in modules:
        found_type = False
        for var in vars(module).values():
            if not isinstance(var, RiPPType):
                continue

            found_type = True
            if var.name not in types:
                types[var.name] = var
                errors += _extract_products(products, var)
                errors += _extract_requirements(requirements, var)
                continue

            # it's only an error if the name is reused for a new instance
            if types[var.name] is not var:
                errors.append(
                    f"Duplicate RiPPType name: {var.name} in "
                    f"{module.__name__}"
                )
        if not found_type:
            errors.append(
                f"Module {module.__name__} does not contain any RiPPType instances"
            )

    if errors:
        raise ValueError(
            "Errors while collecting RiPPType instances:\n"
            + "\n".join(errors)
        )

    # keep the module order deterministic
    return dict(sorted(types.items()))


def _extract_products(products: dict[str, RiPPType], var: RiPPType) -> list[str]:
    errors: list[str] = []
    for product in var.products:
        if product in products:
            errors.append(
                f"Duplicate product {product} in {var.name}"
                f" and {products[product].name}"
            )
            continue
        products[product] = var
    return errors


def _extract_requirements(requirements: dict[str, Requirement], var: RiPPType) -> list[str]:
    errors: list[str] = []
    for requirement in var.get_all_requirements():
        if requirement.id in requirements and \
                requirements[requirement.id] != requirement:
            errors.append(
                f"Duplicate requirement {requirement.id} in {var.name}"
            )
            continue
        requirements[requirement.id] = requirement
    return errors


ALL_RIPPS: dict[str, RiPPType] = collect_types(_find_type_modules())


def get_all_products(ripp_types: Iterable[RiPPType]) -> set[str]:
    """ Get all products from the given RiPP types. """
    products: set[str] = set()
    for ripp_type in ripp_types:
        products.update(ripp_type.products)
    return products
