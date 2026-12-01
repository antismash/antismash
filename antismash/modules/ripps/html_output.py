# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Manages HTML construction for the RiPP module
"""

import dataclasses
from dataclasses import dataclass, field
from typing import Self, assert_never

from antismash.common import comparippson, path
from antismash.common.html_renderer import (
    FileTemplate,
    HTMLSections,
    Markup,
    spanned_sequence,
)
from antismash.common.layers import OptionsLayer, RecordLayer, RegionLayer
from antismash.common.secmet.features.region.structures import Region
from antismash.common.secmet.qualifiers.prepeptide_qualifiers import DetailValue
from antismash.modules.ripps.cleavage import SegmentKind
from antismash.modules.ripps.results import Precursor, RiPPResults
from antismash.modules.ripps.types import (
    ALL_RIPPS,
    AlternativeView,
    Product,
    RiPPType,
    get_all_products,
)

TAB_NAME = "RiPPs"


def will_handle(products: list[str], _product_categories: set[str]) -> bool:
    """ Returns true if any of the products matches any of ALL_RIPPS' products """
    return set(products).intersection(get_all_products(ALL_RIPPS.values())) != set()


@dataclass(frozen=True)
class CoreView:
    """ A single core segment of a precursor, for display.
        Rejected cores have neither a product nor a CompaRiPPson query.
    """
    sequence: str
    product: Product | None = None
    query: str | None = None
    spacer_after: str = ""

    @property
    def rejected(self) -> bool:
        """ Whether the core was rejected by the type's product model """
        return self.product is None


@dataclass(frozen=True)
class PrecursorView:
    """ The displayed sequences of a precursor """
    precursor: Precursor
    leader: str
    cores: tuple[CoreView, ...]
    tail: str

    @property
    def name(self) -> str:
        """ The name of the precursor's CDS """
        return self.precursor.cds.get_name()

    @property
    def group_key(self) -> tuple:
        """ Precursors with the same key are displayed together.
            Precursors without cores are never grouped.
        """
        if not self.cores:
            return ("no core", self.name)
        return (
            tuple((core.sequence, core.rejected, core.spacer_after) for core in self.cores),
            self.tail,
        )

    @classmethod
    def from_precursor(cls, precursor: Precursor) -> Self:
        """ Builds the view from a precursor """
        translation = precursor.cds.translation
        named = {core.segment: core for core in precursor.get_named_cores()}
        leader = tail = ""
        cores: list[CoreView] = []
        for segment in precursor.segments:
            sequence = translation[segment.start:segment.end]
            match segment.kind:
                case SegmentKind.LEADER:
                    leader = sequence
                case SegmentKind.TAIL:
                    tail = sequence
                case SegmentKind.CORE:
                    core = named.get(segment)
                    if core is None:
                        cores.append(CoreView(sequence))
                    else:
                        cores.append(CoreView(sequence, core.product, core.name))
                case SegmentKind.SPACER:
                    assert cores, "spacer before the first core"
                    cores[-1] = dataclasses.replace(cores[-1], spacer_after=sequence)
                case _:
                    assert_never(segment.kind)
        return cls(precursor, leader, tuple(cores), tail)


@dataclass
class PrecursorGroup:
    """ Precursors of a single type sharing the same cores and tail """
    views: list[PrecursorView] = field(default_factory=list)

    @property
    def first(self) -> PrecursorView:
        """ The precursor used for the information shared by the group """
        return self.views[0]

    @property
    def labelled_queries(self) -> list[tuple[str, str | None]]:
        """ The CompaRiPPson query names for the group, each paired with a label
            distinguishing the core if the precursor has multiple cores
        """
        if not self.first.cores:
            return [(self.first.name, None)]
        multiple = len(self.first.cores) > 1
        return [
            (core.query, f"core {i}" if multiple else None)
            for i, core in enumerate(self.first.cores, start=1)
            if core.query and not core.rejected
        ]


@dataclass(frozen=True)
class LegendEntry:
    """ A single legend line """
    css_class: str
    text: str
    label: str


@dataclass
class TypeSection:
    """ All precursor groups of a single type within a region """
    ripp_type: RiPPType
    groups: list[PrecursorGroup] = field(default_factory=list)

    def _css_class(self, residue: str) -> str:
        return f"ripp-{self.ripp_type.name}-{residue.lower()}"

    @property
    def class_mapping(self) -> dict[str, str]:
        """ A mapping of residue to the CSS class used to colour it """
        return {res.residue: self._css_class(res.residue)
                for res in self.ripp_type.display.coloured_residues}

    @property
    def css(self) -> str:
        """ The CSS rules for the type's coloured residues """
        return "\n".join(
            f".{self._css_class(res.residue)} {{ font-weight: bold; color: {res.colour}; }}"
            for res in self.ripp_type.display.coloured_residues
        )

    @property
    def alternative_views(self) -> tuple[AlternativeView, ...]:
        """ The extra views to display for each accepted core """
        return self.ripp_type.display.alternative_views

    @property
    def views(self) -> list[PrecursorView]:
        """ All precursor views of the type, ordered by location. """
        to_sort: list[PrecursorView] = [
            view for group in self.groups for view in group.views
        ]
        return sorted(
            to_sort, key=lambda v: (v.precursor.cds.location.start, v.precursor.cds.get_name()))

    @property
    def legend(self) -> list[LegendEntry]:
        """ The legend entries for coloured residues and substitutions """
        mapping = self.class_mapping
        entries = [LegendEntry(mapping[res.residue], res.residue, res.label)
                   for res in self.ripp_type.display.coloured_residues]
        seen = set()
        for view in self.alternative_views:
            for sub in view.substitutions:
                if (sub.residue, sub.display) not in seen:
                    seen.add((sub.residue, sub.display))
                    entries.append(
                        LegendEntry(mapping.get(sub.residue, ""), sub.display, sub.label)
                    )
        return entries

    def render(self, sequence: str, view: AlternativeView | None = None) -> Markup:
        """ Renders a sequence in the type's colours, with the substitutions
            of the given alternative view, if any
        """
        substitutions = {}
        if view is not None:
            substitutions = {sub.residue: sub.display for sub in view.substitutions}
        return spanned_sequence(sequence, self.class_mapping, substitutions=substitutions)


def build_sections(precursors: list[Precursor]) -> list[TypeSection]:
    """ Groups precursors by type, in ALL_RIPPS order, and within each type
        by identical cores and tails, ordered by location
    """
    by_type: dict[str, dict[tuple, PrecursorGroup]] = {}
    for precursor in sorted(precursors, key=lambda p: (p.cds.location.start, p.cds.get_name())):
        view = PrecursorView.from_precursor(precursor)
        groups = by_type.setdefault(precursor.ripp_type.name, {})
        groups.setdefault(view.group_key, PrecursorGroup()).views.append(view)

    sections = []
    for name, ripp_type in ALL_RIPPS.items():
        if name in by_type:
            sections.append(TypeSection(ripp_type, list(by_type[name].values())))
    return sections


def generate_html(region_layer: RegionLayer, results: RiPPResults,
                  _record_layer: RecordLayer, _options_layer: OptionsLayer) -> HTMLSections:
    """ Generate HTML output for the RiPP module. """
    html = HTMLSections("ripps")
    sections = build_sections(_get_precursors_for_region(results, region_layer.region_feature))

    comparison = results.comparippson_results
    detail_tooltip = Markup(
        "Shows the predicted precursor peptides of all RiPP types in the region, with the "
        "leader, core, and tail, where these could be predicted. Precursors of the same type "
        "with identical cores and tails are shown together.<br>"
        f"{comparippson.get_tooltip_text()}")
    template = FileTemplate(path.get_full_path(__file__, "templates", "details.html"))
    html.add_detail_section(TAB_NAME, template.render(sections=sections,
                                                      tooltip=detail_tooltip,
                                                      comparippson=comparison))
    side_tooltip = ("Lists the predicted precursor peptides in the region, with the prediction "
                    "score, the masses of the predicted core, and any type-specific details.")
    template = FileTemplate(path.get_full_path(__file__, "templates", "sidepanel.html"))
    side_views = sorted((view for section in sections for view in section.views),
        key=lambda v: (v.precursor.cds.location.start, v.precursor.cds.get_name()))
    html.add_sidepanel_section(TAB_NAME, template.render(views=side_views, tooltip=side_tooltip,
                                                         detail_name=format_detail_name,
                                                         detail_value=format_detail_value))
    return html


def format_detail_name(key: str) -> str:
    """ Converts a RiPP detail name into a label for display """
    text = key.replace("_", " ")
    return text[0].upper() + text[1:]


def format_detail_value(value: DetailValue) -> str:
    """ Converts a RiPP detail value into text for display """
    if isinstance(value, list):
        return ", ".join(format_detail_value(item) for item in value)
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, float):
        return f"{value:.2f}"
    return str(value)


def _get_precursors_for_region(results: RiPPResults, region: Region) -> list[Precursor]:
    numbers = {pc.get_protocluster_number() for pc in region.get_unique_protoclusters()}
    return [p for p in results.precursors
            if any(pc.get_protocluster_number() in numbers for pc in p.protoclusters)]
