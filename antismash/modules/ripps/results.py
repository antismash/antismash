# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Results for RiPP precursor peptide prediction """

from __future__ import annotations

import logging
from collections.abc import Iterable
from dataclasses import dataclass, field
from typing import Any

from antismash.common import all_orfs
from antismash.common.comparippson.analysis import MultiDBResults
from antismash.common.module_results import ModuleResults
from antismash.common.secmet.features.cds_feature import CDSFeature
from antismash.common.secmet.features.prepeptide import PrepeptideCore
from antismash.common.secmet.features.protocluster import Protocluster
from antismash.common.secmet.locations import FeatureLocation, location_from_string
from antismash.common.secmet.qualifiers.gene_functions import GeneFunction
from antismash.common.secmet.qualifiers.prepeptide_qualifiers import RiPPAnnotation
from antismash.common.secmet.record import Record
from antismash.modules.ripps.cleavage import Segment, SegmentKind
from antismash.modules.ripps.scoring import Score
from antismash.modules.ripps.types import ALL_RIPPS, Product, RiPPType


@dataclass(frozen=True)
class Core:
    """ A predicted precursor peptide core with predicted properties of its mature product.

        Attributes:
            segment: The segment of the core in the precursor peptide sequence.
            sequence: The amino acid sequence of the core.
            product: The predicted product of the core.
    """
    segment: Segment
    sequence: str
    product: Product


@dataclass(frozen=True)
class NamedCore(Core):
    """ A Core with an associated name.

        Both PrepeptideCore generation and CompaRiPPson need these.

        Attributes:
            name: The name of the core, typically derived from the precursor peptide and RiPP type.
    """
    name: str


@dataclass(frozen=True)
class Precursor:
    """ A predicted precursor peptide. """
    cds: CDSFeature
    ripp_type: RiPPType
    protoclusters: tuple[Protocluster, ...]
    segments: tuple[Segment, ...]
    cores: tuple[Core, ...]
    score: Score
    new_orf: bool = field(default=False, kw_only=True)

    @property
    def prepeptide_cores(self) -> list[PrepeptideCore]:
        """ Get the PrepeptideCore CDS motifs for this precursor. """
        prepeptides: list[PrepeptideCore] = []
        for core in self.get_named_cores():
            start, end = core.segment.start, core.segment.end
            prepeptides.append(PrepeptideCore(
                self.cds.get_sub_location_from_protein_coordinates(start, end),
                name=core.name,
                locus_tag=self.cds.get_name(),
                protein_location=FeatureLocation(start, end),
                peptide_class=self.ripp_type.name,
                core=core.sequence,
                tool="ripps",
                peptide_subclass=core.product.subclass,
                score=self.score.total,
                monoisotopic_mass=core.product.masses.monoisotopic,
                molecular_weight=core.product.masses.average,
                alternative_weights=list(core.product.masses.alternatives),
                details=dict(core.product.details),
            ))

        return prepeptides

    @property
    def ripp_annotation(self) -> RiPPAnnotation:
        """ Get the annotation of the non-core parts of the precursor, for the CDS feature. """
        return RiPPAnnotation.from_cores(
            self.ripp_type.name,
            self.score.total,
            self.cds.translation,
            [(core.segment.start, core.segment.end) for core in self.cores],
        )

    def get_named_cores(self) -> list[NamedCore]:
        """ Get labels for all core segments.

            Both the PrepeptideCore feature generation and CompaRiPPson need this.
        """
        named_cores: list[NamedCore] = []

        core_segments = [seg for seg in self.segments if seg.kind == SegmentKind.CORE]
        name = f"{self.cds.get_name()}_{self.ripp_type.name}"
        for core in self.cores:
            label = name
            if len(core_segments) > 1:
                label += f"_core{core_segments.index(core.segment) + 1:02d}"

            named_cores.append(NamedCore(
                segment=core.segment,
                sequence=core.sequence,
                product=core.product,
                name=label,
            ))
        return named_cores

    @staticmethod
    def from_json(json: dict[str, Any], record: Record) -> Precursor | None:
        """ Create a Precursor object from JSON data. """
        ripp_type = ALL_RIPPS.get(json["ripp_type"])
        if not ripp_type:
            logging.warning("Discarding precursor, unknown RiPP type: %s", json["ripp_type"])
            return None

        cds = record.get_cds_by_name(json["cds_id"])
        protoclusters = tuple(record.get_protocluster(pc_id) for pc_id in json["protocluster_ids"])
        segments = tuple(Segment.from_json(seg_json) for seg_json in json["segments"])
        cores = tuple(Core(
            segment=Segment.from_json(core_json["segment"]),
            sequence=core_json["sequence"],
            product=Product.from_json(core_json["product"]),
        ) for core_json in json["cores"])
        score = Score.from_json(json["score"])
        new_orf = json.get("new_orf", False)
        return Precursor(cds, ripp_type, protoclusters, segments, cores, score, new_orf=new_orf)

    def to_json(self) -> dict[str, Any]:
        """ Convert the Precursor object to JSON data. """
        return {
            "cds_id": self.cds.get_name(),
            "ripp_type": self.ripp_type.name,
            "protocluster_ids": [pc.get_protocluster_number() for pc in self.protoclusters],
            "segments": [seg.to_json() for seg in self.segments],
            "cores": [
                {
                    "segment": core.segment.to_json(),
                    "sequence": core.sequence,
                    "product": core.product.to_json(),
                } for core in self.cores
            ],
            "score": self.score.to_json(),
            "new_orf": self.new_orf,
        }


class RiPPResults(ModuleResults):
    """ Results for RiPP precursor peptide prediction """
    schema_version = 1
    __slots__ = ("_new_cds_features_by_type", "comparippson_results", "precursors", "ripp_types")

    def __init__(
            self,
            record_id: str,
            precursors: list[Precursor],
            comparippson_results: MultiDBResults | None = None,
            *,
            ripp_types: frozenset[str] | None = None,
    ) -> None:
        super().__init__(record_id)
        self.precursors = precursors
        self.ripp_types = ripp_types if ripp_types is not None else frozenset(ALL_RIPPS.keys())
        self._new_cds_features_by_type: dict[str, list[CDSFeature]] = {
            ripp_type: [] for ripp_type in self.ripp_types
        }
        for precursor in self.precursors:
            if precursor.new_orf:
                self._new_cds_features_by_type[precursor.ripp_type.name].append(precursor.cds)
        self.comparippson_results = comparippson_results

    @staticmethod
    def from_json(json: dict[str, Any], record: Record) -> RiPPResults | None:
        """ Create a RiPPResults object from JSON data. """
        assert "record_id" in json
        if json["record_id"] != record.id:
            logging.warning("Discarding RiPP results, record ID mismatch")
            return None

        if json.get("schema_version") != RiPPResults.schema_version:
            logging.warning("Discarding RiPP results, schema version mismatch")
            return None

        result_ripp_types: frozenset[str] = frozenset(json.get("ripp_types", []))

        new_cds_features = json.get("new_cds_features", {})
        existing = record.get_cds_name_mapping()
        for ripp_type, features in new_cds_features.items():
            if ripp_type not in ALL_RIPPS:
                logging.warning("unknown RiPP type in new_cds_features: %s", ripp_type)
                continue
            for location, name in features:
                cds = all_orfs.create_feature_from_location(
                    record, location_from_string(location), label=name)
                if name not in existing:
                    existing[name] = cds
                    record.add_cds_feature(cds)

        precursors = list(filter(None,
            (Precursor.from_json(precursor_json, record) for precursor_json in json["precursors"])))

        comparippson_results = None
        if json.get("comparippson"):
            comparippson_results = MultiDBResults.from_json(json["comparippson"])

        return RiPPResults(json["record_id"], precursors, comparippson_results,
                           ripp_types=result_ripp_types)

    def to_json(self) -> dict[str, Any]:
        """ Convert the RiPPResults object to JSON data. """
        cds_features = {}
        for ripp_type, features in self._new_cds_features_by_type.items():
            cds_features[ripp_type] = [
                (str(feature.location), feature.get_name()) for feature in features
            ]

        return {
            "schema_version": self.schema_version,
            "record_id": self.record_id,
            "new_cds_features": cds_features,
            "precursors": [precursor.to_json() for precursor in self.precursors],
            "ripp_types": sorted(self.ripp_types),
            "comparippson": self.comparippson_results.to_json() \
                            if self.comparippson_results else None,
        }

    def add_to_record(self, record: Record) -> None:
        """ Stores relevant information from the results in the given record. """
        existing = record.get_cds_name_mapping()
        for features in self._new_cds_features_by_type.values():
            for feature in features:
                if feature.get_name() in existing:
                    continue
                record.add_cds_feature(feature)
                existing[feature.get_name()] = feature

        for precursor in self.precursors:
            for prepeptide in precursor.prepeptide_cores:
                record.add_cds_motif(prepeptide)
            cds = record.get_cds_by_name(precursor.cds.get_name())
            cds.ripp.add(precursor.ripp_annotation)
            cds.gene_functions.add(
                GeneFunction.ADDITIONAL, "ripps", f"predicted {precursor.ripp_type.name} precursor"
            )


def get_comparippson_queries(precursors: Iterable[Precursor]) -> dict[str, str]:
    """ Build the CompaRiPPson queries for all precursors"""
    queries: dict[str, str] = {}
    for precursor in precursors:
        if precursor.cores:
            for core in precursor.get_named_cores():
                queries[core.name] = core.sequence
        else:
            queries[precursor.cds.get_name()] = precursor.cds.translation
    return queries
