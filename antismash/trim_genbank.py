# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

""" Trims GenBank files down to the minimum of data needed, e.g. for test data.

    Records are read and written via secmet, so the output is guaranteed to be
    readable by antiSMASH. By default everything not on a keep-list is stripped:
    header metadata, antiSMASH annotations, feature types other than source/CDS
    and CDS qualifiers other than identifiers and translation details.

    Usage examples:
        python -m antismash.trim_genbank in.gbk -o out.gbk --around nisA --flank 5000
        python -m antismash.trim_genbank in.gbk -o out.gbk --range 12001-38000
        python -m antismash.trim_genbank out.gbk --in-place --region 3 --keep-antismash
"""

import argparse
from dataclasses import dataclass, field
import os
import re
import sys
import tempfile
from typing import Iterable, Optional, Sequence

from Bio import SeqIO
from Bio.SeqFeature import SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord

from antismash.common.secmet import CDSFeature, Record
from antismash.common.secmet.errors import SecmetInvalidInputError
from antismash.common.secmet.features import (
    CDSMotif,
    PFAMDomain,
    Prepeptide,
)
from antismash.common.secmet.locations import Location, location_from_biopython
from antismash.common.secmet.record import ANTISMASH_SPECIFIC_TYPES

TOOL_NAME = "antismash.trim_genbank"

# the special value for --keep-features and --keep-qualifiers that keeps everything
ALL = "all"

DEFAULT_FEATURE_TYPES = frozenset({"source", "CDS"})
DEFAULT_QUALIFIERS = frozenset({
    # identifiers
    "locus_tag", "gene", "protein_id",
    # translation details
    "codon_start", "transl_table", "translation", "pseudo",
    # source
    "organism", "mol_type",
})
# Biopython annotation keys making up the LOCUS, ACCESSION, VERSION and SOURCE/ORGANISM lines
DEFAULT_ANNOTATIONS = frozenset({
    "molecule_type", "topology", "data_file_division", "date",
    "accessions", "sequence_version",
    "source", "organism", "taxonomy",
})

ANTISMASH_FEATURE_TYPES = frozenset(ANTISMASH_SPECIFIC_TYPES) | {
    "proto_core",
    CDSMotif.FEATURE_TYPE,
    PFAMDomain.FEATURE_TYPE,
    Prepeptide.FEATURE_TYPE,
}
ANTISMASH_CDS_QUALIFIERS = frozenset({"sec_met_domain", "NRPS_PKS", "gene_functions", "gene_kind"})


class TrimError(ValueError):
    """ Raised when the requested trimming can't be performed """


@dataclass(frozen=True)
class Window:
    """ A section of a record, 0-based and end-exclusive """
    start: int
    end: int

    def __post_init__(self) -> None:
        if not 0 <= self.start < self.end:
            raise ValueError(f"invalid window: {self.start}..{self.end}")

    def union(self, other: "Window") -> "Window":
        """ Returns the smallest window containing both this and the other window """
        return Window(min(self.start, other.start), max(self.end, other.end))

    def overlaps(self, start: int, end: int) -> bool:
        """ Returns True if the given (0-based, end-exclusive) span overlaps the window """
        return start < self.end and self.start < end

    def contains(self, start: int, end: int) -> bool:
        """ Returns True if the given (0-based, end-exclusive) span is fully contained """
        return self.start <= start and end <= self.end

    def __str__(self) -> str:
        return f"{self.start + 1}..{self.end}"


@dataclass(frozen=True, kw_only=True)
class Options:  # pylint: disable=too-many-instance-attributes
    """ All settings for trimming """
    # selection
    ranges: tuple[Window, ...] = ()
    around: tuple[str, ...] = ()
    flank: int = 0
    regions: tuple[int, ...] = ()
    protoclusters: tuple[int, ...] = ()
    record_ids: tuple[str, ...] = ()
    # stripping
    keep_header: bool = False
    keep_antismash: bool = False
    keep_features: frozenset[str] = field(default_factory=frozenset)
    keep_qualifiers: frozenset[str] = field(default_factory=frozenset)
    strip_translations: bool = False
    # parsing
    taxon: str = "bacteria"

    def __post_init__(self) -> None:
        if self.flank < 0:
            raise TrimError(f"flank cannot be negative: {self.flank}")

    @property
    def has_selectors(self) -> bool:
        """ Whether any part of a record was selected """
        return bool(self.ranges or self.around or self.regions or self.protoclusters)

    @property
    def feature_types(self) -> Optional[frozenset[str]]:
        """ The feature types to keep, or None if all should be kept """
        if ALL in self.keep_features:
            return None
        types = DEFAULT_FEATURE_TYPES | self.keep_features
        if self.keep_antismash:
            types |= ANTISMASH_FEATURE_TYPES
        return types

    @property
    def qualifiers(self) -> Optional[frozenset[str]]:
        """ The qualifiers to keep on non-antiSMASH features, or None if all should be kept """
        if ALL in self.keep_qualifiers:
            return None
        qualifiers = DEFAULT_QUALIFIERS | self.keep_qualifiers
        if self.keep_antismash:
            qualifiers |= ANTISMASH_CDS_QUALIFIERS
        return qualifiers


def parse_range(text: str) -> Window:
    """ Converts a 1-based, inclusive range in the form "start-end" to a Window """
    try:
        raw_start, raw_end = text.replace("..", "-").split("-")
        start, end = int(raw_start), int(raw_end)
    except ValueError as err:
        raise TrimError(f"invalid range {text!r}, expected e.g. 1200-3400") from err
    if not 1 <= start <= end:
        raise TrimError(f"invalid range {text!r}, start must be at least 1 and not after end")
    return Window(start - 1, end)


def select_records(records: Sequence[Record], options: Options) -> list[Record]:
    """ Selects the records to process from those in the input """
    if not records:
        raise TrimError("input contains no records")
    if options.record_ids:
        by_id = {record.id: record for record in records}
        missing = [rid for rid in options.record_ids if rid not in by_id]
        if missing:
            raise TrimError(f"no record with ID(s) {', '.join(missing)}, "
                            f"available: {', '.join(by_id)}")
        records = [by_id[rid] for rid in dict.fromkeys(options.record_ids)]
    if options.has_selectors and len(records) > 1:
        raise TrimError("selecting a section requires exactly one record, use --record to pick one of: "
                        + ", ".join(record.id for record in records))
    return list(records)


def _window_from_location(location: Location, record_length: int, flank: int = 0) -> Window:
    return Window(max(0, location.start - flank), min(record_length, location.end + flank))


def find_named_location(record: Record, name: str) -> Location:
    """ Finds the location of the CDS or gene with the given locus tag, gene name or protein ID """
    locations: dict[str, Location] = {}
    for cds in record.get_cds_features():
        if name in (cds.locus_tag, cds.gene, cds.protein_id):
            locations[str(cds.location)] = cds.location
    for gene in record.get_genes():
        if name in (gene.locus_tag, gene.gene_name):
            locations[str(gene.location)] = gene.location
    if not locations:
        raise TrimError(f"no CDS or gene named {name!r} in record {record.id}")
    if len(locations) > 1:
        raise TrimError(f"name {name!r} is ambiguous in record {record.id}, found at: "
                        + ", ".join(locations))
    return list(locations.values())[0]


def get_selected_window(record: Record, options: Options) -> Optional[Window]:
    """ Builds a window covering all selections, or None if nothing was selected """
    windows = list(options.ranges)
    for window in options.ranges:
        if window.end > len(record):
            raise TrimError(f"range {window} is outside record {record.id} of length {len(record)}")
    for name in options.around:
        windows.append(_window_from_location(find_named_location(record, name), len(record), options.flank))
    for number in options.regions:
        if not 1 <= number <= len(record.get_regions()):
            raise TrimError(f"no region {number} in record {record.id}, "
                            f"which has {len(record.get_regions())} region(s)")
        windows.append(_window_from_location(record.get_region(number).location, len(record), options.flank))
    for number in options.protoclusters:
        if not 1 <= number <= len(record.get_protoclusters()):
            raise TrimError(f"no protocluster {number} in record {record.id}, "
                            f"which has {len(record.get_protoclusters())} protocluster(s)")
        location = record.get_protocluster(number).location
        windows.append(_window_from_location(location, len(record), options.flank))
    if not windows:
        return None
    result = windows[0]
    for window in windows[1:]:
        result = result.union(window)
    return result


def extend_window(window: Window, features: Iterable[SeqFeature]) -> Window:
    """ Extends the window until no feature crosses its edges, ignoring source features """
    spans = [(int(feature.location.start), int(feature.location.end))
             for feature in features if feature.type != "source"]
    changed = True
    while changed:
        changed = False
        for start, end in spans:
            if window.overlaps(start, end) and not window.contains(start, end):
                window = window.union(Window(start, end))
                changed = True
    return window


def slice_record(bio: SeqRecord, window: Window) -> SeqRecord:
    """ Cuts a record down to the given window. Any features crossing the window
        edges, other than source features, are discarded; source features are cut
        to fit the window.
    """
    result = bio[window.start:window.end]
    result.id = bio.id
    result.name = bio.name
    result.description = bio.description
    result.dbxrefs = list(bio.dbxrefs)
    result.annotations = dict(bio.annotations)
    if (window.start, window.end) != (0, len(bio)):
        result.annotations["topology"] = "linear"

    sources = []
    for feature in bio.features:
        if feature.type != "source":
            continue
        start, end = int(feature.location.start), int(feature.location.end)
        if window.contains(start, end) or not window.overlaps(start, end):
            continue  # already handled by slicing
        location = SimpleLocation(max(start, window.start) - window.start,
                                  min(end, window.end) - window.start,
                                  feature.location.strand)
        sources.append(SeqFeature(location, type="source", qualifiers=dict(feature.qualifiers)))
    result.features = sources + result.features
    return result


def filter_qualifiers(bio: SeqRecord, options: Options) -> None:
    """ Removes qualifiers not on the keep-list from non-antiSMASH features """
    allowed = options.qualifiers
    for feature in bio.features:
        if feature.type in ANTISMASH_FEATURE_TYPES and options.keep_antismash:
            continue
        if allowed is not None:
            feature.qualifiers = {key: value for key, value in feature.qualifiers.items() if key in allowed}


def filter_header(bio: SeqRecord, options: Options) -> None:
    """ Removes header annotations not on the keep-list """
    if options.keep_header:
        return
    bio.annotations = {key: value for key, value in bio.annotations.items() if key in DEFAULT_ANNOTATIONS}
    bio.dbxrefs = []


def strip_matching_translations(bio: SeqRecord, taxon: str) -> int:
    """ Removes translations from CDS features if antiSMASH would generate the
        same translation from the nucleotide sequence.

        Returns:
            the number of translations removed
    """
    record = Record.from_biopython(SeqRecord(bio.seq, id=bio.id, annotations=dict(bio.annotations)), taxon)
    removed = 0
    for feature in bio.features:
        if feature.type != CDSFeature.FEATURE_TYPE or "translation" not in feature.qualifiers:
            continue
        without = SeqFeature(location_from_biopython(feature.location), type=feature.type,
                             qualifiers={key: value for key, value in feature.qualifiers.items()
                                         if key != "translation"})
        try:
            regenerated = CDSFeature.from_biopython(without, record=record).translation
        except (SecmetInvalidInputError, ValueError):
            continue
        if regenerated == feature.qualifiers["translation"][0]:
            del feature.qualifiers["translation"]
            removed += 1
    return removed


# comments are line-wrapped in GenBank files, so any whitespace may be a newline
PROVENANCE_PATTERN = re.compile(r"Trimmed\s+from\s+(\S+)\s+bases\s+(\d+)\.\.(\d+)\s+by\s+"
                                + re.escape(TOOL_NAME) + r"\n?")


def find_provenance(comment: str) -> Optional[tuple[str, Window]]:
    """ Finds a previous provenance line in the given comment, if any

        Returns:
            a tuple of the original record ID and window in the original record,
            or None if no provenance was found
    """
    match = PROVENANCE_PATTERN.search(comment)
    if not match:
        return None
    return match.group(1), Window(int(match.group(2)) - 1, int(match.group(3)))


def find_source_region(accessions: Sequence[str], record_length: int) -> Optional[Window]:
    """ Finds the region of the original record a record was extracted from,
        as NCBI notes for partial downloads, e.g. "ACCESSION   X REGION: 5..100"

        Arguments:
            accessions: the accessions of the record, as parsed by Biopython
            record_length: the length of the record

        Returns:
            the window in the original record, or None if the record isn't an extract
    """
    if "REGION:" not in accessions:
        return None
    text = "".join(accessions[accessions.index("REGION:") + 1:])
    match = re.fullmatch(r"(\d+)\.\.(\d+)", text)
    if not match:
        raise TrimError(f"unsupported ACCESSION region, can't convert coordinates: {text!r}")
    region = Window(int(match.group(1)) - 1, int(match.group(2)))
    if region.end - region.start != record_length:
        raise TrimError(f"ACCESSION region {region} doesn't match record length {record_length}")
    return region


def strip_source_region(bio: SeqRecord) -> None:
    """ Removes any NCBI extract region from the record's accessions, since
        the region no longer describes the trimmed record
    """
    accessions = bio.annotations.get("accessions")
    if accessions and "REGION:" in accessions:
        bio.annotations["accessions"] = accessions[:accessions.index("REGION:")]


def add_provenance(bio: SeqRecord, original_comment: str, window: Window,
                   source_region: Optional[Window] = None) -> None:
    """ Adds a comment describing where the trimmed record came from. If the
        record was already trimmed by this tool, or was an extract of a larger
        record, the coordinates are converted to those of the original record.

        Arguments:
            bio: the trimmed record
            original_comment: the comment of the record before trimming
            window: the window in the record before trimming
            source_region: the window in the original record that the record
                           before trimming was extracted from, if any
    """
    original_id = bio.id
    previous = find_provenance(original_comment)
    if previous:
        original_id, previous_window = previous
        window = Window(previous_window.start + window.start, previous_window.start + window.end)
    elif source_region:
        window = Window(source_region.start + window.start, source_region.start + window.end)
    line = f"Trimmed from {original_id} bases {window} by {TOOL_NAME}"
    # replace any old line, if kept, instead of stacking them
    existing = PROVENANCE_PATTERN.sub("", str(bio.annotations.get("comment", ""))).strip()
    bio.annotations["comment"] = f"{line}\n{existing}" if existing else line


def trim_record(record: Record, options: Options) -> SeqRecord:
    """ Trims and strips a single record as specified by the options

        Arguments:
            record: the secmet Record to trim, will be modified
            options: the options to use

        Returns:
            a new Biopython SeqRecord with the trimmed result
    """
    window = get_selected_window(record, options) or Window(0, len(record))
    original_comment = str(record.annotations.get("comment", ""))
    source_region = find_source_region(record.annotations.get("accessions", []), len(record))
    if not options.keep_antismash:
        record.strip_antismash_annotations()

    bio = record.to_biopython()
    types = options.feature_types
    if types is not None:
        bio.features = [feature for feature in bio.features if feature.type in types]

    window = extend_window(window, bio.features)
    bio = slice_record(bio, window)
    filter_qualifiers(bio, options)
    filter_header(bio, options)
    if options.strip_translations:
        strip_matching_translations(bio, options.taxon)
    strip_source_region(bio)
    add_provenance(bio, original_comment, window, source_region)
    # secmet's sorting can place partial features before the source, so keep sources first
    bio.features.sort(key=lambda feature: feature.type != "source")
    return bio


def verify(path: str, taxon: str, required_cds_names: Iterable[str]) -> list[Record]:
    """ Checks that the given file can be read by antiSMASH and that all
        the given CDS names are still present.

        Arguments:
            path: the path of the file to check
            taxon: the taxon to use when parsing
            required_cds_names: the CDS names that must be present
    """
    try:
        records = Record.from_genbank(path, taxon=taxon)
    except SecmetInvalidInputError as err:
        raise TrimError(f"trimmed output is not valid for antiSMASH: {err}") from err
    for name in required_cds_names:
        if not any(record_has_cds_named(record, name) for record in records):
            raise TrimError(f"trimmed output is missing {name!r}")
    return records


def record_has_cds_named(record: Record, name: str) -> bool:
    """ Returns True if the record contains a CDS with the given locus tag,
        gene name or protein ID
    """
    return any(name in (cds.locus_tag, cds.gene, cds.protein_id) for cds in record.get_cds_features())


def trim_file(input_path: str, output_path: str, options: Options) -> None:
    """ Trims the records in the input file and writes the result to the output.
        The output is only written (or replaced) if it passes verification.
    """
    try:
        records = Record.from_genbank(input_path, taxon=options.taxon)
    except SecmetInvalidInputError as err:
        raise TrimError(f"could not read {input_path}: {err}") from err
    selected = select_records(records, options)
    # names only matching e.g. gene features aren't required, since those may be stripped
    required = [name for name in options.around
                if any(record_has_cds_named(record, name) for record in selected)]
    trimmed = [trim_record(record, options) for record in selected]

    directory = os.path.dirname(os.path.abspath(output_path))
    handle, temp_path = tempfile.mkstemp(suffix=".gbk", dir=directory)
    try:
        with os.fdopen(handle, "w") as temp:
            SeqIO.write(trimmed, temp, "genbank")
        verify(temp_path, options.taxon, required)
        os.replace(temp_path, output_path)
    finally:
        if os.path.exists(temp_path):
            os.unlink(temp_path)


def _split_list(values: Optional[list[str]]) -> frozenset[str]:
    return frozenset(part.strip() for value in values or [] for part in value.split(",") if part.strip())


def build_parser() -> argparse.ArgumentParser:
    """ Builds the command line argument parser """
    parser = argparse.ArgumentParser(
        prog=f"python -m {TOOL_NAME}",
        description="Trims GenBank files down to the minimum of data needed, e.g. for test data. "
                    "By default, everything not explicitly kept is stripped.",
    )
    parser.add_argument("input", help="the GenBank file to trim")
    output = parser.add_mutually_exclusive_group(required=True)
    output.add_argument("-o", "--output", help="the path to write the trimmed file to")
    output.add_argument("--in-place", action="store_true", help="overwrite the input file")

    selection = parser.add_argument_group(
        "selection", "Selectors may be combined and given multiple times; the result is a single "
                     "window covering all selections, extended so no kept feature is cut.")
    selection.add_argument("--record", dest="record_ids", action="append", default=[], metavar="ID",
                           help="keep only the record(s) with this ID, required with selectors "
                                "for multi-record input")
    selection.add_argument("--range", dest="ranges", action="append", default=[], type=_parse_range_arg,
                           metavar="START-END", help="keep this 1-based, inclusive range, e.g. 12001-38000")
    selection.add_argument("--around", action="append", default=[], metavar="NAME",
                           help="keep the CDS/gene with this locus tag, gene name or protein ID")
    selection.add_argument("--flank", type=int, default=0, metavar="BASES",
                           help="bases to add either side of --around/--region/--protocluster (default: 0)")
    selection.add_argument("--region", dest="regions", action="append", default=[], type=int, metavar="N",
                           help="keep antiSMASH region N (1-based)")
    selection.add_argument("--protocluster", dest="protoclusters", action="append", default=[], type=int,
                           metavar="N", help="keep antiSMASH protocluster N (1-based)")

    stripping = parser.add_argument_group("stripping")
    stripping.add_argument("--keep-header", action="store_true",
                           help="keep all header annotations (references, comments, DBLINK, etc)")
    stripping.add_argument("--keep-antismash", action="store_true",
                           help="keep antiSMASH annotations (regions, domains, sec_met qualifiers, etc)")
    stripping.add_argument("--keep-features", action="append", metavar="TYPE[,TYPE]",
                           help=f"also keep these feature types, or '{ALL}' "
                                f"(default kept: {', '.join(sorted(DEFAULT_FEATURE_TYPES))})")
    stripping.add_argument("--keep-qualifiers", action="append", metavar="NAME[,NAME]",
                           help=f"also keep these qualifiers, or '{ALL}' "
                                f"(default kept: {', '.join(sorted(DEFAULT_QUALIFIERS))})")
    stripping.add_argument("--strip-translations", action="store_true",
                           help="remove CDS translations that antiSMASH would regenerate identically")

    parser.add_argument("--taxon", choices=["bacteria", "fungi", "plants"], default="bacteria",
                        help="the taxon to use when parsing (default: bacteria)")
    return parser


def _parse_range_arg(text: str) -> Window:
    try:
        return parse_range(text)
    except TrimError as err:
        raise argparse.ArgumentTypeError(str(err)) from err


def options_from_args(args: argparse.Namespace) -> Options:
    """ Converts parsed command line arguments to Options """
    return Options(
        ranges=tuple(args.ranges),
        around=tuple(args.around),
        flank=args.flank,
        regions=tuple(args.regions),
        protoclusters=tuple(args.protoclusters),
        record_ids=tuple(args.record_ids),
        keep_header=args.keep_header,
        keep_antismash=args.keep_antismash,
        keep_features=_split_list(args.keep_features),
        keep_qualifiers=_split_list(args.keep_qualifiers),
        strip_translations=args.strip_translations,
        taxon=args.taxon,
    )


def main(argv: Optional[list[str]] = None) -> int:
    """ Command line entry point """
    args = build_parser().parse_args(argv)
    output = args.input if args.in_place else args.output
    try:
        options = options_from_args(args)
        before = os.path.getsize(args.input)
        trim_file(args.input, output, options)
    except (TrimError, OSError) as err:
        print(f"error: {err}", file=sys.stderr)
        return 1
    after = os.path.getsize(output)
    saved = 100 * (before - after) / before if before else 0.
    print(f"{args.input}: {before} -> {after} bytes ({saved:.1f}% smaller), written to {output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
