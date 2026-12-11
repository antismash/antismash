# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring,redefined-outer-name

import os
from unittest.mock import patch

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import Reference, SeqFeature, SimpleLocation
from Bio.SeqRecord import SeqRecord
import pytest

from antismash.common.secmet import Record
from antismash.common.test.helpers import get_path_to_nisin_with_detection
from antismash import trim_genbank
from antismash.trim_genbank import (
    Options,
    TrimError,
    Window,
    extend_window,
    find_provenance,
    main,
    parse_range,
    trim_file,
)

RECORD_LENGTH = 3000


def make_cds(start, end, strand, name, **qualifiers):
    quals = {"locus_tag": [name], "product": ["something"], "note": ["a note"]}
    quals.update({key: [value] for key, value in qualifiers.items()})
    return SeqFeature(SimpleLocation(start, end, strand), type="CDS", qualifiers=quals)


def make_record(record_id="REC.1"):
    # no stop codons in either direction, so any location translates
    record = SeqRecord(Seq("C" * RECORD_LENGTH), id=record_id, name=record_id.split(".")[0],
                       description="a test record")
    record.annotations = {
        "molecule_type": "DNA",
        "topology": "linear",
        "data_file_division": "BCT",
        "accessions": [record_id.split(".")[0]],
        "organism": "Some organism",
        "taxonomy": ["Bacteria"],
        "keywords": ["something"],
        "comment": "a long comment",
        "references": [Reference()],
    }
    record.annotations["references"][0].title = "a paper"
    record.dbxrefs = ["BioProject:PRJNA1"]
    record.features = [
        SeqFeature(SimpleLocation(0, RECORD_LENGTH, 1), type="source",
                   qualifiers={"organism": ["Some organism"], "strain": ["X"]}),
        SeqFeature(SimpleLocation(0, RECORD_LENGTH, 1), type="misc_feature", qualifiers={"note": ["cluster"]}),
        SeqFeature(SimpleLocation(100, 400, 1), type="gene", qualifiers={"locus_tag": ["geneA"]}),
        # a gene without a matching CDS, e.g. for an RNA
        SeqFeature(SimpleLocation(1500, 1600, 1), type="gene", qualifiers={"locus_tag": ["rnaGene"]}),
        make_cds(100, 400, 1, "geneA", gene="shared"),
        make_cds(350, 700, -1, "geneB"),
        make_cds(1000, 1300, 1, "geneC", protein_id="PROT_C.1"),
        make_cds(2000, 2600, 1, "geneD", gene="shared"),
    ]
    return record


@pytest.fixture
def input_path(tmp_path):
    path = tmp_path / "input.gbk"
    SeqIO.write([make_record()], path, "genbank")
    return str(path)


def run(input_path, tmp_path, **kwargs):
    output = str(tmp_path / "output.gbk")
    trim_file(input_path, output, Options(**kwargs))
    return list(SeqIO.parse(output, "genbank"))


def cds_names(record):
    return [feature.qualifiers["locus_tag"][0] for feature in record.features if feature.type == "CDS"]


@pytest.mark.parametrize("text, expected", [
    ("1-10", Window(0, 10)),
    ("1..10", Window(0, 10)),
    ("5-5", Window(4, 5)),
])
def test_parse_range(text, expected):
    assert parse_range(text) == expected


@pytest.mark.parametrize("text", ["0-10", "10-5", "a-b", "10", "1-2-3"])
def test_parse_range_invalid(text):
    with pytest.raises(TrimError):
        parse_range(text)


def test_window():
    window = Window(10, 20)
    assert str(window) == "11..20"
    assert window.overlaps(19, 25)
    assert not window.overlaps(20, 25)
    assert not window.overlaps(0, 10)
    assert window.contains(10, 20)
    assert not window.contains(9, 20)
    assert window.union(Window(30, 40)) == Window(10, 40)
    with pytest.raises(ValueError):
        Window(5, 5)


def test_extend_window_transitive():
    features = [
        SeqFeature(SimpleLocation(0, 1000, 1), type="source"),
        SeqFeature(SimpleLocation(50, 120, 1), type="CDS"),
        SeqFeature(SimpleLocation(110, 300, 1), type="CDS"),  # only reachable via the extension
        SeqFeature(SimpleLocation(300, 400, 1), type="CDS"),  # touching, but not overlapping
    ]
    assert extend_window(Window(100, 115), features) == Window(50, 300)


def test_around_without_flank(input_path, tmp_path):
    record, = run(input_path, tmp_path, around=("geneC",))
    assert len(record) == 300
    assert cds_names(record) == ["geneC"]
    assert "bases 1001..1300" in " ".join(record.annotations["comment"].split())


def test_around_extends_over_crossing(input_path, tmp_path):
    record, = run(input_path, tmp_path, around=("geneC",), flank=700)
    # geneA and geneB overlap the flank start, so they are kept whole; geneD only touches the end
    assert len(record) == 1900
    assert cds_names(record) == ["geneA", "geneB", "geneC"]
    assert record.features[0].type == "source"
    assert int(record.features[0].location.end) == 1900
    assert int(record.features[1].location.start) == 0


def test_around_by_protein_id(input_path, tmp_path):
    record, = run(input_path, tmp_path, around=("PROT_C.1",))
    assert cds_names(record) == ["geneC"]


def test_around_name_shared_by_gene_and_cds(input_path, tmp_path):
    # the gene and CDS have the same location, so the name isn't ambiguous
    # and geneB overlaps geneA, so the window grows to include it
    record, = run(input_path, tmp_path, around=("geneA",))
    assert len(record) == 600
    assert cds_names(record) == ["geneA", "geneB"]


def test_around_gene_without_cds(input_path, tmp_path):
    # gene features are stripped by default, which mustn't fail verification
    record, = run(input_path, tmp_path, around=("rnaGene",))
    assert len(record) == 100
    assert [feature.type for feature in record.features] == ["source"]

    record, = run(input_path, tmp_path, around=("rnaGene",), keep_features=frozenset({"gene"}))
    assert [feature.type for feature in record.features] == ["source", "gene"]
    assert record.features[1].qualifiers["locus_tag"] == ["rnaGene"]


def test_around_errors(input_path, tmp_path):
    with pytest.raises(TrimError, match="no CDS or gene"):
        run(input_path, tmp_path, around=("missing",))
    with pytest.raises(TrimError, match="ambiguous"):
        run(input_path, tmp_path, around=("shared",))


def test_selectors_combine(input_path, tmp_path):
    record, = run(input_path, tmp_path, around=("geneC",), ranges=(parse_range("2501-2550"),))
    assert len(record) == 1600
    assert cds_names(record) == ["geneC", "geneD"]


def test_range_outside_record(input_path, tmp_path):
    with pytest.raises(TrimError, match="outside record"):
        run(input_path, tmp_path, ranges=(Window(0, RECORD_LENGTH + 1),))


def test_default_stripping(input_path, tmp_path):
    record, = run(input_path, tmp_path)
    assert len(record) == RECORD_LENGTH
    assert {feature.type for feature in record.features} == {"source", "CDS"}
    for feature in record.features:
        assert not {"product", "note", "strain"}.intersection(feature.qualifiers)
    cds = record.features[1]
    assert {"locus_tag", "gene", "translation", "transl_table"}.issubset(cds.qualifiers)
    assert "references" not in record.annotations
    assert record.annotations.get("keywords", [""]) == [""]
    assert record.dbxrefs == []
    assert record.annotations["organism"] == "Some organism"
    assert record.annotations["comment"].startswith("Trimmed from REC.1 bases 1..3000")


def test_keep_lists(input_path, tmp_path):
    record, = run(input_path, tmp_path, keep_features=frozenset({"gene"}),
                  keep_qualifiers=frozenset({"product"}))
    assert {feature.type for feature in record.features} == {"source", "CDS", "gene"}
    cds = [feature for feature in record.features if feature.type == "CDS"][0]
    assert cds.qualifiers["product"] == ["something"]
    assert "note" not in cds.qualifiers

    record, = run(input_path, tmp_path, keep_features=frozenset({"all"}), keep_qualifiers=frozenset({"all"}))
    assert {feature.type for feature in record.features} == {"source", "CDS", "gene", "misc_feature"}
    assert all("note" in feature.qualifiers for feature in record.features if feature.type == "CDS")


def test_keep_header(input_path, tmp_path):
    record, = run(input_path, tmp_path, keep_header=True)
    assert record.annotations["references"][0].title == "a paper"
    assert record.dbxrefs == ["BioProject:PRJNA1"]
    lines = record.annotations["comment"].splitlines()
    assert lines[0].startswith("Trimmed from")
    assert lines[-1] == "a long comment"


def test_strip_translations(tmp_path):
    record = make_record()
    cds = {feature.qualifiers["locus_tag"][0]: feature for feature in record.features if feature.type == "CDS"}
    # antiSMASH translates the first codon as methionine
    cds["geneA"].qualifiers["translation"] = ["M" + "P" * 99]  # matches the DNA
    cds["geneC"].qualifiers["translation"] = ["M" + "P" * 98 + "A"]  # doesn't match the DNA
    path = str(tmp_path / "input.gbk")
    SeqIO.write([record], path, "genbank")

    result, = run(path, tmp_path)
    assert all("translation" in feature.qualifiers for feature in result.features if feature.type == "CDS")

    result, = run(path, tmp_path, strip_translations=True)
    with_translations = [feature.qualifiers["locus_tag"][0] for feature in result.features
                         if "translation" in feature.qualifiers]
    assert with_translations == ["geneC"]
    # antiSMASH regenerates the same translations on reading
    reloaded = Record.from_genbank(str(tmp_path / "output.gbk"))[0]
    assert reloaded.get_cds_by_name("geneA").translation == "M" + "P" * 99
    assert reloaded.get_cds_by_name("geneC").translation == "M" + "P" * 98 + "A"


def test_provenance_chains(input_path, tmp_path):
    first = str(tmp_path / "first.gbk")
    trim_file(input_path, first, Options(around=("geneC",), flank=700))
    second = str(tmp_path / "second.gbk")
    trim_file(first, second, Options(around=("geneC",)))
    record, = SeqIO.parse(second, "genbank")
    comment = record.annotations["comment"]
    assert find_provenance(comment) == ("REC.1", Window(1000, 1300))
    assert comment.count("Trimmed from") == 1


def test_find_provenance_wrapped():
    comment = f"Trimmed from X.1 bases 5..10 by\n{trim_genbank.TOOL_NAME}\nother"
    assert find_provenance(comment) == ("X.1", Window(4, 10))
    assert find_provenance("unrelated") is None


def write_extract(tmp_path, region):
    path = tmp_path / "extract.gbk"
    SeqIO.write([make_record()], path, "genbank")
    # Biopython only writes the first accession, so add the region by hand
    text = path.read_text().replace("ACCESSION   REC\n", f"ACCESSION   REC REGION: {region}\n")
    assert "REGION" in text
    path.write_text(text)
    return str(path)


def test_provenance_of_ncbi_extract(tmp_path):
    path = write_extract(tmp_path, f"5001..{5000 + RECORD_LENGTH}")
    record, = run(path, tmp_path, around=("geneC",), flank=700)
    # the flank partially covers geneA, so the window extends to its start
    assert find_provenance(record.annotations["comment"]) == ("REC.1", Window(5100, 7000))
    assert record.annotations["accessions"] == ["REC"]

    # and trimming again still refers to the original record
    second = str(tmp_path / "second.gbk")
    trim_file(str(tmp_path / "output.gbk"), second, Options(around=("geneC",)))
    record, = SeqIO.parse(second, "genbank")
    assert find_provenance(record.annotations["comment"]) == ("REC.1", Window(6000, 6300))


@pytest.mark.parametrize("region, message", [
    ("complement(5001..8000)", "unsupported ACCESSION region"),
    ("5001..5100", "doesn't match record length"),
])
def test_provenance_of_ncbi_extract_invalid(tmp_path, region, message):
    path = write_extract(tmp_path, region)
    with pytest.raises(TrimError, match=message):
        run(path, tmp_path, around=("geneC",))


def test_multiple_records(tmp_path):
    path = str(tmp_path / "input.gbk")
    SeqIO.write([make_record("REC.1"), make_record("OTHER.1")], path, "genbank")

    assert [record.id for record in run(path, tmp_path)] == ["REC.1", "OTHER.1"]
    assert [record.id for record in run(path, tmp_path, record_ids=("OTHER.1",))] == ["OTHER.1"]
    with pytest.raises(TrimError, match="exactly one record"):
        run(path, tmp_path, around=("geneC",))
    record, = run(path, tmp_path, around=("geneC",), record_ids=("OTHER.1",))
    assert record.id == "OTHER.1"
    assert len(record) == 300
    with pytest.raises(TrimError, match="no record with ID"):
        run(path, tmp_path, record_ids=("missing",))


def test_antismash_annotations():
    path = get_path_to_nisin_with_detection()

    stripped = trim_genbank.trim_record(Record.from_genbank(path)[0], Options())
    assert {feature.type for feature in stripped.features} == {"source", "CDS"}
    assert not any("sec_met_domain" in feature.qualifiers for feature in stripped.features)

    kept = trim_genbank.trim_record(Record.from_genbank(path)[0], Options(regions=(1,), keep_antismash=True))
    types = {feature.type for feature in kept.features}
    assert {"region", "protocluster", "proto_core", "cand_cluster"}.issubset(types)
    # qualifiers of antiSMASH features aren't restricted by the qualifier keep-list
    region = [feature for feature in kept.features if feature.type == "region"][0]
    assert region.qualifiers["product"] == ["lanthipeptide"]

    # the protocluster's neighbourhood is the whole record, so cut it down first to see the window
    record = Record.from_genbank(path)[0]
    protocluster = record.get_protocluster(1)
    kept = trim_genbank.trim_record(record, Options(protoclusters=(1,), keep_antismash=True))
    assert len(kept) == len(protocluster.location)
    assert sum(feature.type == "protocluster" for feature in kept.features) == 1

    with pytest.raises(TrimError, match="no region 2"):
        trim_genbank.trim_record(Record.from_genbank(path)[0], Options(regions=(2,)))
    with pytest.raises(TrimError, match="no protocluster 2"):
        trim_genbank.trim_record(Record.from_genbank(path)[0], Options(protoclusters=(2,)))


def test_failed_verification_writes_nothing(input_path, tmp_path):
    output = tmp_path / "output.gbk"
    with patch.object(trim_genbank, "verify", side_effect=TrimError("bad")):
        with pytest.raises(TrimError, match="bad"):
            trim_file(input_path, str(output), Options())
    assert sorted(os.listdir(tmp_path)) == ["input.gbk"]


def test_verify_detects_missing_name(tmp_path):
    record = make_record()
    record.features = [feature for feature in record.features
                       if feature.qualifiers.get("locus_tag") != ["geneD"]]
    path = str(tmp_path / "without.gbk")
    SeqIO.write([record], path, "genbank")
    with pytest.raises(TrimError, match="missing 'geneD'"):
        trim_genbank.verify(path, "bacteria", ["geneD"])
    # but it's fine when not required
    assert trim_genbank.verify(path, "bacteria", ["geneC"])


def test_main_in_place(input_path, capsys):
    before = os.path.getsize(input_path)
    assert main([input_path, "--in-place", "--around", "geneC"]) == 0
    assert os.path.getsize(input_path) < before
    assert "smaller" in capsys.readouterr().out
    record, = SeqIO.parse(input_path, "genbank")
    assert cds_names(record) == ["geneC"]


def test_main_options(input_path, tmp_path):
    output = str(tmp_path / "out.gbk")
    assert main([input_path, "-o", output, "--keep-features", "gene,misc_feature",
                 "--keep-qualifiers", "product", "--keep-qualifiers", "note"]) == 0
    record, = SeqIO.parse(output, "genbank")
    assert {feature.type for feature in record.features} == {"source", "CDS", "gene", "misc_feature"}


def test_main_error(input_path, tmp_path, capsys):
    assert main([input_path, "-o", str(tmp_path / "out.gbk"), "--around", "missing"]) == 1
    assert "error: no CDS or gene named 'missing'" in capsys.readouterr().err
    assert not os.path.exists(tmp_path / "out.gbk")


def test_main_requires_output(input_path):
    with pytest.raises(SystemExit):
        main([input_path])
    with pytest.raises(SystemExit):
        main([input_path, "-o", "x.gbk", "--in-place"])
    with pytest.raises(SystemExit):
        main([input_path, "-o", "x.gbk", "--range", "0-5"])
