# License: GNU Affero General Public License v3 or later
# A copy of GNU AGPL v3 should have been included in this software package in LICENSE.txt.

# for test files, silence irrelevant and noisy pylint warnings
# pylint: disable=use-implicit-booleaness-not-comparison,protected-access,missing-docstring

from unittest import TestCase
from unittest.mock import Mock, patch

from Bio.Data import IUPACData

from antismash.common import json, path
from antismash.common.layers import OptionsLayer, RecordLayer, RegionLayer
from antismash.common.test.helpers import DummyCDS, DummyHMMResult, get_simple_options
from antismash.common.secmet.test.helpers import DummyRecord, DummyRegion
from antismash.modules.terpene.data_loader import (
    CompoundGroup,
    MissingCompoundError,
    MissingHmmError,
    Motif,
    Reaction,
    Relationship,
    TerpeneHMM,
    load_hmm_lengths,
    load_hmm_properties,
    load_relationships,
)
from antismash.modules.terpene.results import (
    Activity,
    DomainPrediction,
    MotifResult,
    ProtoclusterPrediction,
    TerpeneResults,
)
from antismash.modules.terpene.test.integration_terpenes import DATA
from antismash.modules import terpene
from antismash.modules.terpene import (
    terpene_analysis,
    html_output,
)
from antismash.modules.terpene.terpene_analysis import _MAIN_PROFILES_PATH

_hmm_properties = load_hmm_properties()
_hmm_lengths = load_hmm_lengths(_hmm_properties)
_relationships = load_relationships(_hmm_properties)


class DummyCompoundGroup(CompoundGroup):
    def __init__(self,
                 name="Dummy",
                 extended_name="Long dummy",
                 single_compound=False,
                 biosynthetic_class="diterpene",
                 biosynthetic_subclass=None,
                 chain_length=10,
                 initial_cyclisations=("unknown",),
                 functional_groups=("PP",),
                 smiles=None,
                 marts=("marts_M00000",)):
        super().__init__(name, extended_name, single_compound, biosynthetic_class,
                         chain_length, initial_cyclisations, functional_groups, biosynthetic_subclass,
                         smiles, marts)


class DummyDomainPrediction(DomainPrediction):
    def __init__(self, domain_type="T1TS", subtypes=None, start=1, end=200, reactions=None,
                 motif_results=None, activity=Activity.UNKNOWN, completeness=0.0,
                 ):
        super().__init__(domain_type, subtypes or tuple(), start, end, reactions or tuple(),
                         motif_results or tuple(), activity, completeness
                         )


class DummyTerpeneHMM(TerpeneHMM):
    def __init__(self,
                 name="PT_FPP_bact",
                 description="Prenyltransferase; Farnesyl diphosphate synthase, bacterial",
                 domain_type="PT_FPPS_like",
                 length=265,
                 cutoff=250,
                 subtypes=tuple(),
                 reactions=tuple(),
                 motifs=tuple(),
                 ):
        super().__init__(name, description, domain_type, length, cutoff, subtypes, reactions, motifs)


EXISTING_COMPOUND_GROUPS = {
    "GFPP": CompoundGroup(
        name="GFPP",
        extended_name="geranylfarnesyl diphosphate",
        single_compound=True,
        biosynthetic_class="sesterterpene precursor",
        biosynthetic_subclass="",
        chain_length=25,
        initial_cyclisations=tuple(),
        functional_groups=("PP",),
        smiles="CC(C)=CCC/C(C)=C/CC/C(C)=C/CC/C(C)=C/CC/C(C)=C/COP(=O)([O-])OP(=O)([O-])[O-]",
        marts=("marts_M00550",),
    ),
    "C40_carotenoid": CompoundGroup(
        name="C40_carotenoid",
        extended_name=None,
        single_compound=False,
        biosynthetic_class="tetraterpene",
        biosynthetic_subclass="C40 carotenoid",
        chain_length=40,
        initial_cyclisations=("unknown",),
        functional_groups=("unknown",),
        smiles=None,
        marts=tuple(),
    )
}


def build_dummy_reaction(substrates=(EXISTING_COMPOUND_GROUPS["GFPP"],),
                         products=(EXISTING_COMPOUND_GROUPS["C40_carotenoid"],)):
    return Reaction(substrates=substrates, products=products)


def build_dummy_domain():
    return DomainPrediction(domain_type="T1TS", subtypes=("T1TS_Bas_a",),
                            start=1, end=200, reactions=(build_dummy_reaction(),),
                            motif_results=tuple(), activity=Activity.UNKNOWN, completeness=1.0)


def build_dummy_cds_preds():
    return {
        "cds1": [build_dummy_domain()],
        "cds2": [],
    }


def build_dummy_cluster_pred():
    return ProtoclusterPrediction(cds_predictions=build_dummy_cds_preds(),)


def build_dummy_terpene_hmms():
    return {
        "PT_FPP_bact": TerpeneHMM(
            name="PT_FPP_bact",
            description="Prenyltransferase; Farnesyl diphosphate synthase, bacterial",
            domain_type="PT_FPPS_like",
            length=265,
            cutoff=250,
            subtypes=tuple(),
            reactions=(build_dummy_reaction(),),
            motifs=tuple(),
        )
    }


FAKE_REACTION_DATA = {"substrates": ["Fake1", "Fake2"], "products": ["Fake3"]}

FAKE_HMM_DATA = {
    "name": "PT_FPP_bact",
    "description": "Prenyltransferase; Farnesyl diphosphate synthase, bacterial",
    "length": 265,
    "cutoff": 250,
    "subtypes": ["Fake_subtype"],
    "reactions": [FAKE_REACTION_DATA],
}

FAKE_CLUSTER_DATA = {"cds_predictions": {},
                     "products": ["Fake1", "Fake2"]}


class TestJSONConversion(TestCase):
    def test_compound_regeneration(self):
        compound = EXISTING_COMPOUND_GROUPS["GFPP"]
        regenerated = CompoundGroup.from_json(json.loads(json.dumps(compound.to_json())))
        assert regenerated == compound

    def test_reaction_regeneration(self):
        reaction = build_dummy_reaction()
        regenerated = Reaction.from_json(json.loads(json.dumps(reaction.to_json())),
                                         EXISTING_COMPOUND_GROUPS)
        assert regenerated == reaction

    def test_motif_regeneration(self):
        motif = Motif(name="name", positions=[0, 1], allowed_residues=["AV", "A"])
        regenerated = Motif.from_json(json.loads(json.dumps(motif.to_json())))
        assert regenerated == motif

    def test_motif_result_regeneration(self):
        motif_result = MotifResult(name="name", hit_found=True, canonical_hit=False,
                                   sequence="AAA", start=0, end=3)
        regenerated = MotifResult.from_json(json.loads(json.dumps(motif_result.to_json())))
        assert regenerated == motif_result

    def test_domain_pred_regeneration(self):
        pred = build_dummy_domain()
        regenerated = DomainPrediction.from_json(json.loads(json.dumps(pred.to_json())),
                                                 EXISTING_COMPOUND_GROUPS)
        assert regenerated == pred

    def test_cluster_pred_regeneration(self):
        pred = build_dummy_cluster_pred()
        pred.add_product(EXISTING_COMPOUND_GROUPS["GFPP"])
        raw = json.loads(json.dumps(pred.to_json()))
        regenerated = ProtoclusterPrediction.from_json(raw, EXISTING_COMPOUND_GROUPS)
        assert regenerated.to_json() == pred.to_json()
        assert regenerated == pred

    def test_regeneration(self):
        record = DummyRecord()
        results = TerpeneResults(record.id)
        results.cluster_predictions = {1: build_dummy_cluster_pred()}
        regenerated = TerpeneResults.from_json(json.loads(json.dumps(results.to_json())), record)
        assert regenerated.cluster_predictions == results.cluster_predictions

    def test_missing_compounds(self):
        with self.assertRaises(MissingCompoundError):
            Reaction.from_json(FAKE_REACTION_DATA, EXISTING_COMPOUND_GROUPS)
        with self.assertRaises(MissingCompoundError):
            ProtoclusterPrediction.from_json(FAKE_CLUSTER_DATA, EXISTING_COMPOUND_GROUPS)
        with self.assertRaises(MissingHmmError):
            TerpeneHMM.from_json(FAKE_HMM_DATA, build_dummy_terpene_hmms(), EXISTING_COMPOUND_GROUPS)

    def test_missing_compounds_top_level(self):
        record = DummyRecord()
        data = {
            "record_id": record.id,
            "schema_version": TerpeneResults._schema_version,
            "protocluster_predictions": {1: build_dummy_cluster_pred().to_json()}
        }
        # changed compounds should discard existing results
        with patch.object(terpene.results, "load_compounds", return_value={}):
            assert TerpeneResults.from_json(data, record) is None


class TestDataValidation(TestCase):
    all_motifs = [motif for hmm in _hmm_properties.values() for motif in hmm.motifs]

    def test_motif_length(self):
        for motif in self.all_motifs:
            assert len(motif.positions) == len(motif.allowed_residues)

    def test_motif_positions(self):
        for motif in self.all_motifs:
            assert sorted(motif.positions) == motif.positions
            assert all(pos >= 0 for pos in motif.positions)

    def test_motif_allowed_residues(self):
        valid_characters = set(IUPACData.protein_letters)
        for motif in self.all_motifs:
            for residue_string in motif.allowed_residues:
                assert set(residue_string) <= valid_characters


class TestDatatypes(TestCase):
    def test_hmm_substrates(self):
        reaction1 = build_dummy_reaction(substrates=(DummyCompoundGroup(name="compound1"),
                                                     DummyCompoundGroup(name="compound2"),))
        reaction2 = build_dummy_reaction(substrates=(DummyCompoundGroup(name="compound1"),))
        with self.assertRaises(ValueError):
            DummyTerpeneHMM(reactions=(reaction1, reaction2,))


class TestAnalysis(TestCase):
    def test_filter_by_score(self):
        hmm_results = [DummyHMMResult(label="T1TS_III-IV_b", bitscore=300),
                       DummyHMMResult(label="T2TS_squalene", bitscore=300)]
        hmm_results_by_id = {"cds1": [hmm_results[0]],
                             "cds2": [hmm_results[1]]}
        filtered = terpene_analysis.filter_by_score(hmm_results_by_id, _hmm_properties)
        expected_filtered = {"cds1": [hmm_results[0]]}
        assert filtered == expected_filtered

    def test_group_hmms(self):
        hmm_results = [DummyHMMResult(label="independent_dom", start=250, end=400),
                       DummyHMMResult(label="PT_GGPP", start=20, end=200),
                       DummyHMMResult(label="PT_noFPP_bact", start=1, end=100)]
        groups = terpene_analysis.group_hmm_results(hmm_results)
        expected_groups = [[hmm_results[2], hmm_results[1]], [hmm_results[0]]]
        assert groups == expected_groups

    def test_filter_subtypes(self):
        hmm_results = [DummyHMMResult(label="parent_A", start=1, end=100),
                       DummyHMMResult(label="level_1", start=1, end=100),
                       DummyHMMResult(label="level_2", start=1, end=100),
                       DummyHMMResult(label="level_3", start=1, end=100),
                       DummyHMMResult(label="unrelated", start=1, end=100),]
        relationships = {
            "parent_A": Relationship(parents=set(), children={"level_1", "unrelated"}),
            "parent_B": Relationship(parents=set(), children={"level_1", "unrelated"}),
            "level_1": Relationship(parents={"parent_A", "parent_B"}, children={"level_2"}),
            "level_2": Relationship(parents={"level_1"}, children={"level_3"}),
            "level_3": Relationship(parents={"level_2"}, children=set()),
            "unrelated": Relationship(parents={"parent_A", "parent_B"}, children={"unrelated_2"}),
        }
        filtered = terpene_analysis.filter_subtypes(hmm_results, relationships)
        assert filtered == hmm_results[3:5]

        hmm_results[1] = DummyHMMResult(label="level_1", start=100, end=200)
        filtered = terpene_analysis.filter_subtypes(hmm_results, relationships)
        assert filtered == hmm_results[3:5]

        hmm_results.pop(1)
        filtered = terpene_analysis.filter_subtypes(hmm_results, relationships)
        assert filtered == hmm_results[2:4]

    def test_merge_reactions_by_substrate(self):
        reaction1 = build_dummy_reaction(
            substrates=(DummyCompoundGroup(name="compound1"), DummyCompoundGroup(name="compound2"),),
            products=(DummyCompoundGroup(name="compound3"), DummyCompoundGroup(name="compound4"),)
        )
        reaction2 = build_dummy_reaction(
            substrates=(DummyCompoundGroup(name="compound1"), DummyCompoundGroup(name="compound2"),),
            products=(DummyCompoundGroup(name="compound5"),)
        )
        profiles = [
            DummyTerpeneHMM(reactions=(reaction1,)),
            DummyTerpeneHMM(reactions=(reaction2,)),
            DummyTerpeneHMM(reactions=tuple()),
        ]
        merged = terpene_analysis.merge_reactions_by_substrate(profiles)[0]

        def names(reaction):
            return set(s.name for s in reaction.substrates)

        assert names(merged) == names(reaction1) == names(reaction2)
        assert set(merged.products) == {DummyCompoundGroup(name="compound3"),
                                        DummyCompoundGroup(name="compound4"),
                                        DummyCompoundGroup(name="compound5")}

    def test_extract_motif(self):
        query = Mock(seq="AAADAD")
        ref = Mock(seq="AAADCD")
        hit = Mock(aln=[query, ref], query_start=0)
        motif = Motif(name="test_motif",
                      positions=[3, 5],
                      allowed_residues=["D", "DE"])

        result = terpene_analysis.extract_motif(query.seq, hit, 10, motif)
        assert result.name == "test_motif"
        assert result.hit_found
        assert result.canonical_hit
        assert result.sequence == "DAD"
        assert result.start == 13
        assert result.end == 16

        query.seq = query.seq[:-1]+"Q"
        hit = Mock(aln=[query, ref], query_start=0)
        result = terpene_analysis.extract_motif(query.seq, hit, 10, motif)
        assert result.name == "test_motif"
        assert result.hit_found
        assert not result.canonical_hit
        assert result.sequence == "DAQ"
        assert result.start == 13
        assert result.end == 16

        query.seq = query.seq[:-1]+"-"
        hit = Mock(aln=[query, ref], query_start=0)
        result = terpene_analysis.extract_motif(query.seq, hit, 10, motif)
        assert result.name == "test_motif"
        assert not result.hit_found
        assert not result.canonical_hit
        assert not result.sequence
        assert not result.start
        assert not result.end

    def test_get_motif_results(self):
        results = terpene_analysis.get_motif_results(
            hmm_file=_MAIN_PROFILES_PATH,
            domain_seq=DATA["FQ762_RS00875"]["translation"],
            domain_start=0,
            hmm_properties=_hmm_properties,
            domain_type="PT_phytoene_like")
        assert len(results) == 2
        assert [result.name for result in results] == ["DDxxD", "DxxxD"]
        assert [result.hit_found for result in results] == [True, True]
        assert [result.canonical_hit for result in results] == [True, True]
        assert [result.sequence for result in results] == ["DDIVD", "DVGED"]

        results = terpene_analysis.get_motif_results(
            hmm_file=_MAIN_PROFILES_PATH,
            domain_seq=DATA["FQ762_RS00875"]["translation"][10:100],
            domain_start=10,
            hmm_properties=_hmm_properties,
            domain_type="PT_phytoene_like")
        assert len(results) == 2
        assert [result.name for result in results] == ["DDxxD", "DxxxD"]
        assert [result.hit_found for result in results] == [True, False]
        assert [result.canonical_hit for result in results] == [True, False]
        assert [result.sequence for result in results] == ["DDIVD", None]

    def test_hit_completeness(self):
        hmm_lengths = {"T1TS": 100}

        hmm_result = DummyHMMResult(label="T1TS", hit_start=0, hit_end=50)
        completeness = terpene_analysis.hit_completeness(hmm_result, hmm_lengths)
        assert completeness == 0.5

        hmm_result = DummyHMMResult(label="T1TS", hit_start=0, hit_end=100)
        completeness = terpene_analysis.hit_completeness(hmm_result, hmm_lengths)
        assert completeness == 1.0

    def test_domain_complete(self):
        domain_pred = DummyDomainPrediction(completeness=0.4)
        assert domain_pred.complete
        domain_pred = DummyDomainPrediction(completeness=0.39)
        assert not domain_pred.complete

    def test_get_domain_prediction(self):
        hmm_results = [DummyHMMResult(label="T1TS", start=1, end=50),
                       DummyHMMResult(label="T1TS_ARIS", start=30, end=100)]
        domain_pred = terpene_analysis.get_domain_prediction(hmm_results, _hmm_lengths, _hmm_properties, _relationships, "A"*100)

        assert domain_pred.domain_type == "T1TS"
        assert domain_pred.subtypes == ("T1TS_ARIS",)
        assert domain_pred.start == 1
        assert domain_pred.end == 100
        assert domain_pred.reactions[0].products[0].name == "(+)-aristolochene"
        assert domain_pred.activity == Activity.INACTIVE #since the motifs are not present in the dummy sequence

    def test_ambiguous_multiple_types(self):
        hmm_results = [DummyHMMResult(label="T1TS", start=1, end=50),
                        DummyHMMResult(label="T2TS", start=30, end=100)]
        domain_pred = terpene_analysis.get_domain_prediction(hmm_results, _hmm_lengths, _hmm_properties, _relationships, "A"*100)
        assert domain_pred.domain_type == "ambiguous"
        assert domain_pred.subtypes == tuple()

    def test_get_cds_predictions(self):
        hmm_results_per_cds = {"cds1": [DummyHMMResult(label="T1TS", start=1, end=5, bitscore=300,
                                                       hit_start=0, hit_end=8)]}
        hmm_lengths = {"T1TS": 100}
        hmm_properties = {"T1TS": DummyTerpeneHMM(domain_type="T1TS"),
                          "T1TS_KS": DummyTerpeneHMM(domain_type="T1TS_KS")}
        cds_preds = terpene_analysis.get_cds_predictions(hmm_results_per_cds, hmm_lengths,
                                                         hmm_properties,
                                                         _relationships, {"cds1": DummyCDS()})
        assert cds_preds == {"cds1": [DomainPrediction(domain_type="T1TS", subtypes=tuple(),
                                                       start=1, end=5, reactions=tuple(),
                                                       motif_results=tuple(), activity=Activity.UNKNOWN,
                                                       completeness=0.08,
                                                       )]}

    def test_get_cluster_prediction(self):
        bad_product = DummyCompoundGroup(name="BadProduct")
        good_product1 = DummyCompoundGroup(name="GoodProduct1")
        good_product2 = DummyCompoundGroup(name="GoodProduct2")
        good_product3 = DummyCompoundGroup(name="GoodProduct3")
        cds_preds = {
            "cds1": [
                DummyDomainPrediction(domain_type="ambiguous",
                                      reactions=tuple()),
                DummyDomainPrediction(domain_type="T1TS",
                                      reactions=(Mock(products=(good_product1, good_product2,)),)),
                DummyDomainPrediction(domain_type="T2TS",
                                      reactions=(Mock(products=(bad_product,)),))
            ],
            "cds2": [
                DummyDomainPrediction(domain_type="T1TS",
                                      reactions=(Mock(products=(good_product1, good_product3,)),)),
                DummyDomainPrediction(domain_type="Lycopene_cycl",
                                      reactions=tuple())
            ],
        }
        cluster_pred = terpene_analysis.get_cluster_prediction(cds_preds)
        assert cluster_pred.products == [good_product1, good_product2, good_product3]


class TestHTML(TestCase):
    def test_get_domain_description(self):
        domain_pred = DummyDomainPrediction(domain_type="T1TS")
        description = html_output.get_domain_description(domain_pred)
        expected_description = "Type 1 terpene synthase"
        assert description == expected_description

    def test_format_subtype(self):
        domain_pred = DummyDomainPrediction(subtypes=("T1TS_Bas_a", "T1TS_Bas_b"))
        assert html_output.format_subtype(domain_pred) == "Basidiomycete, group a or Basidiomycete, group b"
        domain_pred = DummyDomainPrediction(domain_type="T1TS", subtypes=tuple())
        assert html_output.format_subtype(domain_pred) == "unknown"
        domain_pred = DummyDomainPrediction(domain_type="TS_UbiA", subtypes=tuple())
        assert html_output.format_subtype(domain_pred) == "none"

    def test_format_reactions(self):
        reaction1 = build_dummy_reaction(substrates=(DummyCompoundGroup(name="substrate"),),
                                         products=(DummyCompoundGroup(name="product1"),
                                                   DummyCompoundGroup(name="product2"),))
        domain_pred = DummyDomainPrediction(reactions=(reaction1,))
        markup = html_output.format_reactions(domain_pred)
        expected_markup = "<dd>substrate &rarr; product1</dd><dd>substrate &rarr; product2</dd>"
        assert markup == expected_markup

    def test_format_domain_types(self):
        domain_preds = [DummyDomainPrediction(domain_type="T1TS"),
                        DummyDomainPrediction(domain_type="T2TS")]
        assert html_output.format_domain_types(domain_preds) == "T1TS + T2TS"

    def test_get_preds_by_cluster(self):
        region = DummyRegion()
        record = DummyRecord(features=[region])
        results = TerpeneResults(record.id)
        options_layer = OptionsLayer(get_simple_options(terpene, []), modules=[terpene])
        region_layer = RegionLayer(RecordLayer(record=record, results=results, options=options_layer), region)
        clusters = []
        for i, category in enumerate(["terpene", "terpene", "NRPS"]):
            clusters.append(Mock(get_protocluster_number=lambda: i, product_category=category))
        results.cluster_predictions = {i: build_dummy_cluster_pred() for i in range(1, 3)}
        with patch.object(region_layer, "get_unique_protoclusters", return_value=clusters):
            preds_by_cluster = html_output.get_preds_by_cluster(region_layer, results)
        assert len(preds_by_cluster) == 2
        assert clusters[0] in preds_by_cluster
        assert clusters[1] in preds_by_cluster

    def test_get_glossary_data(self):
        prediction = build_dummy_cluster_pred()
        prediction.products = [DummyCompoundGroup(functional_groups=("PP",))]
        name_mappings = html_output.get_glossary_data([prediction])
        assert name_mappings == {"GFPP": "Geranylfarnesyl diphosphate",
                                 "PP": "Diphosphate"}
