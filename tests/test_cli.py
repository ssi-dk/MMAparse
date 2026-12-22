import pytest

from mmaparse.cli import (
    classify_resfinder,
    classify_kmeraligner,
    identify_kmeraligner_database,
    passes_qc,
)


@pytest.fixture
def config():
    return {
        "amblerc_genes": {"blakpc"},
        "carbapenemase_genes": {"blaoxa-48"},
        "macrolide_genes": {"ermb"},
        "vancomycin_genes": {"vanb"},
        "phenotype_to_column": {},
        "antimicrobial_to_column": {
            "streptomycin": "aminoglycoside",
            "ciprofloxacin": "quinolone",
            "sulfamethoxazole": "sulphonamide",
            "chloramphenicol": "phenicol",
            "erythromycin": "macrolide",
            "amoxicillin": "beta_lactam",
            "vancomycin": "glycopeptide",
        },
        "kmeraligner_databases": {
            "vancomycin": {
                "output": "vancomycin_gene",
                "field": "#Template",
            },
            "vancomycinOperon": {
                "output": "vancomycin_transposon",
                "field": "#Template",
            },
        },
    }


# ---------- ResFinder tests ----------
# ---------- QC tests ----------

@pytest.mark.parametrize(
    "phenotype, expected",
    [
        ("Streptomycin", ["aminoglycoside"]),
        ("Ciprofloxacin", ["quinolone"]),
        ("Sulfamethoxazole", ["sulphonamide"]),
        ("Chloramphenicol", ["phenicol"]),
        ("Erythromycin", ["macrolide"]),
        ("Amoxicillin", ["beta_lactam"]),
    ],
)
def test_resfinder_single_antimicrobial(config, phenotype, expected):
    assert classify_resfinder("some_gene", phenotype, config) == expected


def test_resfinder_multiple_antimicrobials(config):
    result = classify_resfinder(
        "some_gene",
        "Streptomycin, Ciprofloxacin",
        config,
    )

    assert result == ["aminoglycoside", "quinolone"]


def test_resfinder_cr_gene(config):
    result = classify_resfinder(
        "aac(6')-Ib-cr",
        "Streptomycin, Ciprofloxacin",
        config,
    )

    assert result == ["fluoroquinoloneaminoglycoside"]


def test_resfinder_carbapenemase_override(config):
    result = classify_resfinder("blaKPC", "Amoxicillin", config)

    assert result == ["amblerc"]


def test_resfinder_vancomycin_gene(config):
    result = classify_resfinder("vanB", "Vancomycin", config)

    assert result == ["vancomycin_gene"]


def test_resfinder_unknown_phenotype(config):
    result = classify_resfinder("some_gene", "Unknown drug", config)

    assert result == []


# ---------- KmerAligner tests ----------

def test_identify_kmeraligner_database():
    assert (
        identify_kmeraligner_database("kmeraligner_vancomycin.tsv")
        == "vancomycin"
    )


def test_identify_kmeraligner_operon_database():
    assert (
        identify_kmeraligner_database("kmeraligner_vancomycinOperon.tsv")
        == "vancomycinOperon"
    )


def test_classify_kmeraligner_vancomycin(config):
    row = {
        "File": "kmeraligner_vancomycin.tsv",
        "#Template": "VanB_1",
    }

    target, value = classify_kmeraligner(row, config)

    assert target == "vancomycin_gene"
    assert value == "VanB"


def test_classify_kmeraligner_operon(config):
    row = {
        "File": "kmeraligner_vancomycinOperon.tsv",
        "#Template": "VanR_B",
    }

    target, value = classify_kmeraligner(row, config)

    assert target == "vancomycin_transposon"
    assert value == "VanR_B"


def test_classify_kmeraligner_unknown_database(config):
    row = {
        "File": "kmeraligner_unknown.tsv",
        "#Template": "SomeGene",
    }

    assert classify_kmeraligner(row, config) == (None, None)


# ---------- QC tests ----------

def test_qc_passes_good_hit():
    row = {
        "Template_Identity": "100",
        "Query_Identity": "100",
        "Template_Coverage": "100",
        "Query_Coverage": "100",
    }

    assert passes_qc(row, "kmeraligner", {"kmeraligner": {
        "identity": 95,
        "coverage": 90,
    }})


def test_qc_fails_low_identity():
    row = {
        "Template_Identity": "90",
        "Query_Identity": "100",
        "Template_Coverage": "100",
        "Query_Coverage": "100",
    }

    assert not passes_qc(row, "kmeraligner", {"kmeraligner": {
        "identity": 95,
        "coverage": 90,
    }})

# ---------- Configurations tests ---------- 

def test_import_config_contains_kmeraligner_databases():
    config_path = Path("configs/import_columns.yaml")

    with config_path.open() as handle:
        config = yaml.safe_load(handle)

    databases = config["kmeraligner_databases"]

    assert "vancomycin" in databases
    assert "vancomycinOperon" in databases

    assert databases["vancomycin"]["output"] == "vancomycin_gene"
    assert databases["vancomycinOperon"]["output"] == "vancomycin_transposon"