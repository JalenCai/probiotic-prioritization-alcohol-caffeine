"""Taxonomy parsing + transfer rules: LP/paraplantarum correctness and the rule
that species-level transfer can never be reported as exact-strain evidence."""
from lib import io_utils
from lib.taxonomy import (
    normalize_taxon, is_probiotic_deployable,
    transfer_match_type, transfer_coefficient,
)

RULES = io_utils.load_configs()["transfer"]
COEFF = RULES["transfer_coefficients"]


def test_lp_exact_parsing():
    m = normalize_taxon("M_Lactobacillus_plantarum_WCFS1", RULES)
    assert m.is_lp_exact is True
    assert m.is_paraplantarum is False
    assert m.normalized_strain == "WCFS1"
    assert m.taxonomy_confidence == "exact_l_plantarum_strain"


def test_lactiplantibacillus_alias_is_lp():
    m = normalize_taxon("M_Lactiplantibacillus_plantarum_WCFS1", RULES)
    assert m.is_lp_exact is True


def test_paraplantarum_is_not_lp():
    m = normalize_taxon("M_Lactobacillus_paraplantarum_DSM_10667", RULES)
    assert m.is_lp_exact is False
    assert m.is_paraplantarum is True
    assert "excluded" in m.taxonomy_confidence


def test_paraplantarum_cannot_inherit_plantarum_evidence():
    m = normalize_taxon("M_Lactobacillus_paraplantarum_DSM_10667", RULES)
    mt = transfer_match_type(m, "Lactobacillus", "plantarum", "WCFS1")
    assert mt == "paraplantarum_to_plantarum"
    assert transfer_coefficient(mt, COEFF) == 0.0


def test_species_level_transfer_is_not_exact():
    # a different L. plantarum strain receiving WCFS1 evidence -> species-level, not exact
    m = normalize_taxon("M_Lactobacillus_plantarum_JDM1", RULES)
    mt = transfer_match_type(m, "Lactobacillus", "plantarum", "WCFS1")
    assert mt != "exact_strain"
    assert mt == "same_species_unknown_similarity"
    assert 0 < transfer_coefficient(mt, COEFF) < transfer_coefficient("exact_strain", COEFF)


def test_exact_strain_requires_strain_identity():
    m = normalize_taxon("M_Lactobacillus_plantarum_WCFS1", RULES)
    assert transfer_match_type(m, "Lactobacillus", "plantarum", "WCFS1") == "exact_strain"


def test_paraplantarum_not_probiotic_but_plantarum_is():
    para = normalize_taxon("M_Lactobacillus_paraplantarum_D2_1", RULES)
    lp = normalize_taxon("M_Lactobacillus_plantarum_WCFS1", RULES)
    assert is_probiotic_deployable(para, RULES) is False
    assert is_probiotic_deployable(lp, RULES) is True

