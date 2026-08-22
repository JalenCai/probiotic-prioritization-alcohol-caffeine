"""Strict taxonomy parsing and cross-strain evidence-transfer logic.

Implements the manuscript hard-restrictions:
  * Strict Lactiplantibacillus plantarum parsing.
  * Lactiplantibacillus paraplantarum is NEVER exact L. plantarum.
  * Species-level transfer can never be reported as exact-strain evidence.
  * All rows carry an explicit transfer coefficient sourced from
    strain_transfer_rules.yaml.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, asdict
from typing import Mapping


@dataclass(frozen=True)
class TaxonMatch:
    raw_model_id: str
    normalized_genus: str
    normalized_species: str
    normalized_subspecies: str
    normalized_strain: str
    normalized_taxon: str          # Genus_species
    genus_species_key: str         # Genus_species (allowlist key)
    is_lp_exact: bool              # exact L. plantarum (NOT paraplantarum)
    is_paraplantarum: bool
    is_related_lactobacillus: bool
    lp_strain_token: str
    taxonomy_confidence: str

    def as_row(self) -> dict:
        return asdict(self)


def _clean(text: object) -> str:
    return re.sub(r"\s+", " ", str(text or "").replace("_", " ").replace("-", " ")).strip()


def _tokens(text: str) -> list[str]:
    return [t for t in re.split(r"[^A-Za-z0-9.]+", text) if t]


def normalize_taxon(model_id: object, rules: Mapping) -> TaxonMatch:
    """Parse a model_id like 'M_Lactobacillus_plantarum_WCFS1' into taxonomy."""
    raw = str(model_id or "")
    text = _clean(raw)
    text_lower = text.lower()
    toks = _tokens(text)
    lower = [t.lower() for t in toks]

    # Drop AGORA2 model prefix 'M'
    if lower and lower[0] == "m":
        lower, toks = lower[1:], toks[1:]

    genus = species = subspecies = ""
    strain_tokens: list[str] = []
    if len(lower) >= 2:
        genus = toks[0]
        species = lower[1]
        if len(lower) >= 4 and lower[2] in {"subsp", "subspecies"}:
            subspecies = lower[3]
            strain_tokens = toks[4:]
        else:
            strain_tokens = toks[2:]
    elif re.search(r"\bL\.\s+plantarum\b", text, flags=re.IGNORECASE):
        genus, species = "Lactobacillus", "plantarum"

    excluded = {s.lower() for s in rules.get("excluded_from_exact_plantarum", [])}
    is_paraplantarum = species == "paraplantarum" or "paraplantarum" in text_lower

    # Normalize abbreviated genus
    if genus.lower() in {"l", "l."} and species == "plantarum":
        genus = "Lactobacillus"

    lacto_aliases = {a.lower() for a in rules.get("lactobacillus_genus_aliases", [])}
    is_lacto = genus.lower() in lacto_aliases
    is_lp_exact = (
        is_lacto
        and species == "plantarum"
        and not is_paraplantarum
        and species not in excluded
    )
    is_related_lactobacillus = is_lacto and not is_lp_exact

    # Exact strain token (only meaningful for exact L. plantarum)
    known = {k.lower(): v for k, v in rules.get("known_lp_strains", {}).items()}
    lp_strain_token = ""
    for alias, canonical in known.items():
        if re.search(rf"(?<![a-z0-9]){re.escape(alias)}(?![a-z0-9])", text_lower):
            lp_strain_token = canonical
            break
    if not lp_strain_token and strain_tokens:
        lp_strain_token = "_".join(strain_tokens)

    genus_species_key = f"{genus}_{species}" if genus and species else genus
    normalized_taxon = genus_species_key

    if is_paraplantarum:
        confidence = "paraplantarum_excluded_from_plantarum"
    elif is_lp_exact and lp_strain_token:
        confidence = "exact_l_plantarum_strain"
    elif is_lp_exact:
        confidence = "exact_l_plantarum_species"
    elif is_related_lactobacillus:
        confidence = "related_lactobacillus"
    elif genus:
        confidence = "other_taxon"
    else:
        confidence = "unparsed"

    return TaxonMatch(
        raw_model_id=raw,
        normalized_genus=genus,
        normalized_species=species,
        normalized_subspecies=subspecies,
        normalized_strain=lp_strain_token,
        normalized_taxon=normalized_taxon,
        genus_species_key=genus_species_key,
        is_lp_exact=is_lp_exact,
        is_paraplantarum=is_paraplantarum,
        is_related_lactobacillus=is_related_lactobacillus,
        lp_strain_token=lp_strain_token,
        taxonomy_confidence=confidence,
    )


def is_probiotic_deployable(match: TaxonMatch, rules: Mapping) -> bool:
    allow = set(rules.get("probiotic_deployable_species", []))
    return match.genus_species_key in allow


# --------------------------------------------------------------------------
# Evidence transfer: evidence measured on `evidence_*` -> candidate `match`
# --------------------------------------------------------------------------
def transfer_match_type(
    match: TaxonMatch,
    evidence_genus: str,
    evidence_species: str,
    evidence_strain: str,
) -> str:
    """Return the match-type key (into transfer_coefficients) for transferring
    evidence from (evidence_genus/species/strain) onto candidate `match`.

    HARD RULE: a paraplantarum candidate receiving plantarum evidence is
    `unrelated_taxon` (coefficient 0) — never species-level, never exact.
    """
    eg, es, est = (
        str(evidence_genus or "").lower(),
        str(evidence_species or "").lower(),
        str(evidence_strain or "").lower(),
    )

    # paraplantarum can never inherit plantarum evidence as plantarum
    if match.is_paraplantarum and es == "plantarum":
        return "paraplantarum_to_plantarum"

    cand_genus = match.normalized_genus.lower()
    cand_species = match.normalized_species.lower()
    cand_strain = (match.lp_strain_token or "").lower()

    # exact strain: identity match on strain token AND same species
    if (
        est
        and cand_strain
        and cand_strain == est
        and cand_species == es
    ):
        return "exact_strain"

    # same species (genomic similarity unknown) -> species-level transfer
    if cand_species and cand_species == es and cand_genus == eg:
        return "same_species_unknown_similarity"
    # genus alias families treated as same genus when species differs
    lacto = {"lactobacillus", "lactiplantibacillus", "lacticaseibacillus"}
    if cand_genus and (cand_genus == eg or (cand_genus in lacto and eg in lacto)):
        return "same_genus"
    return "unrelated_taxon"


def transfer_coefficient(match_type: str, coeff_table: Mapping[str, float]) -> float:
    return float(coeff_table.get(match_type, 0.0))


def evidence_level_from_match_type(match_type: str) -> str:
    return {
        "exact_strain": "exact_strain",
        "close_strain": "close_strain",
        "same_species_with_genomic_similarity": "species_level_transfer",
        "same_species_unknown_similarity": "species_level_transfer",
        "same_genus": "genus_level_transfer",
        "unrelated_taxon": "no_transferable_evidence",
        "paraplantarum_to_plantarum": "no_transferable_evidence",
    }.get(match_type, "no_transferable_evidence")

