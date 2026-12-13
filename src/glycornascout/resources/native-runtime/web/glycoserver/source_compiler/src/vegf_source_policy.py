# Purpose: Preserve VEGF canonical classification, metadata priority and curated reference selection rules
# Created: 2026-11-07
# Creator: Quasimodo
# Last modified: 2026-11-07
"""Pure policy functions copied from the recorded prior reference builder; no source I/O."""
from __future__ import annotations
from collections import Counter
import re

RNA_TYPES = ["rRNA", "tRNA", "snoRNA", "snRNA", "scaRNA", "premiRNA", "miRNA",
             "vault-RNA", "Y-RNA", "scRNA", "telomerase-RNA", "RNase-MRP-RNA", "RNase-P-RNA"]
TYPE_PRIORITY = {t: i for i, t in enumerate(RNA_TYPES)}
LOW_COPY_TYPES = {"vault-RNA", "Y-RNA", "scRNA", "telomerase-RNA", "RNase-MRP-RNA", "RNase-P-RNA"}

def canonical_match(gene_names, rules):
    matches = []
    for gene in gene_names:
        if not gene:
            continue
        for priority, pattern, rx, out in rules:
            if rx.fullmatch(gene) or rx.match(gene):
                matches.append((priority, -len(pattern), out, gene, pattern))
    if not matches:
        return None
    matches.sort()
    return matches[0]


def extract_description_genes(text):
    """Extract candidate gene symbols from free-text descriptions.

    RNAcentral descriptions often carry the HGNC symbol in parentheses, e.g.
    "small nucleolar RNA, H/ACA box 4 (SNORA4)" or
    "small NF90 (ILF3) associated RNA B1 (SNAR-B1, SNAR-B2)".
    """
    genes = []
    if not text:
        return genes
    for group in re.findall(r"\(([^)]*)\)", text):
        for token in re.split(r"[,;]", group):
            token = token.strip()
            if token and token not in genes:
                genes.append(token)
    return genes


def gene_candidates(rec):
    genes = []
    for _, gene, _ in rec.get("gtrnadb", []):
        if gene and gene not in genes:
            genes.append(gene)
    for _, gene, _ in rec.get("mirbase", []):
        if gene and gene not in genes:
            genes.append(gene)
    for _, gene, _ in rec.get("refseq", []):
        if gene and gene not in genes:
            genes.append(gene)
    for _, gene, _ in rec.get("snorna", []):
        if gene and gene not in genes:
            genes.append(gene)
    for _, gene, _ in rec.get("hgnc", []):
        if gene and gene not in genes:
            genes.append(gene)
    for gene in sorted(rec.get("ncbi_symbols", set())):
        if gene and gene not in genes:
            genes.append(gene)
    for gene in extract_description_genes(rec.get("description") or rec.get("fasta_desc")):
        if gene and gene not in genes:
            genes.append(gene)
    return genes


def choose_output_type(rec, type_map, excludes, canonical_rules, conditions):
    genes = gene_candidates(rec)
    cm = canonical_match(genes, canonical_rules)
    if cm:
        # A mature miRNA record often carries the host MIR* symbol in its
        # description; do not let the MIR*->premiRNA override turn it into a
        # pre-miRNA. Only override when the record is pre-miRNA or lacks the
        # mature miRNA type.
        rna_types = rec.get("rna_types", set())
        if not (cm[2] == "premiRNA" and "miRNA" in rna_types
                and "pre_miRNA" not in rna_types):
            return cm[2], "canonical_gene", cm
    types = sorted(rec.get("rna_types", set()), key=lambda t: TYPE_PRIORITY.get(type_map.get(t, t), 99))
    for t in types:
        if t == "SRP_RNA":
            if any(re.search(r"RN7SL[123]|signal recognition particle 7SL", g or "", re.I) for g in genes):
                return "scRNA", "rnacentral_type", None
            continue
        if t in excludes:
            continue
        if t in type_map:
            return type_map[t], "rnacentral_type", None
    return None, "excluded", None


def pick_gene_name(rec, output_type, authority, gene_info, acc2gene, canonical):
    if canonical:
        return canonical[3]
    order = authority.get(output_type, {}).get("gene", ["NCBI_SYMBOL", "HGNC", "URS"])
    candidates = {}
    if rec.get("gtrnadb"):
        candidates["GTRNADB"] = rec["gtrnadb"][0][1]
    if rec.get("mirbase"):
        candidates["MIRBASE_GENE"] = rec["mirbase"][0][1]
    if rec.get("hgnc"):
        candidates["HGNC"] = rec["hgnc"][0][1]
    if rec.get("refseq"):
        candidates["REFSEQ_GENE"] = rec["refseq"][0][1]
    if rec.get("ncbi_symbol"):
        candidates["NCBI_SYMBOL"] = rec["ncbi_symbol"]
    for key in order:
        value = candidates.get(key)
        if value:
            return value
    desc_genes = extract_description_genes(rec.get("description") or rec.get("fasta_desc"))
    if desc_genes:
        return desc_genes[0]
    return rec["urs"]


def choose_ncbi_id(rec, output_type):
    refs = rec.get("refseq", [])
    if not refs:
        return ""
    # Prefer accessions whose RNAcentral type matches the selected type.
    type_hint = {"premiRNA": "pre_miRNA", "miRNA": "miRNA", "tRNA": "tRNA", "rRNA": "rRNA",
                 "snoRNA": "snoRNA", "snRNA": "snRNA", "scaRNA": "scaRNA"}.get(output_type, output_type)
    preferred = [a for a, _, t in refs if t == type_hint]
    pool = preferred or [a for a, _, _ in refs]
    return sorted(pool)[0]


def resolve_metadata(urs_meta, type_map, excludes, canonical_rules, conditions,
                     authority, gene_info, symbol2gene, acc2gene, acc_ambiguous):
    stats = Counter()
    for urs, rec in urs_meta.items():
        if "seq" not in rec:
            continue
        output_type, reason, cmatch = choose_output_type(
            rec, type_map, excludes, canonical_rules, conditions)
        if not output_type and rec.get("author_record"):
            output_type = rec["author_record"].get("type", "")
            reason = "author_type"
        rec["output_type"] = output_type
        rec["selection_reason"] = reason
        if not output_type:
            stats["excluded_type"] += 1
            continue
        ncbi_id = choose_ncbi_id(rec, output_type)
        rec["ncbi_id"] = ncbi_id
        gene_id = ""
        if ncbi_id:
            gid = acc2gene.get(ncbi_id)
            if gid:
                gene_id = gid
            elif ncbi_id in acc_ambiguous:
                stats["geneid_ambiguous"] += 1
        if not gene_id:
            gene_name_try = pick_gene_name(rec, output_type, authority, gene_info,
                                           acc2gene, cmatch)
            gid = symbol2gene.get(gene_name_try)
            if gid:
                gene_id = gid
        if not ncbi_id and rec.get("author_record"):
            ncbi_id = rec["author_record"].get("ncbiID", "")
            rec["ncbi_id"] = ncbi_id
        if not gene_id and rec.get("author_record"):
            gene_id = rec["author_record"].get("geneID", "")
        rec["gene_id"] = gene_id
        rec["ncbi_symbol"] = gene_info.get(gene_id, {}).get("symbol", "")
        rec["gene_name"] = pick_gene_name(rec, output_type, authority, gene_info,
                                          acc2gene, cmatch)
        # Product: NCBI Gene description, then GFF3 description, then FASTA description.
        product = gene_info.get(gene_id, {}).get("description", "")
        if not product:
            product = rec.get("description", "")
        if not product:
            product = rec.get("fasta_desc", "")
        rec["product"] = product
        # RFAM: append only to XR_ accessions, matching the author's headers.
        rfams = [rf for rf, _, _ in rec.get("rfam", [])]
        if rfams and ncbi_id.startswith("XR_"):
            rec["gene_id_display"] = f"{gene_id},RFAM:{sorted(rfams)[0]}" if gene_id else f"RFAM:{sorted(rfams)[0]}"
        else:
            rec["gene_id_display"] = gene_id
        if (not rec.get("gene_name") or rec["gene_name"] == urs) and rec.get("author_record"):
            rec["gene_name"] = rec["author_record"].get("gene_name", rec.get("gene_name", urs))
        if not rec.get("product") and rec.get("author_record"):
            rec["product"] = rec["author_record"].get("product", "")
        if not rec.get("gene_name"):
            rec["gene_name"] = urs
        if not rec.get("product"):
            rec["product"] = output_type
        stats["resolved"] += 1
    return stats


def curated_keep_species(group, rules):
    if group.get("author_match"):
        return True, "author_exact"
    seq = group["seq"]
    if len(seq) < 10 or set(seq) - set("ACGTN"):
        return False, "invalid_sequence"
    if not group.get("has_location"):
        allow = rules.get("all", {}).get("allow_no_location_genes", set())
        if group.get("gene_name") not in allow:
            return False, "no_location"
    typ = group["type"]
    rule = rules.get(typ, {})
    desc = (group.get("description") or group.get("product") or "").lower()
    for kw in rule.get("exclude_keywords", []):
        if kw in desc:
            return False, f"keyword_{kw}"
    generic_rx = rule.get("exclude_generic_name")
    if generic_rx and generic_rx.match(group.get("gene_name", "")):
        return False, "generic_name"
    flags = rules.get("_species", {})
    if typ == "tRNA" and flags.get("require_gtrnadb") and not group.get("gtrnadb"):
        return False, "no_gtrnadb"
    if typ == "premiRNA" and flags.get("require_mirbase") and not group.get("mirbase_pre"):
        return False, "no_mirbase_pre"
    if typ == "miRNA":
        if flags.get("require_mirbase") and not group.get("mirbase_mature"):
            return False, "no_mirbase_mature"
        if not (rule.get("min_length", 0) <= len(seq) <= rule.get("max_length", 10**9)):
            return False, "miRNA_length"
    if typ == "rRNA":
        rx = rule.get("canonical_symbol_regex")
        gene = group.get("gene_name", "")
        # Species-general fallback: match canonical rRNA wording in the
        # product/description when the gene symbol is a URS/unknown name.
        drx = rule.get("canonical_description_regex")
        desc = " ".join([group.get("gene_name", ""), group.get("product", ""),
                         group.get("description", "")]).lower()
        desc_ok = bool(drx and drx.search(desc))
        ranges = rule.get("canonical_length_ranges")
        length_ok = True
        if ranges:
            length_ok = any(lo <= len(seq) <= hi for _, lo, hi in ranges)
        loc_ok = (gene.startswith("LOC")
                  and group.get("product", "").lower() in set(rule.get("loc_exact_product", [])))
        if not ((rx and rx.fullmatch(gene)) or (desc_ok and length_ok) or loc_ok):
            return False, "noncanonical_rRNA"
    if typ in LOW_COPY_TYPES:
        allowed = set(rule.get("canonical_genes", []))
        if allowed and group.get("gene_name") not in allowed:
            return False, "noncanonical_lowcopy"
    return True, "kept"


def curated_keep_human(group, rules):
    if group.get("author_match"):
        return True, "author_exact"
    seq = group["seq"]
    if len(seq) < 10 or set(seq) - set("ACGTN"):
        return False, "invalid_sequence"
    if not group.get("has_location"):
        return False, "no_location"
    typ = group["type"]
    rule = rules.get(typ, {})
    desc = (group.get("description") or group.get("product") or "").lower()
    for kw in rule.get("exclude_keywords", []):
        if kw in desc:
            return False, f"keyword_{kw}"
    if typ == "tRNA" and not group.get("gtrnadb"):
        return False, "no_gtrnadb"
    if typ == "premiRNA" and not group.get("mirbase_pre"):
        return False, "no_mirbase_pre"
    if typ == "miRNA" and not group.get("mirbase_mature"):
        return False, "no_mirbase_mature"
    if typ == "miRNA" and not (rule.get("min_length", 0) <= len(seq) <= rule.get("max_length", 10**9)):
        return False, "miRNA_length"
    if typ == "rRNA":
        rx = rule.get("canonical_symbol_regex")
        gene = group.get("gene_name", "")
        # The LOC fallback is only for LOC* genes (the author's two LOC
        # 5S/5.8S entries); otherwise every URS-named 5S/5.8S variant would
        # enter the curated core.
        loc_ok = (gene.startswith("LOC")
                  and group.get("product", "").lower() in set(rule.get("loc_exact_product", [])))
        if not ((rx and rx.fullmatch(gene)) or loc_ok):
            return False, "noncanonical_rRNA"
    if typ in LOW_COPY_TYPES:
        allowed = set(rule.get("canonical_genes", []))
        if allowed and group.get("gene_name") not in allowed:
            return False, "noncanonical_lowcopy"
    return True, "kept"
