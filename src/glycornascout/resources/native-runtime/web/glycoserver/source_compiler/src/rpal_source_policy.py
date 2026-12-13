#!/usr/bin/env python3
# Purpose: Apply species-independent source support, class QC and functional sequence collapse
# Created: 2026-10-26
# Creator: Quasimodo
# Last modified: 2026-10-26

from collections import defaultdict
import re


def field(record, key, default=""):
    return record.get("fields", {}).get(key, [default]) or [default]


def joined(record, key):
    return "|".join(field(record, key))


def edit_one(a, b):
    """True iff global Levenshtein distance is at most one (no aligner heuristic)."""
    if abs(len(a) - len(b)) > 1:
        return False
    if len(a) == len(b):
        differences = 0
        for x, y in zip(a, b):
            if x != y:
                differences += 1
                if differences > 1:
                    return False
        return True
    if len(a) > len(b):
        a, b = b, a
    for i, x in enumerate(a):
        if x != b[i]:
            return a[i:] == b[i + 1:]
    return True


class RepresentativeIndex:
    """Exact two-end pigeonhole index; safe for substitution and one-base indels."""

    def __init__(self):
        self.index = defaultdict(list)
        self.sequences = {}

    def add(self, ident, sequence):
        self.sequences[ident] = sequence
        half = len(sequence) // 2
        self.index[(len(sequence), 0, sequence[:half])].append(ident)
        self.index[(len(sequence), 1, sequence[-half:] if half else "")].append(ident)

    def candidates(self, sequence):
        candidates = set()
        for length in range(max(1, len(sequence) - 1), len(sequence) + 2):
            half = length // 2
            candidates.update(self.index.get((length, 0, sequence[:half]), []))
            candidates.update(self.index.get((length, 1, sequence[-half:] if half else ""), []))
        return candidates

    def match(self, sequence):
        for ident in sorted(self.candidates(sequence)):
            if edit_one(sequence, self.sequences[ident]):
                return ident
        return None



def text(record):
    return " ".join(joined(record, k) for k in ("gene", "product", "description"))


def databases(record):
    return {x.upper() for x in field(record, "expert_db") if x}


def warnings(record):
    return sorted(set(field(record, "qc_warning")) - {"none", ""})


def compartment(record):
    # RNase MRP's name contains 'mitochondrial' but does not identify an organelle.
    so = set(field(record, "so_rna_type_name"))
    if "mitochond" in joined(record, "organelle").lower() or any(x.startswith("mt_") for x in so):
        return "mitochondrial"
    if field(record, "rna_type")[0] in ("rRNA", "tRNA") and "mitochond" in joined(record, "description").lower():
        return "mitochondrial"
    if re.search(r"chloroplast|plastid", joined(record, "organelle") + " " + joined(record, "description"), re.I):
        return "plastid"
    return "nuclear_or_cytosolic"


def category(record):
    source_type = field(record, "rna_type")[0]
    so = set(field(record, "so_rna_type_name"))
    description = text(record).lower()
    if source_type in ("miRNA", "pre miRNA") or (
        source_type in ("ncRNA", "misc RNA", "other")
        and re.search(r"\b(?:microrna|mirna|[a-z]{3}-mir|mir-\d)", description)
    ):
        return "miRNA"
    if source_type == "tRNA" or "tRNA" in so:
        return "tRNA"
    if source_type == "rRNA" or "rRNA" in so:
        return "rRNA"
    if "RNA_7SK" in so or re.search(r"\b7sk\b", description):
        return "7SK-RNA"
    if source_type in ("ncRNA", "misc RNA", "other"):
        if "snRNA" in so:
            return "snRNA"
        if "signal recognition particle RNA" in description and field(record, "rfam_id") == ["RF00017"]:
            return "SRP RNA"
    return source_type


AMINO = "Ala|Arg|Asn|Asp|Cys|Gln|Glu|Gly|His|Ile|Leu|Lys|Met|Phe|Pro|Ser|Thr|Trp|Tyr|Val|Sec"


def trna_identity(record):
    value = text(record)
    amino = {x.title() for x in re.findall(r"\btRNA[- ](" + AMINO + r")\b", value, re.I)}
    pairs = {(a.title(), b.upper().replace("U", "T")) for a, b in re.findall(
        r"\btRNA[- ](" + AMINO + r")(?:-|\s*\()([ACGTU]{3})(?![ACGTU])", value, re.I)}
    # ENA trnL-uaa/trnL(taa) records may mix codon and anticodon conventions.
    # Do not infer their anticodon from a short gene alias or from sequence position.
    if len(amino) > 1 or len(pairs) > 1:
        return "", "conflicting_amino_acid_or_anticodon", bool(amino)
    if len(pairs) == 1:
        a, b = next(iter(pairs))
        return f"{a}:{b}", "standard_tRNA_name", True
    return "", "anticodon_unresolved", bool(amino)


def mirna_state(record, config):
    value = text(record)
    if field(record, "rna_type")[0] == "pre miRNA" or re.search(r"\b(?:precursor|pre[- ]?miRNA)\b", value, re.I):
        return "precursor"
    if (field(record, "rna_type")[0] == "miRNA"
            and int(field(record, "length")[0]) <= config["admission"]["mature_mirna_max_length"]
            and databases(record) & set(config["admission"]["mature_mirna_databases"])):
        return "mature_source_supported"
    return "source_miRNA_form_unspecified"

def admission(record, config):
    cat = category(record)
    source_type = field(record, "rna_type")[0]
    so = set(field(record, "so_rna_type_name"))
    dbs = databases(record)
    rfam = bool(joined(record, "rfam_id"))
    if cat == "miRNA":
        state = mirna_state(record, config)
        if state == "mature_source_supported":
            return "A_MATURE_MIRNA_SOURCE_SUPPORTED", True
        if rfam and dbs & set(config["admission"]["precursor_databases"]):
            return "A_CURATED_OR_ENSEMBL_RFAM_MIRNA", True
        return "A_MIRNA_INSUFFICIENT_CLASS_SUPPORT", False
    if cat == "tRNA":
        _, _, named = trna_identity(record)
        if "GTRNADB" in dbs or named or (compartment(record) == "mitochondrial" and "ENA" in dbs and "tRNA" in so):
            return "A_TRNA_SOURCE_OR_FUNCTION_NAME", True
        return "A_TRNA_NO_SOURCE_OR_FUNCTION_NAME", False
    if cat in config["admission"]["typed_ncrna"] or cat == "7SK-RNA":
        if "ncRNA" in so:
            return "A_TYPED_NCRNA_ONTOLOGY", True
        return "A_TYPE_ONTOLOGY_UNSUPPORTED", False
    if source_type == "ncRNA" and so == {"ncRNA"}:
        named = any(re.search(p, text(record), re.I) for p in config["admission"]["generic_ncrna_description_patterns"])
        if named and (rfam or not config["admission"]["generic_require_rfam"]):
            return "A_NAMED_GENERIC_NCRNA", True
    return "A_OUTSIDE_DEFINED_NCRNA_SCOPE", False


def rrna_subunit(record):
    # Prefer explicit sequence annotation to known inconsistent generic SO labels.
    labels = {m.upper().replace(".", "_") for m in re.findall(
        r"\b(4\.5S|5\.8S|5S|12S|16S|18S|23S|25S|26S|28S)\b", text(record), re.I)}
    if len(labels) == 1:
        return next(iter(labels))
    if len(labels) > 1:
        return ""
    value = text(record).lower()
    if "large subunit" in value:
        return "LSU"
    if "small subunit" in value:
        return "SSU"
    return ""


def qc(record, config):
    found = warnings(record)
    known = set(config["qc"]["reject_warnings"]) | {"missing_rfam_match"} | set(config["qc"]["orf_warnings"])
    if set(found) - known:
        raise ValueError(f"Unknown QC warning {record['id']}: {found}")
    if (field(record, "qc_warning_found")[0] == "True") != bool(found):
        raise ValueError(f"Inconsistent QC flags {record['id']}")
    reasons = []
    for w in found:
        if w in config["qc"]["reject_warnings"]:
            reasons.append("Q_" + w.upper())
    partial = bool(re.search(r"\b(?:partial|incomplete|fragment)\b", text(record), re.I))
    if partial and config["qc"]["reject_explicit_partial"]:
        reasons.append("Q_EXPLICIT_PARTIAL_OR_FRAGMENT")
    if "missing_rfam_match" in found:
        cat = category(record)
        supported = (cat == "tRNA" and admission(record, config)[1]) or (
            cat == "rRNA" and databases(record) & {"ENA", "REFSEQ"} and bool(rrna_subunit(record)) and not partial)
        if not supported:
            reasons.append("Q_MISSING_RFAM_WITHOUT_CLASS_SUPPORT")
    if set(found) & set(config["qc"]["orf_warnings"]):
        cat = category(record)
        if not (cat in config["admission"]["typed_ncrna"] + ["7SK-RNA"]
                and len([x for x in field(record, "rfam_id") if x]) == 1 and "ncRNA" in field(record, "so_rna_type_name")):
            reasons.append("Q_ORF_WITHOUT_DEFINED_NCRNA_FAMILY")
    return sorted(set(reasons)), partial


def function_identity(record, config):
    """Return a strict key, or no key: unknown annotations never bridge families."""
    cat = category(record)
    comp = compartment(record)
    value = text(record)
    rfams = [x for x in field(record, "rfam_id") if x]
    rfam = rfams[0] if len(rfams) == 1 else ""
    if len(rfams) > 1:
        return "", "conflicting_rfam_annotations"
    if cat == "tRNA":
        ident, reason, _ = trna_identity(record)
        return (f"tRNA:{comp}:{ident}" if ident else ""), reason
    if cat == "miRNA":
        state = mirna_state(record, config)
        names = {re.sub(r"^mir-?", "mir", m.lower()) for m in re.findall(
            r"\b(?:[a-z]{3}-)?((?:mir-?\d+[a-z]*(?:-\d+)?|let-7[a-z]*(?:-\d+)?)(?:-[35]p)?)\b", value, re.I)}
        if len(names) == 1:
            return f"miRNA:{state}:{next(iter(names))}:{rfam}", "explicit_miRNA_member"
        return "", "miRNA_member_unresolved_or_conflicting"
    if cat == "rRNA":
        unit = rrna_subunit(record)
        # Generic LSU/SSU is too broad without family evidence.
        if unit and (rfam or unit not in ("LSU", "SSU")):
            return f"rRNA:{comp}:{unit}:{rfam}", "subunit_and_compartment"
        return "", "rRNA_subunit_unresolved"
    if cat in ("snRNA", "7SK-RNA", "SRP RNA"):
        names = {m.upper() for m in re.findall(r"\b(?:U\d+(?:atac)?|7SK|7SL)\b", value, re.I)}
        if len(names) == 1 and rfam:
            return f"{cat}:{next(iter(names))}:{rfam}", "named_snRNA_or_SRP_member"
    if cat in ("snoRNA", "scaRNA", "scRNA"):
        names = {m.upper() for m in re.findall(r"\b(?:SNORD\d+[A-Z]*|SNORA\d+[A-Z]*|U\d+[A-Z]*)\b", value, re.I)}
        # A specific family plus a non-generic product supports the remaining named snoRNAs.
        products = sorted(set(field(record, "product")) - {"", "scaRNA", "snoRNA"})
        if len(names) == 1 and rfam:
            return f"{cat}:{next(iter(names))}:{rfam}", "named_snoRNA_member"
        if not names and len(products) == 1 and rfam:
            return f"{cat}:{products[0].lower()}:{rfam}", "specific_product_and_rfam"
    if cat == "Y RNA":
        names = {m.upper() for m in re.findall(r"\bY[1-5]\b", value, re.I)}
        if len(names) == 1 and rfam:
            return f"Y-RNA:{next(iter(names))}:{rfam}", "named_Y_member"
    if cat in ("RNase P RNA", "RNase MRP RNA", "hammerhead ribozyme", "telomerase RNA") and rfam:
        return f"{cat}:{rfam}", "defined_catalytic_RNA_family"
    return "", "functional_member_unresolved_exact_only"


def rank(record, config):
    cat = category(record)
    key = "database_rank_tRNA" if cat == "tRNA" else "database_rank_miRNA" if cat == "miRNA" else "database_rank_other"
    dbs = databases(record)
    order = config["deduplication"][key]
    db_rank = min((i for i, x in enumerate(order) if x in dbs), default=len(order))
    return (bool(warnings(record)), bool(re.search(r"\bpartial\b", text(record), re.I)),
            db_rank, -int(field(record, "n_xrefs", "0")[0]), record["id"])


def collapse(ids, sequences, records, identities, config, metric="substitution", global_groups=False, legacy_priority=False):
    """Exact sequence units precede approximate merging, preserving all annotations."""
    ordering = lambda i: rank(records[i], config)
    units = defaultdict(list)
    for ident in ids:
        units[sequences[ident]].append(ident)
    chosen = {}
    effective = {}
    for seq, members in units.items():
        chosen[seq] = min(members, key=ordering)
        keys = {identities[i][0] for i in members}
        effective[seq] = next(iter(keys)) if len(keys) == 1 and "" not in keys else ""
    indexes = defaultdict(RepresentativeIndex)
    mapping, retained, steps = {}, [], {}
    for seq in sorted(units, key=lambda s: ordering(chosen[s])):
        owner = chosen[seq]
        key = "ALL" if global_groups else effective[seq]
        match = None
        if key:
            idx = indexes[key]
            for other in sorted(idx.candidates(seq), key=ordering):
                other_seq = idx.sequences[other]
                if metric == "substitution" and len(seq) != len(other_seq):
                    continue
                if edit_one(seq, other_seq):
                    match = other
                    break
        if match is None:
            match = owner
            retained.append(owner)
            if key:
                indexes[key].add(owner, seq)
        for ident in units[seq]:
            mapping[ident] = match
            if ident == match:
                steps[ident] = "retained"
            elif seq == sequences[match]:
                steps[ident] = "exact_duplicate"
            else:
                steps[ident] = "same_function_single_substitution" if len(seq) == len(sequences[match]) else "same_function_single_indel"
    return retained, mapping, steps, effective
