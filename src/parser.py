from __future__ import annotations

import json
import re
import time
from pathlib import Path
from urllib.parse import quote

from Bio.Align import PairwiseAligner
import requests


KEGG_BASE = "https://rest.kegg.jp"
KEGG_ORGANISM_CODES = {"8469": "cmy"}
KEGG_SEQUENCE_MIN_COVERAGE = 0.85
KEGG_SEQUENCE_MIN_IDENTITY = 0.95

DATA_DIR = Path("data")

FIELDS = ",".join([
    "accession", "gene_primary", "organism_name", "organism_id",
    "protein_name", "length", "sequence", "cc_pathway",
    "go", "cc_function", "cc_alternative_products",
])


def kegg_conv_uniprot(accession):
    """Koppel een UniProt-accession aan KEGG-gen-ID's."""
    url = f"{KEGG_BASE}/conv/genes/uniprot:{accession}"
    r = requests.get(url, timeout=30)
    r.raise_for_status()
    time.sleep(0.2)
    kegg_ids = []
    for line in r.text.strip().splitlines():
        parts = line.split("\t")
        if len(parts) >= 2 and parts[0] == f"up:{accession}":
            kegg_ids.append(parts[1])
    return kegg_ids


def kegg_link_pathways(kegg_gene_id):
    """Geef de pathway-ID's die aan een KEGG-gen-ID gekoppeld zijn."""
    url = f"{KEGG_BASE}/link/pathway/{kegg_gene_id}"
    r = requests.get(url, timeout=30)
    r.raise_for_status()
    time.sleep(0.2)
    pathway_ids = []
    for line in r.text.strip().splitlines():
        parts = line.split("\t")
        if parts:
            pid = parts[1].replace("path:", "")
            pathway_ids.append(pid)
    return pathway_ids


def _kegg_genes_by_sequence(hit):
    """Zoek een KEGG-gen op naam en bevestig het met de eiwitsequentie."""
    organism = KEGG_ORGANISM_CODES.get(str(hit.get("organism_id")))
    protein_name = hit.get("protein_name")
    sequence = hit.get("sequence")
    if not organism or not protein_name or not sequence:
        return []

    query = re.sub(r"[^A-Za-z0-9 _-]", " ", protein_name).strip()
    if not query:
        return []
    url = f"{KEGG_BASE}/find/{organism}/{quote(query, safe='-_')}"
    response = requests.get(url, timeout=30)
    response.raise_for_status()
    time.sleep(0.2)
    gene_ids = [
        line.split("\t", 1)[0]
        for line in response.text.splitlines()
        if "\t" in line
    ]

    matching_gene_ids = []
    for gene_id in gene_ids:
        response = requests.get(
            f"{KEGG_BASE}/get/{gene_id}/aaseq",
            timeout=30,
        )
        response.raise_for_status()
        kegg_sequence = "".join(
            line.strip()
            for line in response.text.splitlines()
            if line and not line.startswith(">")
        )
        if _sequences_match(sequence, kegg_sequence):
            matching_gene_ids.append(gene_id)
        time.sleep(0.2)

    return matching_gene_ids if len(matching_gene_ids) == 1 else []


def _sequences_match(sequence, kegg_sequence):
    """Require a strong, near-full-length sequence match to a KEGG protein."""
    if not sequence or not kegg_sequence:
        return False

    aligner = PairwiseAligner()
    aligner.mode = "local"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.open_gap_score = -5
    aligner.extend_gap_score = -0.5
    alignment = aligner.align(sequence, kegg_sequence)[0]
    query_blocks, target_blocks = alignment.aligned
    aligned_length = sum(end - start for start, end in query_blocks)
    if not aligned_length:
        return False

    identical = sum(
        sequence[query_start + offset] == kegg_sequence[target_start + offset]
        for (query_start, query_end), (target_start, _) in zip(
            query_blocks,
            target_blocks,
        )
        for offset in range(query_end - query_start)
    )
    coverage = aligned_length / len(sequence)
    identity = identical / aligned_length
    return (
        coverage >= KEGG_SEQUENCE_MIN_COVERAGE
        and identity >= KEGG_SEQUENCE_MIN_IDENTITY
    )


def kegg_get_pathway_info(pathway_id):
    """Geef de naam en classificatie van een KEGG-pathway."""
    url = f"{KEGG_BASE}/get/{pathway_id}"
    r = requests.get(url, timeout=30)
    r.raise_for_status()
    time.sleep(0.2)
    name = None
    classification = None
    for line in r.text.splitlines():
        if line.startswith("NAME"):
            name = line[12:].strip()
        elif line.startswith("CLASS"):
            classification = line[12:].split(";", 1)[0].strip()
    return name, classification


def kegg_get_pathway_name(pathway_id):
    """Geef de naam van een KEGG-pathway."""
    name, _ = kegg_get_pathway_info(pathway_id)
    return name


def _get(url, out_path):
    """Download JSON indien nodig en geef de inhoud van de cache terug."""
    if not out_path.is_file():
        r = requests.get(url, timeout=60)
        r.raise_for_status()
        out_path.parent.mkdir(parents=True, exist_ok=True)
        out_path.write_text(r.text, encoding="utf-8")
        time.sleep(0.2)
    return json.loads(out_path.read_text(encoding="utf-8"))


def download_uniprot(accession):
    """Download en geef het UniProt-JSON-record van een accession terug."""
    url = (
        f"https://rest.uniprot.org/uniprotkb/{accession}.json"
        f"?fields={FIELDS}"
    )
    return _get(url, DATA_DIR / f"{accession}.json")


def _first_nested_value(items, *keys, default=None):
    """Geef de eerste waarde terug die via de opgegeven sleutels wordt gevonden."""
    for item in items or []:
        value = item
        for key in keys:
            value = value.get(key) if isinstance(value, dict) else value
            if value is None:
                break
        else:
            return value
    return default


def _comment_texts(comments, comment_type):
    """Geef de tekstwaarden van een UniProt-commentaartype terug."""
    return [
        text["value"]
        for comment in comments
        if comment.get("commentType") == comment_type
        for text in comment.get("texts", [])
    ]


def parse_uniprot(entry):
    """Haal de databaseannotaties uit een UniProt-record."""
    genes = entry.get("genes", [])
    comments = entry.get("comments", [])

    go_terms = []
    for xref in entry.get("uniProtKBCrossReferences", []):
        if xref.get("database") != "GO":
            continue
        for p in xref.get("properties", []):
            if p.get("key") == "GoTerm" and ":" in p["value"]:
                aspect, term = p["value"].split(":", 1)
                go_terms.append({
                    "go_id": xref["id"],
                    "aspect": aspect,
                    "term": term,
                })

    return {
        "gene_primary": _first_nested_value(genes, "geneName", "value"),
        "organism_name": entry.get("organism", {}).get("scientificName"),
        "organism_id": entry.get("organism", {}).get("taxonId"),
        "protein_name": _first_nested_value(
            [entry.get("proteinDescription", {})],
            "recommendedName",
            "fullName",
            "value",
        ),
        "length": entry.get("sequence", {}).get("length"),
        "sequence": entry.get("sequence", {}).get("value"),
        "cc_pathway": _comment_texts(comments, "PATHWAY"),
        "go_terms": go_terms,
        "cc_function": (_comment_texts(comments, "FUNCTION") or [None])[0],
    }


def build_gn_lookup(fasta_path):
    """Koppel UniProt-accessions aan genennamen uit FASTA-headers."""
    lookup = {}
    with open(fasta_path) as f:
        for line in f:
            if not line.startswith(">"):
                continue
            parts = line[1:].split("|")
            if len(parts) < 3:
                continue
            accession = parts[1]
            for token in line.split():
                if token.startswith("GN="):
                    lookup[accession] = token[3:]
                    break
    return lookup


def build_isoform_records(fasta_path):
    """Lees isoformannotaties, accessions en genen uit FASTA-headers."""
    isoforms = []
    with open(fasta_path) as f:
        for line in f:
            if not line.startswith(">"):
                continue
            parts = line[1:].strip().split("|", 2)
            if len(parts) < 3:
                continue
            description = parts[2].split(" ", 1)
            if len(description) < 2:
                continue
            protein_name = description[1].split(" OS=", 1)[0]
            if "isoform" not in protein_name.casefold():
                continue

            gene_id = next(
                (
                    token[3:]
                    for token in line.split()
                    if token.startswith("GN=")
                ),
                None,
            )
            organism = (
                line.split(" OS=", 1)[1].split(" OX=", 1)[0]
                if " OS=" in line and " OX=" in line
                else None
            )
            if gene_id:
                isoforms.append({
                    "accession": parts[1],
                    "gene_id": gene_id,
                    "organism_name": organism,
                    "isoform_name": protein_name,
                })
    return isoforms


def enrich_hits(hits, gn_lookup=None):
    """Voeg UniProt- en KEGG-annotaties toe aan BLAST-hits."""
    gn_lookup = gn_lookup or {}
    uniprot_cache = {}
    kegg_cache = {}

    for hit in hits:
        acc = hit["accession"]
        if acc not in uniprot_cache:
            uniprot_cache[acc] = parse_uniprot(download_uniprot(acc))
        hit.update(uniprot_cache[acc])

        if not hit.get("gene_primary"):
            hit["gene_primary"] = gn_lookup.get(acc)

        if acc not in kegg_cache:
            kegg_gene_ids = kegg_conv_uniprot(acc)
            if not kegg_gene_ids:
                kegg_gene_ids = _kegg_genes_by_sequence(hit)
            pathways = {}
            for gene_id in kegg_gene_ids:
                for pid in kegg_link_pathways(gene_id):
                    if pid not in pathways:
                        name, classification = kegg_get_pathway_info(pid)
                        pathways[pid] = name
                        if classification == "Metabolism":
                            organism = gene_id.split(":", 1)[0]
                            global_pathway_id = f"{organism}01100"
                            if global_pathway_id not in pathways:
                                pathways[global_pathway_id] = (
                                    kegg_get_pathway_name(global_pathway_id)
                                )
            kegg_cache[acc] = pathways

        if kegg_cache[acc]:
            hit["kegg_pathways"] = kegg_cache[acc]

    return hits