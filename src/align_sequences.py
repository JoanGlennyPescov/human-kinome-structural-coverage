"""
align_sequences.py — one_to_one merge on domain_id, no duplication possible
"""

import pandas as pd
from tqdm import tqdm
from Bio import pairwise2
from Bio.Align import substitution_matrices
from .utils import log, RESULTS_TBL

BLOSUM62 = substitution_matrices.load("BLOSUM62")


def _pct_identity(seq_a, seq_b):
    if not seq_a or not seq_b:
        return 0.0
    alignments = pairwise2.align.localds(
        seq_a, seq_b, BLOSUM62, -11, -1, one_alignment_only=True,
    )
    if not alignments:
        return 0.0
    aln     = alignments[0]
    matches = sum(a == b for a, b in zip(aln.seqA, aln.seqB)
                  if a != "-" and b != "-")
    aln_len = sum(1 for a, b in zip(aln.seqA, aln.seqB)
                  if a != "-" or b != "-")
    return round(100.0 * matches / aln_len, 2) if aln_len > 0 else 0.0


def find_nearest_homologs(kinase_df, coverage_df):
    assert "domain_id" in kinase_df.columns,   "domain_id missing from kinase_df"
    assert "domain_id" in coverage_df.columns, "domain_id missing from coverage_df"
    assert kinase_df["domain_id"].is_unique,   "domain_id not unique in kinase_df"
    assert coverage_df["domain_id"].is_unique, "domain_id not unique in coverage_df"

    merged = kinase_df.merge(
        coverage_df[["domain_id", "has_kinase_domain_structure", "coverage_class"]],
        on="domain_id",
        how="left",
        validate="one_to_one",
    )

    assert len(merged) == len(kinase_df), \
        f"Unexpected row change: {len(kinase_df)} -> {len(merged)}"

    dark   = merged[merged["coverage_class"] == "dark"].reset_index(drop=True)
    solved = merged[merged["has_kinase_domain_structure"] == True].reset_index(drop=True)

    log.info("Dark domains to align:    %d  (unique proteins: %d)",
             len(dark), dark["uniprot_id"].nunique())
    log.info("Solved domains (targets): %d", len(solved))

    if dark.empty:
        return pd.DataFrame()

    rows = []
    for _, dk in tqdm(dark.iterrows(), total=len(dark),
                      desc="Aligning dark kinase domains"):
        dseq = dk.get("kinase_domain_seq") or dk.get("sequence", "")
        if not dseq or pd.isna(dseq):
            continue

        best_pct  = -1.0
        best_uid  = ""
        best_gene = ""

        for _, sk in solved.iterrows():
            sseq = sk.get("kinase_domain_seq") or sk.get("sequence", "")
            if not sseq or pd.isna(sseq):
                continue
            pct = _pct_identity(str(dseq), str(sseq))
            if pct > best_pct:
                best_pct  = pct
                best_uid  = sk["uniprot_id"]
                best_gene = sk.get("gene_symbol", "")

        rows.append({
            "domain_id":                 dk["domain_id"],
            "uniprot_id":                dk["uniprot_id"],
            "gene_symbol":               dk.get("gene_symbol", ""),
            "domain_num":                dk.get("domain_num", 1),
            "idg_dark_kinase":           dk.get("idg_dark_kinase", False),
            "kinase_group":              dk.get("kinase_group", ""),
            "kinase_family":             dk.get("kinase_family", ""),
            "kinase_domain_seq_length":  len(str(dseq)),
            "nearest_homolog_uniprot":   best_uid,
            "nearest_homolog_gene":      best_gene,
            "pct_identity":              best_pct,
            "homology_modeling_feasible": best_pct >= 30.0,
            "alignment_method":          "SW_local_BLOSUM62_gap-11/-1",
        })

    result = pd.DataFrame(rows).sort_values("pct_identity", ascending=False)
    assert result["domain_id"].is_unique, "Duplicate domain_ids in alignment output"
    log.info("Alignment complete: %d rows, %d unique proteins",
             len(result), result["uniprot_id"].nunique())

    out = RESULTS_TBL / "dark_kinases_nearest_homologs.csv"
    result.to_csv(out, index=False)
    log.info("Saved -> %s", out)
    return result
