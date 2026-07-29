"""
fetch_structures.py

Fixes applied:
  FIX 1: coverage_class now uses num_usable_domain_structures — the count of
          PDB entries that PASS both the resolution gate AND the 70% domain
          overlap check. Previously used raw num_pdb_structures (total entries
          regardless of quality) or num_klifs_structures (which does not
          verify domain coordinates independently).

  FIX 2: RCSB GraphQL residue ranges are now filtered to only include
          aligned_regions where reference_database_accession == target
          uniprot_id. Previously all polymer entity ranges were combined,
          which could include ranges from other proteins in the same assembly.
"""

import json
import time
import requests
import pandas as pd
from tqdm import tqdm
from .utils import log, get_json, RESULTS_TBL

KLIFS_BASE       = "https://klifs.net/api"
RCSB_SEARCH_URL  = "https://search.rcsb.org/rcsbsearch/v2/query"
RCSB_GRAPHQL_URL = "https://data.rcsb.org/graphql"
NATIVE_LIGAND_CODES = {"ADP", "ATP", "ANP", "ACP", "AMP"}
RESOLUTION_CUTOFFS = {
    "x-ray": 3.0, "x ray": 3.0, "neutron": 3.0, "em": 3.0, "nmr": None,
}
MIN_OVERLAP_FRACTION = 0.70


def build_klifs_name_map():
    log.info("Downloading KLIFS kinase name list ...")
    data = get_json(f"{KLIFS_BASE}/kinase_names", params={"species": "HUMAN"})
    if not isinstance(data, list):
        log.warning("Could not fetch KLIFS kinase list")
        return {}
    name_map = {e.get("name", "").upper().strip(): int(e["kinase_ID"])
                for e in data if e.get("kinase_ID") and e.get("name")}
    log.info("KLIFS kinase map built: %d kinases", len(name_map))
    return name_map


def _klifs_structure_stats(kinase_id):
    if kinase_id is None:
        return 0, False, False, False
    data = get_json(f"{KLIFS_BASE}/structures_list",
                    params={"kinase_ID": int(kinase_id)})
    if not isinstance(data, list):
        return 0, False, False, False
    count        = len(data)
    ligand_codes = {str(s.get("ligand", "")).strip().upper() for s in data}
    has_apo      = any(c in ("", "-", "0") for c in ligand_codes)
    has_ligand   = any(c not in ("", "-", "0") for c in ligand_codes)
    has_native   = bool(ligand_codes & NATIVE_LIGAND_CODES)
    return count, has_ligand, has_apo, has_native


def _rcsb_pdb_ids_for_uniprot(uniprot_id):
    query = {
        "query": {"type": "terminal", "service": "text", "parameters": {
            "attribute": ("rcsb_polymer_entity_container_identifiers"
                          ".reference_sequence_identifiers.database_accession"),
            "operator": "exact_match", "value": uniprot_id,
        }},
        "return_type": "entry",
        "request_options": {"return_all_hits": True},
    }
    try:
        r = requests.post(RCSB_SEARCH_URL, data=json.dumps(query),
                          headers={"Content-Type": "application/json"}, timeout=30)
        r.raise_for_status()
        time.sleep(0.2)
        return [h["identifier"] for h in r.json().get("result_set", [])]
    except Exception as e:
        log.debug("RCSB search error for %s: %s", uniprot_id, e)
        return []


def _rcsb_chain_details(pdb_ids, target_uniprot_id):
    # FIX 2: now takes target_uniprot_id and filters aligned_regions to only
    # include ranges where reference_database_accession == target_uniprot_id
    # This prevents residue ranges from OTHER proteins in the same PDB entry
    # from accidentally satisfying our domain overlap check
    if not pdb_ids:
        return {}
    gql = """
    query($ids: [String!]!) {
      entries(entry_ids: $ids) {
        rcsb_id
        refine { ls_d_res_high }
        rcsb_entry_info { nonpolymer_entity_count experimental_method }
        nonpolymer_entities { nonpolymer_comp { chem_comp { id } } }
        polymer_entities {
          rcsb_polymer_entity_align {
            reference_database_accession
            aligned_regions { ref_beg_seq_id length }
          }
        }
      }
    }
    """
    try:
        r = requests.post(RCSB_GRAPHQL_URL,
                          json={"query": gql, "variables": {"ids": pdb_ids}},
                          headers={"Content-Type": "application/json"}, timeout=30)
        r.raise_for_status()
        time.sleep(0.2)
        out = {}
        for entry in r.json().get("data", {}).get("entries", []) or []:
            pid    = entry["rcsb_id"]
            refine = (entry.get("refine") or [{}])[0]
            res    = refine.get("ls_d_res_high")
            method = (entry.get("rcsb_entry_info") or {}).get("experimental_method", "")
            n_lig  = (entry.get("rcsb_entry_info") or {}).get("nonpolymer_entity_count", 0)
            ligand_codes = set()
            for npe in (entry.get("nonpolymer_entities") or []):
                code = (npe.get("nonpolymer_comp") or {}).get("chem_comp", {}).get("id", "")
                if code:
                    ligand_codes.add(code.upper())

            # FIX 2: only collect residue ranges for the TARGET UniProt protein
            # skip ranges from other proteins that happen to be in the same entry
            uniprot_ranges = []
            for entity in (entry.get("polymer_entities") or []):
                for align in (entity.get("rcsb_polymer_entity_align") or []):
                    acc = align.get("reference_database_accession", "")
                    # only use ranges that map to our target protein
                    if acc != target_uniprot_id:
                        continue
                    for region in (align.get("aligned_regions") or []):
                        ref_start = region.get("ref_beg_seq_id")
                        length    = region.get("length", 0)
                        if ref_start and length:
                            uniprot_ranges.append((ref_start, ref_start + length - 1))

            out[pid] = {
                "resolution":     float(res) if res else None,
                "method":         method,
                "has_ligand":     (n_lig or 0) > 0,
                "ligand_codes":   ligand_codes,
                "uniprot_ranges": uniprot_ranges,
            }
        return out
    except Exception as e:
        log.debug("GraphQL error: %s", e)
        return {}


def _ranges_cover_domain(uniprot_ranges, kd_start, kd_end):
    if kd_start is None or kd_end is None or not uniprot_ranges:
        return False
    kd_len = kd_end - kd_start + 1
    for (rs, re) in uniprot_ranges:
        overlap = max(0, min(kd_end, re) - max(kd_start, rs) + 1)
        if kd_len > 0 and overlap / kd_len >= MIN_OVERLAP_FRACTION:
            return True
    return False


def query_structural_coverage(kinase_df):
    import math
    assert "domain_id" in kinase_df.columns, "domain_id column missing"
    assert kinase_df["domain_id"].is_unique,  "domain_id is not unique in input"

    klifs_map = build_klifs_name_map()
    rows = []

    for _, kin in tqdm(kinase_df.iterrows(), total=len(kinase_df),
                       desc="Querying KLIFS + RCSB"):

        uid       = kin["uniprot_id"]
        domain_id = kin["domain_id"]
        gene      = str(kin.get("gene_symbol", uid) or uid)
        kd_start  = kin.get("kinase_domain_start")
        kd_end    = kin.get("kinase_domain_end")
        if isinstance(kd_start, float) and math.isnan(kd_start): kd_start = None
        if isinstance(kd_end,   float) and math.isnan(kd_end):   kd_end   = None

        # Layer 1: from notebook 01
        uniprot_confirmed = bool(kin.get("uniprot_confirms_kd_structure", False))
        best_res    = kin.get("uniprot_best_resolution_A")
        best_pdb_id = kin.get("uniprot_best_pdb_id")
        if pd.isna(best_res):    best_res    = None
        if pd.isna(best_pdb_id): best_pdb_id = None

        # FIX 1: track usable structures — those passing BOTH resolution AND overlap
        # Layer 1 already counted usable structures (it only returns confirmed=True
        # when at least one entry passes both gates), but we need the COUNT
        # We'll count from RCSB in Layer 3 below
        num_usable = 1 if uniprot_confirmed else 0  # Layer 1 gives at most 1

        # Layer 2: KLIFS by gene symbol (metadata only, not gating)
        klifs_id         = klifs_map.get(gene.upper())
        klifs_confirmed  = False
        num_klifs        = 0
        klifs_has_lig    = klifs_has_apo = klifs_has_native = False
        if klifs_id is not None:
            num_klifs, klifs_has_lig, klifs_has_apo, klifs_has_native = \
                _klifs_structure_stats(klifs_id)
            klifs_confirmed = num_klifs > 0

        # Layer 3: RCSB — FIX 2: pass target_uniprot_id for range filtering
        pdb_ids = _rcsb_pdb_ids_for_uniprot(uid)
        num_pdb = len(pdb_ids)
        rcsb_confirmed = rcsb_has_lig = rcsb_has_apo = rcsb_has_native = False

        if pdb_ids:
            # FIX 2: pass uid so ranges are filtered to this protein only
            details = _rcsb_chain_details(pdb_ids[:50], target_uniprot_id=uid)
            rcsb_has_lig    = any(v["has_ligand"] for v in details.values())
            rcsb_has_apo    = any(not v["has_ligand"] for v in details.values())
            rcsb_has_native = any(bool(v["ligand_codes"] & NATIVE_LIGAND_CODES)
                                  for v in details.values())

            for pid, info in details.items():
                res    = info["resolution"]
                method = info.get("method", "").lower()
                cutoff = next((v for k, v in RESOLUTION_CUTOFFS.items()
                               if k in method), 3.0)
                if cutoff is None or res is None or res > cutoff:
                    continue
                # FIX 1: count every PDB entry that passes BOTH resolution AND overlap
                if _ranges_cover_domain(info["uniprot_ranges"], kd_start, kd_end):
                    rcsb_confirmed = True
                    num_usable    += 1   # count this as a usable structure
                    if best_res is None or res < best_res:
                        best_res    = res
                        best_pdb_id = pid

        # KLIFS alone does not override (BUB1B lesson)
        has_kd     = uniprot_confirmed or rcsb_confirmed
        has_ligand = klifs_has_lig    or rcsb_has_lig
        has_apo    = klifs_has_apo    or rcsb_has_apo
        has_native = klifs_has_native or rcsb_has_native

        rows.append({
            "domain_id":                        domain_id,
            "uniprot_id":                       uid,
            "gene_symbol":                      gene,
            "has_kinase_domain_structure":      has_kd,
            "uniprot_sifts_confirmed":          uniprot_confirmed,
            "klifs_confirmed":                  klifs_confirmed,
            "rcsb_residue_overlap_confirmed":   rcsb_confirmed,
            "num_pdb_structures":               num_pdb,       # raw total (broad)
            "num_klifs_structures":             num_klifs,     # KLIFS count (metadata)
            # FIX 1: count of PDB entries passing resolution + overlap gates
            "num_usable_domain_structures":     num_usable,
            "best_resolution_A":                best_res,
            "best_pdb_id":                      best_pdb_id,
            "ligand_bound_structure_available": has_ligand,
            "apo_structure_available":          has_apo,
            "ligand_includes_native":           has_native,
            "klifs_kinase_id":                  klifs_id,
            "pdb_ids":                          ",".join(pdb_ids),
        })

    cov = pd.DataFrame(rows)

    # FIX 1: classify using num_usable_domain_structures not raw counts
    def classify(row):
        n = row["num_usable_domain_structures"]
        if n == 0:  return "dark"
        if n < 5:   return "low_coverage"
        return "well_covered"

    cov["coverage_class"] = cov.apply(classify, axis=1)

    # merge back on domain_id
    drop_cols = {"sequence", "kinase_domain_seq", "domain_id"}
    keep_cols = [c for c in kinase_df.columns if c not in drop_cols]
    merged = kinase_df[["domain_id"] + keep_cols].merge(
        cov, on="domain_id", how="right"
    )

    assert len(merged) == len(kinase_df), \
        f"Row count changed in merge: {len(kinase_df)} -> {len(merged)}"

    for col in ["uniprot_id", "gene_symbol"]:
        if f"{col}_x" in merged.columns:
            merged[col] = merged[f"{col}_x"].fillna(merged.get(f"{col}_y", ""))
            merged.drop(columns=[c for c in [f"{col}_x", f"{col}_y"]
                                  if c in merged.columns], inplace=True)

    out = RESULTS_TBL / "human_kinome_structural_coverage.csv"
    merged.to_csv(out, index=False)
    log.info("Saved -> %s  (%d rows, %d unique proteins)",
             out, len(merged), merged["uniprot_id"].nunique())
    return merged
