"""
fetch_uniprot.py

Fixes applied:
  - Domain numbering is now sorted by residue start position before
    assigning domain_num, so domain 1 always = the N-terminal kinase domain.
    This makes KinHub domain_num assignment consistent with UniProt's order.
"""

import io
import math
import pandas as pd
from .utils import log, get_json, get_text, DATA_RAW
import requests
import time

UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
QUERY  = "(organism_id:9606) AND (reviewed:true) AND (go:0016301)"
FIELDS = ",".join([
    "accession", "gene_names", "protein_name",
    "sequence", "ft_domain", "xref_pdb",
])

KINHUB_URL = (
    "https://raw.githubusercontent.com/openkinome/kinodata/"
    "master/data/KinHubKinaseList.csv"
)
IDG_KINASE_URL = (
    "https://raw.githubusercontent.com/druggablegenome/IDGTargets/"
    "master/IDG_TargetList_CurrentVersion.json"
)

# 3.0 A cutoff for ALL methods including EM
RESOLUTION_CUTOFFS = {
    "x-ray":   3.0,
    "x ray":   3.0,
    "neutron": 3.0,
    "em":      3.0,
    "nmr":     None,
}
MIN_OVERLAP_FRACTION = 0.70


def fetch_uniprot_kinases(max_results=1200):
    log.info("Querying UniProt for reviewed human kinases ...")
    params     = {"query": QUERY, "format": "json", "size": 500, "fields": FIELDS}
    results    = []
    url        = UNIPROT_SEARCH_URL
    req_params = params

    while url and len(results) < max_results:
        try:
            r = requests.get(url, params=req_params,
                             headers={"Accept": "application/json"}, timeout=30)
            r.raise_for_status()
            time.sleep(0.3)
            data  = r.json()
            batch = data.get("results", [])
            results.extend(batch)
            log.info("  ... %d entries so far", len(results))
            if not batch:
                break
            link_header = r.headers.get("Link", "")
            next_url = None
            if link_header and 'rel="next"' in link_header:
                s = link_header.find("<")
                e = link_header.find(">")
                if s != -1 and e != -1:
                    candidate = link_header[s+1:e].strip()
                    if candidate.startswith("http"):
                        next_url = candidate
            url        = next_url
            req_params = None
        except Exception as ex:
            log.warning("Error fetching UniProt page: %s", ex)
            break

    log.info("UniProt fetch complete: %d protein entries", len(results))
    df = _parse_uniprot_results(results)
    log.info("UniProt domain rows: %d  (unique proteins: %d)",
             len(df), df['uniprot_id'].nunique())
    return df


def _parse_uniprot_results(results):
    rows = []
    for entry in results:
        acc   = entry.get("primaryAccession", "")
        genes = entry.get("genes", [])
        gene  = genes[0].get("geneName", {}).get("value", "") if genes else ""
        rec   = entry.get("proteinDescription", {}).get("recommendedName", {})
        pname = rec.get("fullName", {}).get("value", "") if rec else ""
        seq_obj  = entry.get("sequence", {})
        sequence = seq_obj.get("value", "")
        seq_len  = seq_obj.get("length", 0)

        # FIX 4: domains sorted by residue start so domain_num is stable
        kd_list   = _extract_all_kinase_domain_coords(entry.get("features", []))
        pdb_xrefs = _parse_pdb_xrefs(entry.get("uniProtKBCrossReferences", []))

        if not kd_list:
            kd_list = [(None, None, 1)]

        for (kd_start, kd_end, domain_num) in kd_list:
            confirmed, best_res, best_pdb_id = _check_kinase_domain_covered(
                pdb_xrefs, kd_start, kd_end
            )
            domain_id = acc if domain_num == 1 else f"{acc}_d{domain_num}"
            rows.append({
                "uniprot_id":                     acc,
                "domain_id":                      domain_id,
                "domain_num":                     domain_num,
                "gene_symbol":                    gene,
                "protein_name":                   pname,
                "sequence":                       sequence,
                "seq_length":                     seq_len,
                "kinase_domain_start":            kd_start,
                "kinase_domain_end":              kd_end,
                "uniprot_confirms_kd_structure":  confirmed,
                "uniprot_best_resolution_A":      best_res,
                "uniprot_best_pdb_id":            best_pdb_id,
                "uniprot_pdb_xref_count":         len(pdb_xrefs),
            })
    return pd.DataFrame(rows)


def _extract_all_kinase_domain_coords(features):
    # FIX 4: sort by residue start before assigning domain_num
    # so domain 1 always = the N-terminal (lower residue number) kinase domain
    # proteins with no start coordinate go to the end
    raw_domains = []
    for feat in features:
        if feat.get("type", "").lower() != "domain":
            continue
        if "kinase" not in feat.get("description", "").lower():
            continue
        loc   = feat.get("location", {})
        start = loc.get("start", {}).get("value")
        end   = loc.get("end",   {}).get("value")
        raw_domains.append((start, end))

    # sort by start position; None goes last
    raw_domains.sort(key=lambda x: x[0] if x[0] is not None else float("inf"))

    # assign domain_num starting from 1
    return [(start, end, i) for i, (start, end) in enumerate(raw_domains, start=1)]


def _parse_pdb_xrefs(xrefs):
    pdb_xrefs = []
    for xref in xrefs:
        if xref.get("database") != "PDB":
            continue
        pdb_id     = xref.get("id", "")
        chains_str = ""
        resolution = None
        method     = ""
        for prop in xref.get("properties", []):
            key = prop.get("key", "")
            val = prop.get("value", "")
            if key == "Chains":
                chains_str = val
            elif key == "Resolution":
                try:
                    resolution = float(val.replace("A", "").strip())
                except ValueError:
                    resolution = None
            elif key == "Method":
                method = val
        ranges = []
        for segment in chains_str.split(","):
            segment = segment.strip()
            if "=" not in segment:
                continue
            _, rng = segment.split("=", 1)
            parts  = rng.strip().split("-")
            if len(parts) == 2:
                try:
                    ranges.append((int(parts[0]), int(parts[1])))
                except ValueError:
                    pass
        pdb_xrefs.append({
            "pdb_id": pdb_id, "method": method,
            "resolution": resolution, "ranges": ranges,
        })
    return pdb_xrefs


def _check_kinase_domain_covered(pdb_xrefs, kd_start, kd_end):
    if not pdb_xrefs:
        return False, None, None
    best_res    = None
    best_pdb_id = None
    for xref in pdb_xrefs:
        method = xref.get("method", "").lower()
        res    = xref.get("resolution")
        if "nmr" in method:
            continue
        cutoff = next((v for k, v in RESOLUTION_CUTOFFS.items() if k in method), 3.0)
        if cutoff is None or res is None or res > cutoff:
            continue
        if kd_start is None or kd_end is None:
            if best_res is None or res < best_res:
                best_res    = res
                best_pdb_id = xref["pdb_id"]
            continue
        kd_len = kd_end - kd_start + 1
        for (rs, re) in xref["ranges"]:
            overlap = max(0, min(kd_end, re) - max(kd_start, rs) + 1)
            if kd_len > 0 and overlap / kd_len >= MIN_OVERLAP_FRACTION:
                if best_res is None or res < best_res:
                    best_res    = res
                    best_pdb_id = xref["pdb_id"]
                break
    return best_pdb_id is not None, best_res, best_pdb_id


def extract_kinase_domain_sequences(df):
    seqs = []
    for _, row in df.iterrows():
        seq = row.get("sequence", "")
        s   = row.get("kinase_domain_start")
        e   = row.get("kinase_domain_end")
        s_ok = s is not None and not (isinstance(s, float) and math.isnan(s))
        e_ok = e is not None and not (isinstance(e, float) and math.isnan(e))
        seqs.append(seq[int(s)-1 : int(e)] if (seq and s_ok and e_ok) else seq)
    df = df.copy()
    df["kinase_domain_seq"] = seqs
    return df


def fetch_kinhub_list():
    log.info("Downloading KinHub kinase reference list ...")
    text = get_text(KINHUB_URL)
    if text is None:
        log.warning("Could not fetch KinHub list.")
        return pd.DataFrame()
    (DATA_RAW / "kinhub_kinase_list.csv").write_text(text, encoding="utf-8")
    df = pd.read_csv(io.StringIO(text))
    n_unique = df['UniprotID'].nunique() if 'UniprotID' in df.columns else 0
    log.info("KinHub: %d rows, %d unique UniProt IDs", len(df), n_unique)
    return df


def fetch_idg_kinase_list():
    log.info("Downloading IDG dark kinase list ...")
    data = get_json(IDG_KINASE_URL)
    if data is None:
        log.warning("Could not fetch IDG list.")
        return pd.DataFrame(columns=["gene_symbol", "idg_dark_kinase"])
    df = pd.DataFrame(data)
    if "IDGFamily" in df.columns:
        df = df[df["IDGFamily"].str.lower() == "kinase"].copy()
    if "Gene" in df.columns:
        df = df.rename(columns={"Gene": "gene_symbol"})
    df["idg_dark_kinase"] = True
    log.info("IDG dark kinases loaded: %d", len(df))
    df[["gene_symbol", "idg_dark_kinase"]].to_csv(
        DATA_RAW / "idg_dark_kinase_list.csv", index=False
    )
    return df[["gene_symbol", "idg_dark_kinase"]]
