"""
notebook_01.py — Build human kinase list

Fixes applied:
  - Domain numbering sorted by residue start (fix 4)
  - KinHub merged on (uniprot_id, domain_num) with validate="one_to_one"
  - IDG merged with validate="many_to_one" + assert domain_id.is_unique
  - Unmatched IDG kinases printed clearly
  - IDG count reported at protein level (nunique) not domain row level

Run: python notebooks/notebook_01.py
Output: data/processed/human_kinase_master.csv
"""

import sys, os
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

import pandas as pd
from src.fetch_uniprot import (
    fetch_uniprot_kinases,
    fetch_kinhub_list,
    fetch_idg_kinase_list,
    extract_kinase_domain_sequences,
)
from src.utils import DATA_PROC


print("\n" + "="*60)
print("STEP 1: UniProt (~5 min)...")
print("="*60)

uniprot_df = fetch_uniprot_kinases(max_results=1200)

print(f"\nUniProt domain rows:           {len(uniprot_df)}")
print(f"Unique UniProt proteins:        {uniprot_df['uniprot_id'].nunique()}")
print(f"Proteins with domain_num == 2:  {(uniprot_df['domain_num'] == 2).sum()}")
print(f"With domain coordinates:        {uniprot_df['kinase_domain_start'].notna().sum()}")
print(f"SIFTS Layer 1 confirmed:        {uniprot_df['uniprot_confirms_kd_structure'].sum()}")
assert uniprot_df['domain_id'].is_unique, "domain_id not unique in UniProt output"
print("domain_id uniqueness: PASSED")


print("\n" + "="*60)
print("STEP 2: KinHub...")
print("="*60)

kinhub_df = fetch_kinhub_list()
print(f"\nKinHub rows:                    {len(kinhub_df)}")
print(f"KinHub unique UniProt IDs:      {kinhub_df['UniprotID'].nunique() if 'UniprotID' in kinhub_df.columns else 'N/A'}")


print("\n" + "="*60)
print("STEP 3: IDG...")
print("="*60)

idg_df = fetch_idg_kinase_list()
print(f"\nIDG dark kinases loaded:        {len(idg_df)}")


print("\n" + "="*60)
print("STEP 4: Merging KinHub + UniProt on (uniprot_id, domain_num)...")
print("="*60)

kinhub_rename = {
    'xName':           'manning_name',
    'Manning\xa0Name': 'manning_name2',
    'HGNC\xa0Name':    'kinhub_gene_symbol',
    'Kinase Name':     'kinase_name',
    'Group':           'kinase_group',
    'Family':          'kinase_family',
    'SubFamily':       'kinase_subfamily',
    'UniprotID':       'uniprot_id',
}
kinhub_clean = kinhub_df.rename(
    columns={k: v for k, v in kinhub_rename.items() if k in kinhub_df.columns}
).copy()

# assign domain_num within each uniprot_id in KinHub
# KinHub already has separate rows for tandem-domain proteins
# domain_num=1 = first row per accession, domain_num=2 = second row
kinhub_clean["domain_num"] = (
    kinhub_clean
    .groupby("uniprot_id", sort=False)
    .cumcount()
    .add(1)
)

print(f"\nKinHub rows before merge:       {len(kinhub_clean)}")
print(f"KinHub rows with domain_num=2:  {(kinhub_clean['domain_num'] == 2).sum()}")

# merge on both uniprot_id AND domain_num — one-to-one guaranteed
# validate="one_to_one" raises immediately if any duplication occurs
merged = kinhub_clean.merge(
    uniprot_df,
    on=["uniprot_id", "domain_num"],
    how="left",
    validate="one_to_one",
)

assert len(merged) == len(kinhub_clean), \
    f"Row count changed: {len(kinhub_clean)} -> {len(merged)}"
print(f"\nAfter merge:                    {len(merged)} rows")
print(f"Unique proteins:                {merged['uniprot_id'].nunique()}")
print(f"Rows with domain_id populated:  {merged['domain_id'].notna().sum()}")

# generate fallback domain_id for KinHub rows that had no UniProt match
missing_mask = merged['domain_id'].isna()
if missing_mask.sum() > 0:
    print(f"WARNING: {missing_mask.sum()} KinHub rows had no UniProt match")
    merged.loc[missing_mask, 'domain_id'] = (
        merged.loc[missing_mask, 'uniprot_id'] + '_dn' +
        merged.loc[missing_mask, 'domain_num'].astype(str)
    )

assert merged['domain_id'].is_unique, "domain_id not unique after merge"
print("domain_id uniqueness: PASSED")

# consolidate gene_symbol
if 'gene_symbol' not in merged.columns:
    merged['gene_symbol'] = merged['kinhub_gene_symbol']
else:
    merged['gene_symbol'] = merged['gene_symbol'].fillna(merged['kinhub_gene_symbol'])


print("\n" + "="*60)
print("STEP 5: Merging IDG flag...")
print("="*60)

# FIX 3: uppercase normalization + validate="many_to_one" + assert uniqueness
merged['_gs_upper'] = merged['gene_symbol'].astype(str).str.strip().str.upper()
idg_norm = idg_df.copy()
idg_norm['_gs_upper'] = idg_df['gene_symbol'].astype(str).str.strip().str.upper()
idg_norm = idg_norm[['_gs_upper', 'idg_dark_kinase']].drop_duplicates('_gs_upper')

merged = merged.merge(
    idg_norm,
    on='_gs_upper',
    how='left',
    validate='many_to_one',   # multiple domain rows may match one IDG gene symbol
)
assert merged['domain_id'].is_unique, "domain_id not unique after IDG merge"
merged['idg_dark_kinase'] = merged['idg_dark_kinase'].fillna(False)
merged.drop(columns=['_gs_upper'], inplace=True)

# report at PROTEIN level not domain row level
n_idg_proteins = merged[merged['idg_dark_kinase']]['uniprot_id'].nunique()
n_idg_rows     = int(merged['idg_dark_kinase'].sum())
print(f"\nIDG dark kinase domain rows:   {n_idg_rows}")
print(f"IDG dark unique proteins:      {n_idg_proteins}")

# report unmatched IDG kinases
matched_upper = set(merged[merged['idg_dark_kinase']]['gene_symbol']
                    .astype(str).str.strip().str.upper())
idg_all_upper = set(idg_df['gene_symbol'].astype(str).str.strip().str.upper())
unmatched = sorted(idg_all_upper - matched_upper)
print(f"\nIDG kinases NOT matched ({len(unmatched)}):")
print(unmatched)
print("(Historical gene symbols or kinases absent from KinHub/UniProt query)")


print("\n" + "="*60)
print("STEP 6: Extracting kinase-domain sequences...")
print("="*60)

merged = extract_kinase_domain_sequences(merged)
has_kd = merged['kinase_domain_seq'].notna() & (merged['kinase_domain_seq'] != '')
print(f"Domains with sequence:          {has_kd.sum()} / {len(merged)}")


print("\n" + "="*60)
print("STEP 7: Spot-check")
print("="*60)

spot_ids = ['P00533', 'O60566', 'O43683']
spot = merged[merged['uniprot_id'].isin(spot_ids)][[
    'uniprot_id', 'gene_symbol', 'domain_id', 'domain_num',
    'kinase_domain_start', 'kinase_domain_end',
    'uniprot_confirms_kd_structure',
    'uniprot_best_resolution_A', 'uniprot_best_pdb_id',
    'idg_dark_kinase',
]]
print(spot.to_string(index=False))
print()
print("Expected:")
print("  EGFR  (P00533): confirmed=True")
print("  BUB1B (O60566): confirmed=False  <- dark")
print("  BUB1  (O43683): confirmed=True, ~2.0 A")


print("\n" + "="*60)
print("STEP 8: Saving...")
print("="*60)

out = DATA_PROC / 'human_kinase_master.csv'
merged.to_csv(out, index=False)
print(f"\nSaved -> {out}")
print(f"Rows:                           {len(merged)}")
print(f"Unique proteins:                {merged['uniprot_id'].nunique()}")
print(f"Unique domain entries:          {merged['domain_id'].nunique()}")
print("\nDONE. Notebook 01 complete.")
