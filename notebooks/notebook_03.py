"""
notebook_03.py — Sequence similarity

validate="one_to_one" enforces no duplication at every merge.

Run: python notebooks/notebook_03.py
"""

import sys, os
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

import pandas as pd
from src.align_sequences import find_nearest_homologs
from src.utils import DATA_PROC, RESULTS_TBL


print("\n" + "="*60)
print("STEP 1: Loading inputs...")
print("="*60)

master_path   = DATA_PROC / 'human_kinase_master.csv'
coverage_path = RESULTS_TBL / 'human_kinome_structural_coverage.csv'

if not master_path.exists():
    print("ERROR: Run notebook_01.py first.")
    sys.exit(1)
if not coverage_path.exists():
    print("ERROR: Run notebook_02.py first.")
    sys.exit(1)

kinase_df   = pd.read_csv(master_path)
coverage_df = pd.read_csv(coverage_path)

assert 'domain_id' in kinase_df.columns,   "domain_id missing from master"
assert 'domain_id' in coverage_df.columns, "domain_id missing from coverage"
assert kinase_df['domain_id'].is_unique,   "domain_id not unique in master"
assert coverage_df['domain_id'].is_unique, "domain_id not unique in coverage"

assert len(kinase_df) == len(coverage_df), \
    f"Row count mismatch: master={len(kinase_df)}, coverage={len(coverage_df)}. " \
    "Re-run notebook_01 and notebook_02 from scratch."

kinase_df['kinase_domain_seq'] = kinase_df['kinase_domain_seq'].fillna(
    kinase_df['sequence']
)

n_dark   = (coverage_df['coverage_class'] == 'dark').sum()
n_solved = coverage_df['has_kinase_domain_structure'].sum()
n_idg    = ((coverage_df['idg_dark_kinase'] == True) &
            (coverage_df['coverage_class'] == 'dark')).sum()

print(f"Total domain rows:             {len(coverage_df)}")
print(f"Unique proteins:               {coverage_df['uniprot_id'].nunique()}")
print(f"Dark domain rows:              {n_dark}")
print(f"Dark unique proteins:          {coverage_df[coverage_df['coverage_class']=='dark']['uniprot_id'].nunique()}")
print(f"  IDG-flagged dark rows:       {n_idg}")
print(f"Solved domain rows (pool):     {n_solved}")
print(f"Total pairwise alignments:     {n_dark * n_solved:,}")


print("\n" + "="*60)
print("STEP 2: Running alignments...")
print("="*60)

homolog_df = find_nearest_homologs(kinase_df, coverage_df)

print(f"\nAlignment rows:                {len(homolog_df)}")
print(f"Unique proteins aligned:       {homolog_df['uniprot_id'].nunique()}")

if len(homolog_df) != n_dark:
    print(f"WARNING: Expected {n_dark} but got {len(homolog_df)}")
else:
    print(f"Row count check PASSED: {len(homolog_df)} == {n_dark}")


print("\n" + "="*60)
print("STEP 3: Results")
print("="*60)

cols = ['gene_symbol', 'domain_num', 'idg_dark_kinase',
        'nearest_homolog_gene', 'pct_identity', 'homology_modeling_feasible']

print("\n=== Top 10 — closest to a solved structure ===")
print(homolog_df[cols].head(10).to_string(index=False))

print("\n=== Bottom 10 — most structurally isolated ===")
print(homolog_df[cols].tail(10).to_string(index=False))

feasible     = homolog_df['homology_modeling_feasible'].sum()
not_feasible = len(homolog_df) - feasible
print(f"\nHomology model feasible (>=30%):  {feasible} / {len(homolog_df)}")
print(f"No reliable template (<30%):      {not_feasible} / {len(homolog_df)}")

urgent = homolog_df[
    (homolog_df['idg_dark_kinase'] == True) &
    (homolog_df['pct_identity'] < 30)
]
print(f"\n=== {len(urgent)} IDG-dark domains with <30% identity ===")
print(urgent[cols].to_string(index=False))

print(f"\nSaved -> {RESULTS_TBL / 'dark_kinases_nearest_homologs.csv'}")
print("\nDONE. Notebook 03 complete.")
