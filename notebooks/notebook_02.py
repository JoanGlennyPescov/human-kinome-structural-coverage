"""
notebook_02.py — Query KLIFS and RCSB

Fixes applied:
  - Uses num_usable_domain_structures for classification
  - RCSB ranges filtered to target UniProt protein only
  - domain_id used as merge key throughout

Run: python notebooks/notebook_02.py
"""

import sys, os
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

import pandas as pd
from src.fetch_structures import query_structural_coverage
from src.utils import DATA_PROC, RESULTS_TBL


print("\n" + "="*60)
print("STEP 1: Loading master table...")
print("="*60)

master_path = DATA_PROC / 'human_kinase_master.csv'
if not master_path.exists():
    print("ERROR: Run notebook_01.py first.")
    sys.exit(1)

kinase_df = pd.read_csv(master_path)
print(f"Rows:                      {len(kinase_df)}")
print(f"Unique proteins:           {kinase_df['uniprot_id'].nunique()}")
print(f"IDG dark rows:             {kinase_df['idg_dark_kinase'].sum()}")
print(f"IDG dark unique proteins:  {kinase_df[kinase_df['idg_dark_kinase']]['uniprot_id'].nunique()}")
print(f"Layer 1 confirmed:         {kinase_df['uniprot_confirms_kd_structure'].sum()}")

assert 'domain_id' in kinase_df.columns, "domain_id missing — re-run notebook_01.py"
assert kinase_df['domain_id'].is_unique, "domain_id not unique — re-run notebook_01.py"
print("domain_id uniqueness: PASSED")


print("\n" + "="*60)
print("STEP 2: Test on 5 known kinases...")
print("="*60)

test_ids = ['P00533', 'O60566', 'O43683', 'P06213', 'P15056']
test_df  = kinase_df[kinase_df['uniprot_id'].isin(test_ids)].copy()
test_cov = query_structural_coverage(test_df)

print("\n=== TEST RESULTS ===")
cols = ['gene_symbol', 'has_kinase_domain_structure',
        'uniprot_sifts_confirmed', 'klifs_confirmed', 'rcsb_residue_overlap_confirmed',
        'num_usable_domain_structures', 'best_resolution_A', 'best_pdb_id', 'coverage_class']
print(test_cov[cols].to_string(index=False))
print()
print("Expected: EGFR=well_covered, BUB1B=dark, BUB1=covered, INSR=covered, BRAF=covered")

answer = input("\nDoes the test look correct? Type YES to run full kinome, NO to stop: ")
if answer.strip().upper() != "YES":
    print("Stopped.")
    sys.exit(0)


print("\n" + "="*60)
print("STEP 3: Running full kinome (~45-60 min)...")
print("="*60)

coverage_df = query_structural_coverage(kinase_df)

assert len(coverage_df) == len(kinase_df), \
    f"Row count changed: {len(kinase_df)} -> {len(coverage_df)}"
print(f"\nRow count check PASSED: {len(coverage_df)}")
print(f"Unique proteins:         {coverage_df['uniprot_id'].nunique()}")


print("\n" + "="*60)
print("STEP 4: Results")
print("="*60)

print("\n=== Coverage class breakdown (domain rows) ===")
print(coverage_df['coverage_class'].value_counts())

print("\n=== Unique proteins per coverage class ===")
print(coverage_df.groupby('coverage_class')['uniprot_id'].nunique())

print("\n=== num_usable_domain_structures distribution ===")
print(coverage_df['num_usable_domain_structures'].describe())

conf = coverage_df[coverage_df['has_kinase_domain_structure'] == True]
print(f"\n=== Layers ===")
print(f"  SIFTS only:        {(conf['uniprot_sifts_confirmed'] & ~conf['rcsb_residue_overlap_confirmed']).sum()}")
print(f"  RCSB only:         {(~conf['uniprot_sifts_confirmed'] & conf['rcsb_residue_overlap_confirmed']).sum()}")
print(f"  Both SIFTS+RCSB:   {(conf['uniprot_sifts_confirmed'] & conf['rcsb_residue_overlap_confirmed']).sum()}")
print(f"  KLIFS (metadata):  {conf['klifs_confirmed'].sum()}")

priority = coverage_df[
    (coverage_df['idg_dark_kinase'] == True) &
    (coverage_df['coverage_class'] == 'dark')
]
print(f"\n=== KEY FINDING ===")
print(f"IDG dark + dark domain rows:      {len(priority)}")
print(f"IDG dark + dark unique proteins:  {priority['uniprot_id'].nunique()}")

print(f"\nSaved -> {RESULTS_TBL / 'human_kinome_structural_coverage.csv'}")
print("\nDONE. Notebook 02 complete.")
