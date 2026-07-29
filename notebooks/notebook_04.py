"""
notebook_04.py — Generate summary figures

All statistics clearly report both domain rows and unique proteins.
Coverage classification now based on num_usable_domain_structures.

Run: python notebooks/notebook_04.py
"""

import sys, os
sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from src.utils import RESULTS_TBL, RESULTS_FIG

sns.set_theme(style='whitegrid', font_scale=1.15)
COLORS = {
    'well_covered': '#2ecc71',
    'low_coverage': '#f39c12',
    'dark':         '#e74c3c',
}
FIGSIZE = (9, 5)

print("\n" + "="*60)
print("Loading inputs...")
print("="*60)

cov = pd.read_csv(RESULTS_TBL / 'human_kinome_structural_coverage.csv')
hom = pd.read_csv(RESULTS_TBL / 'dark_kinases_nearest_homologs.csv')

n_domains  = len(cov)
n_proteins = cov['uniprot_id'].nunique()
print(f"Coverage: {n_domains} domain rows, {n_proteins} unique proteins")
print(f"Homolog:  {len(hom)} dark domain rows, {hom['uniprot_id'].nunique()} unique proteins")

# verify coverage_class is based on num_usable_domain_structures
if 'num_usable_domain_structures' in cov.columns:
    print("num_usable_domain_structures column present: OK")
else:
    print("WARNING: num_usable_domain_structures column missing — re-run notebook_02.py")


# ── Figure 1 ──────────────────────────────────────────────────────────────────
print("\nGenerating Figure 1...")

counts = cov['coverage_class'].value_counts().reindex(
    ['well_covered', 'low_coverage', 'dark'], fill_value=0
)
colors = [COLORS[k] for k in counts.index]

fig, axes = plt.subplots(1, 2, figsize=(11, 5))
axes[0].pie(
    counts,
    labels=['Well covered\n(>=5 usable structures)',
            'Low coverage\n(1-4 usable structures)',
            'Dark\n(no confirmed structure)'],
    colors=colors, autopct='%1.1f%%', startangle=90, pctdistance=0.78,
)
axes[0].set_title('Human Kinome — Kinase Domain Structural Coverage',
                   fontweight='bold', pad=15)

bars = axes[1].bar(['Well covered', 'Low coverage', 'Dark'],
                    counts.values, color=colors, edgecolor='white')
axes[1].set_ylabel('Number of kinase domains')
axes[1].set_title('Kinase Domains by Coverage Class', fontweight='bold')
for bar, val in zip(bars, counts.values):
    axes[1].text(bar.get_x() + bar.get_width()/2, bar.get_height() + 1,
                 str(val), ha='center', fontweight='bold', fontsize=12)

plt.tight_layout()
plt.savefig(RESULTS_FIG / 'fig1_coverage_overview.png', dpi=300, bbox_inches='tight')
plt.close()
print("  Saved fig1")


# ── Figure 2 ──────────────────────────────────────────────────────────────────
print("Generating Figure 2...")

# use num_usable_domain_structures not num_pdb_structures
plot_col = 'num_usable_domain_structures' if 'num_usable_domain_structures' in cov.columns \
    else 'num_pdb_structures'

fig, ax = plt.subplots(figsize=FIGSIZE)
ax.hist(cov[plot_col].clip(upper=50), bins=40,
        color='steelblue', edgecolor='white', alpha=0.85)
ax.set_xlabel('Number of usable kinase-domain structures (capped at 50 for display)')
ax.set_ylabel('Number of kinase domains')
ax.set_title('Usable Structure Count per Human Kinase Domain', fontweight='bold')
ax.axvline(1, color=COLORS['low_coverage'], linestyle='--', linewidth=1.5,
           label='1 structure (low coverage threshold)')
ax.axvline(5, color=COLORS['well_covered'], linestyle='--', linewidth=1.5,
           label='5 structures (well covered threshold)')
ax.legend()
plt.tight_layout()
plt.savefig(RESULTS_FIG / 'fig2_structures_per_kinase.png', dpi=300, bbox_inches='tight')
plt.close()
print("  Saved fig2")


# ── Figure 3 ──────────────────────────────────────────────────────────────────
print("Generating Figure 3...")

if 'kinase_group' in cov.columns:
    dark_by_group = (
        cov[cov['coverage_class'] == 'dark']
        .groupby('kinase_group').size()
        .sort_values(ascending=False)
    )
    fig, ax = plt.subplots(figsize=(10, 5))
    dark_by_group.plot(kind='bar', ax=ax, color=COLORS['dark'], edgecolor='white')
    ax.set_xlabel('Kinase group')
    ax.set_ylabel('Number of dark kinase domains')
    ax.set_title('Dark Kinase Domains by Kinase Group', fontweight='bold')
    ax.tick_params(axis='x', rotation=45)
    for i, val in enumerate(dark_by_group.values):
        ax.text(i, val + 0.3, str(val), ha='center', fontsize=10, fontweight='bold')
    plt.tight_layout()
    plt.savefig(RESULTS_FIG / 'fig3_dark_by_group.png', dpi=300, bbox_inches='tight')
    plt.close()
    print("  Saved fig3")
else:
    print("  WARNING: kinase_group column not found")


# ── Figure 4 ──────────────────────────────────────────────────────────────────
print("Generating Figure 4...")

fig, ax = plt.subplots(figsize=FIGSIZE)
ax.hist(hom['pct_identity'].dropna(), bins=30,
        color='slateblue', edgecolor='white', alpha=0.85)
ax.set_xlabel('% identity to nearest solved homolog (kinase domain)')
ax.set_ylabel('Number of dark kinase domains')
ax.set_title('Sequence Identity: Dark Kinases -> Nearest Solved Homolog', fontweight='bold')
ax.axvline(30, color='orange', linestyle='--', linewidth=1.5,
           label='30% -- homology modeling threshold')
ax.axvline(50, color='green', linestyle='--', linewidth=1.5,
           label='50% -- high confidence model')
ax.legend()
plt.tight_layout()
plt.savefig(RESULTS_FIG / 'fig4_homolog_identity.png', dpi=300, bbox_inches='tight')
plt.close()
print("  Saved fig4")


# ── Figure 5 ──────────────────────────────────────────────────────────────────
print("Generating Figure 5 (headline figure)...")

both_dark   = cov[(cov['idg_dark_kinase'] == True)  & (cov['coverage_class'] == 'dark')]
struct_only = cov[(cov['idg_dark_kinase'] == False) & (cov['coverage_class'] == 'dark')]
idg_only    = cov[(cov['idg_dark_kinase'] == True)  & (cov['coverage_class'] != 'dark')]
neither     = cov[(cov['idg_dark_kinase'] == False) & (cov['coverage_class'] != 'dark')]

fig, ax = plt.subplots(figsize=(9, 7))
ax.set_xlim(0, 2)
ax.set_ylim(0, 2)
ax.set_facecolor('#f8f9fa')
ax.set_xticks([0.5, 1.5])
ax.set_xticklabels(['Has kinase-domain\ncrystal structure',
                     'No kinase-domain\ncrystal structure'], fontsize=12)
ax.set_yticks([0.5, 1.5])
ax.set_yticklabels(['Not IDG dark\n(some research exists)',
                     'IDG dark\n(medically relevant,\nunderstudied)'], fontsize=12)
ax.set_title('Kinase Domain Priority Matrix\nIDG medical relevance  x  Structural coverage',
             fontsize=13, fontweight='bold')

quadrants = [
    (1, 1, len(both_dark),   '#e74c3c', 'HIGHEST PRIORITY',  'No structure + IDG dark'),
    (0, 1, len(idg_only),    '#f39c12', 'IDG list outdated', 'Structure now exists'),
    (1, 0, len(struct_only), '#3498db', 'Structural gap',    'Biology known, no crystal'),
    (0, 0, len(neither),     '#2ecc71', 'Well covered',      'Move on'),
]
for (x, y, count, color, headline, sublabel) in quadrants:
    ax.add_patch(plt.Rectangle((x, y), 1, 1, color=color, alpha=0.18, linewidth=0))
    ax.text(x+0.5, y+0.72, headline,   ha='center', fontsize=11, fontweight='bold', color=color)
    ax.text(x+0.5, y+0.50, str(count), ha='center', fontsize=28, fontweight='bold', color=color)
    ax.text(x+0.5, y+0.28, sublabel,   ha='center', fontsize=9,  color='gray')

ax.axhline(1, color='white', linewidth=3)
ax.axvline(1, color='white', linewidth=3)
plt.tight_layout()
plt.savefig(RESULTS_FIG / 'fig5_priority_matrix.png', dpi=300, bbox_inches='tight')
plt.close()
print("  Saved fig5")


# ── Final summary ─────────────────────────────────────────────────────────────
print("\n" + "="*60)
print("FINAL SUMMARY")
print("="*60)

dark = (cov['coverage_class'] == 'dark').sum()
low  = (cov['coverage_class'] == 'low_coverage').sum()
well = (cov['coverage_class'] == 'well_covered').sum()

print(f"\nTotal kinase domain rows:          {n_domains}")
print(f"Unique proteins:                   {n_proteins}")
print(f"Well covered (>=5 usable):         {well}  ({100*well/n_domains:.1f}%)")
print(f"Low coverage (1-4 usable):         {low}  ({100*low/n_domains:.1f}%)")
print(f"Dark (0 usable):                   {dark}  ({100*dark/n_domains:.1f}%)")
print(f"\nIDG dark + dark (domain rows):     {len(both_dark)}  <- KEY FINDING")
print(f"IDG dark + dark (unique proteins): {both_dark['uniprot_id'].nunique()}")
print(f"IDG dark + has structure (rows):   {len(idg_only)}")

if not hom.empty:
    med      = hom['pct_identity'].median()
    feasible = hom['homology_modeling_feasible'].sum()
    urgent   = ((hom['idg_dark_kinase'] == True) & (hom['pct_identity'] < 30)).sum()
    print(f"\nMedian dark kinase homolog %id:    {med:.1f}%")
    print(f"Homology model feasible (>=30%):   {feasible} / {len(hom)}")
    print(f"IDG dark + no template (<30%):     {urgent}  <- most urgent")

print(f"\nFigures saved to: {RESULTS_FIG}")
print("\nDONE. All 4 notebooks complete.")
