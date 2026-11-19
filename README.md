# human-kinome-structural-coverage

Reproducible Python pipeline for assessing kinase-domain structural coverage across the
human kinome, integrating UniProt/SIFTS, KLIFS and RCSB PDB with IDG medical relevance
scoring.

## The question

Structure-based drug discovery assumes you have a usable structure. For much of the human
kinome you do not, and "has a PDB entry" is a poor proxy for "has a structure you can dock
into" — the entry may cover a different domain, or resolve the kinase domain only partially.

This pipeline measures coverage at the level of the individual kinase domain rather than the
protein, and separates kinases that are genuinely modelable from those that are not.

## What it finds

Of **499 kinase domains** assessed against a 70% domain-coverage and 3.0 Å resolution
threshold:

| Class | Domains | Meaning |
|---|---|---|
| Well covered | 160 | Usable experimental structure of the kinase domain |
| Low coverage | 149 | Structure exists but fails the coverage or resolution gate |
| Structurally dark | 190 | No usable kinase-domain structure |

Of the 190 dark domains, **26 have no solved homolog above 30% sequence identity**, which
places them beyond conventional comparative modeling.

## Method

A domain counts as covered when a PDB entry passes both gates:

- **Resolution** ≤ 3.0 Å for X-ray, neutron and EM. NMR entries are not resolution-gated.
- **Domain overlap** ≥ 70% of the UniProt-annotated kinase domain, computed from SIFTS
  residue ranges filtered to the target accession only, so ranges contributed by other
  chains in the same assembly are excluded.

Dark domains are then aligned against all solved kinase domains (local Smith-Waterman,
BLOSUM62, gap open -11, extend -1) to find the nearest solved homolog and its percent
identity.

## Pipeline

Run in order. Each step writes its output for the next one.

| Step | Script | Produces |
|---|---|---|
| 1 | `notebooks/notebook_01.py` | `data/processed/human_kinase_master.csv` — reviewed human kinases from UniProt (GO:0016301), with KinHub families and IDG target development levels, one row per kinase domain |
| 2 | `notebooks/notebook_02.py` | `results/tables/human_kinome_structural_coverage.csv` — KLIFS and RCSB structure counts, gate results, coverage class |
| 3 | `notebooks/notebook_03.py` | nearest solved homolog and percent identity for every dark domain |
| 4 | `notebooks/notebook_04.py` | summary figures in `results/figures/` |

Step 1 takes roughly five minutes, mostly waiting on UniProt. Step 3 is the slow one, since
it aligns every dark domain against every solved domain.

## Running it

```bash
git clone https://github.com/JoanGlennyPescov/human-kinome-structural-coverage
cd human-kinome-structural-coverage
pip install -r requirements.txt

python notebooks/notebook_01.py
python notebooks/notebook_02.py
python notebooks/notebook_03.py
python notebooks/notebook_04.py
```

Python 3.9 or newer. The `data/` and `results/` directories are created on first run.

Steps 1 and 2 query public APIs live, so results depend on the state of UniProt, KLIFS and
RCSB on the day you run them. Counts will drift as new structures are deposited.

## Layout

```
src/
  fetch_uniprot.py      reviewed human kinases, domain boundaries, KinHub and IDG merges
  fetch_structures.py   KLIFS and RCSB queries, resolution and overlap gates
  align_sequences.py    nearest-homolog search for dark domains
  utils.py              paths, logging, HTTP with retry and backoff
notebooks/              the four pipeline steps, run as scripts
```

## Data sources

- [UniProt](https://www.uniprot.org/) — reviewed human proteins with kinase activity, domain annotations
- [SIFTS](https://www.ebi.ac.uk/pdbe/docs/sifts/) via RCSB — residue-level mapping between UniProt and PDB
- [RCSB PDB](https://www.rcsb.org/) — structures, resolution, experimental method
- [KLIFS](https://klifs.net/) — curated kinase structures and ligand annotations
- [KinHub](https://github.com/openkinome/kinodata) — kinase family classification
- [IDG](https://github.com/druggablegenome/IDGTargets) — target development levels

## Citation

Glenny-Pescov, J., Hu, J., Schurer, S.C. (2026). Structural Coverage and Modeling
Tractability Across the Human Kinome: A BUB1B Case Study. *24th Australasian Data Science
and Machine Learning Conference (AusDM)*. In press, Springer Communications in Computer and
Information Science.

## License

MIT. See [LICENSE](LICENSE).
