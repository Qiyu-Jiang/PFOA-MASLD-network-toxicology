# PFOA–MASLD network toxicology: docking, explicit-solvent MD and human exposure anchoring

Code and processed data accompanying the manuscript:

> **Serum PFOA, Liver Enzymes, and Network Toxicology: Exposure-Anchored Inflammatory and Metabolic Targets in MASLD**

This repository supports the P1 manuscript. It covers (i) network toxicology (PFOA targets from CTD, SwissTargetPrediction,
TargetNet, PharmMapper and SEA; disease genes from GSE89632 and CTD/DisGeNET/GeneCards), (ii) a STRING v12 PPI network
and six-algorithm cytoHubba consensus, (iii) functional enrichment, (iv) molecular docking of PFOA against eight network
targets, (v) 100-ns all-atom **explicit-solvent** MD (GROMACS 2024.2, AMBER14SB, TIP3P, 0.15 M NaCl; PFOA with
GAFF2/AM1-BCC) and MM-GBSA for the PPARα, PPARγ and AKT1 complexes, (vi) expression checks in GSE48452 and GSE126848,
(vii) single-cell expression in GSE344087, and (viii) a survey-weighted NHANES 2015–2018 exposure anchor
(serum PFOA vs ALT/AST/GGT and the fatty-liver index).

## Repository layout

```
code/                     analysis scripts in execution order (R + Python)
code/09_md_gromacs/       current MD/MM-GBSA pipeline (GROMACS, explicit solvent)
code/09_md_gromacs/mdp/   em.mdp, nvt.mdp, npt.mdp, md.mdp
data/                     processed result tables
data/md_gromacs/          per-frame MD series, per-snapshot MM-GBSA, contacts, per-residue decomposition
docs/                     method notes
```

## MD / MM-GBSA (current)

The MD pipeline in `code/09_md_gromacs/` reproduces the analysis of the simulations reported in the manuscript,
starting from the production `md.tpr`/`md.xtc` files (system build, equilibration and production are described by
the `mdp` files and Methods; topologies and starting structures are available from the authors on request):

- GROMACS 2024.2; AMBER14SB receptor; TIP3P water; 0.15 M NaCl; 2 fs timestep; 310 K; NVT 0.5 ns then NPT 5 ns,
  followed by 100 ns unrestrained NPT production; coordinates saved every 10 ps.
- PFOA (net charge −1) parameterised with GAFF2 and AM1-BCC charges (AmberTools 26 `antechamber`, ACPYPE).
- Analysis after `gmx trjconv -pbc mol -center`: backbone/ligand RMSD, Cα RMSF, Rg, SASA, all-atom minimum distance and
  contacts (<0.45 nm); FEL from the RMSD–Rg joint distribution.
- MM-GBSA with gmx_MMPBSA 1.5.0.3 (igb = 5, mbondi2, 0.15 M salt) on 251 frames evenly spaced over the final 50 ns.

Legacy note: earlier OpenMM/OBC2 **implicit-solvent** runs were superseded by the explicit-solvent production reported
here; those inputs and series have been removed from this repository so that only the manuscript's method is distributed.

## Key processed data

| File | Content |
|---|---|
| `data/md_gromacs/Table_S7_MD_per_frame_time_series.csv` | per-frame backbone RMSD, ligand RMSD, Rg, SASA and contacts (20–100 ns) |
| `data/md_gromacs/Table_S8_MMGBSA_per_snapshot.csv` | per-snapshot MM-GBSA ΔTOTAL (251 frames, final 50 ns) |
| `data/md_gromacs/Table_S18_protein_PFOA_distance_contacts.csv` | per-frame minimum protein–PFOA distance and contact counts |
| `data/md_gromacs/Table_S19_MMPBSA_per_residue_decomposition.csv` | per-residue MM-GBSA decomposition |
| `data/intersection_genes_479.txt` | 479 shared PFOA–MASLD genes |
| `data/hub_scores_all_nodes.csv` | per-node scores for the six algorithms |
| `data/docking/redocking_validation.csv` | native-ligand redocking validation (Table S17) |
| `data/nhanes/` | NHANES analysis dataset and survey-weighted results |

## Companion manuscript

The companion machine-learning/immune-infiltration/nomogram manuscript from the same group shares the 479-gene set.
Its code and data are kept for completeness but are **not** part of the P1 analyses:

- `code/05_ml/`, `code/11_immune_infiltration/`, `code/12_nomogram/`
- `data/ml/`, `data/cohort/gse126848_score_per_sample.csv`

The present manuscript uses the shared set for docking, explicit-solvent MD and NHANES anchoring only.

## Software versions

GROMACS 2024.2; AmberTools 26; ACPYPE; gmx_MMPBSA 1.5.0.3; AutoDock Vina 1.2.5; Open Babel 3.1.0; Cytoscape 3.10.4
(cytoHubba 0.1); STRING v12; R 4.6 with `survey` and `limma`. Scripts retain the original project-root variables
(e.g. `BASE`, `RUNS`); update them to your local paths before rerunning.

## License

Code: MIT (see `LICENSE`). Processed data: CC BY 4.0 (see `LICENSE-DATA`).
