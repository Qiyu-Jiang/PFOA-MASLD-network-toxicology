# Method notes

## MD and MM-GBSA (explicit solvent; current protocol)

- GROMACS 2024.2; AMBER14SB force field; TIP3P water; 0.15 M NaCl; 2 fs integration; LINCS constraints;
  PME electrostatics (1.0 nm cutoff); 310 K (Nosé–Hoover) and 1 bar (Parrinello–Rahman).
- PFOA (net charge −1, carboxylate) parameterised with GAFF2 and AM1-BCC charges (AmberTools 26 `antechamber`,
  converted with ACPYPE).
- Equilibration: 0.5 ns NVT with positional restraints on protein heavy atoms, then 5 ns NPT with restraint
  reference coordinates scaled by centre of mass; production: 100 ns unrestrained NPT; frames every 10 ps.
- Trajectories made whole and compact (`gmx trjconv -pbc mol -center`) before analysis. Metrics: backbone and ligand
  RMSD, per-residue Cα RMSF, Rg, SASA, all-atom (hydrogen-inclusive) protein–ligand minimum distance, and contact
  counts (protein atoms within 0.45 nm of PFOA); FEL from the joint RMSD–Rg distribution over the final 80 ns.
- MM-GBSA: gmx_MMPBSA 1.5.0.3 (AmberTools 26 sander; igb = 5, mbondi2 radii, 0.15 M salt) on 251 frames evenly
  spaced over the final 50 ns (every 20th 10-ps frame). Per-residue decomposition is not strictly additive and is
  interpreted qualitatively.
- Scope of the distributed code: `00`–`07` scripts assume pre-existing production `md.tpr`/`md.xtc`; system build,
  solvation and the EM/NVT/NPT/production runs are described by the `mdp` files and Methods. Topologies and starting
  structures are available from the authors on request.
- Docking: AutoDock Vina 1.2.5, 25 Å search box, rigid receptor; native-ligand redocking recovered 4/7 assessable
  ligands within 2.0 Å (median 1.14 Å). PPARγ (2PRG) native ligand was not recovered (3.00 Å) and its pose is
  exploratory; MMP9 (1GKC) was docked with the catalytic zinc removed (exploratory).

Legacy note: earlier OpenMM 8.6.1/OBC2 implicit-solvent runs (4 fs, 300 K, 25 MM-GBSA frames, MMFF94 charges) are
superseded by the explicit-solvent protocol above and are not part of this manuscript. Their inputs and series have
been removed from this repository.

## Network and hub prioritisation

- PPI network: STRING v12 export, confidence >= 0.4 combined score; hub consensus: cytoHubba (MCC, MNC, Degree,
  Closeness, Radiality, EPC), top-10 per algorithm; cross-validated against a custom Python implementation.
- EPC: a naive fixed-threshold percolation variant degenerates on this dense network (mass ties) and is excluded;
  the final analysis uses the official cytoHubba plugin EPC, reproduced with an adaptive-threshold implementation
  (`run_09`; Spearman rho = 0.9965; top-10 overlap 8/10 within Monte-Carlo noise).

## Machine learning (companion manuscript)

- Three selector families (LASSO logistic regression, random forest, SVM-RFE), intersection-based signature;
  external testing in GSE48452. Code in `code/05_ml/`; data in `data/ml/`. Not used in the P1 manuscript.

## NHANES anchor

Survey-weighted linear models (R `survey`; two-cycle PFAS subsample weights, strata/PSU design) of log-transformed
ALT/AST/GGT and FLI on log2 serum PFOA (sum of linear and branched isomers; below-LOD values imputed as LOD/√2 by
NHANES), adjusted for age, sex, race/ethnicity, BMI, cotinine and cycle (NHANES 2015–2018; n = 3,212 adults).
Outputs in `data/nhanes/`.

## Paths and environment

Scripts retain the original project-root variables (e.g. `BASE`, `base`, `RUNS`); update them to your local paths
before rerunning.

## Changelog

- 2026-11-27: MD/MM-GBSA section replaced with the explicit-solvent GROMACS protocol used in the P1 manuscript;
  `code/09_md_gromacs/` and `data/md_gromacs/` added; superseded OpenMM/OBC2 implicit-solvent inputs and series
  removed; README and CITATION.cff aligned to the P1 title.
- Earlier: NHANES survey-weighted models; specificity controls; hub-score export repacked from the corrected official
  EPC file; TargetNet/PharmMapper counts documented; Table S15 added; docking note clarified for MMP9 (zinc removed);
  figures regenerated.
