#!/bin/bash
# Usage: bash 06_analysis.sh AKT1|PPARA|PPARG
# Analysis of one 100-ns explicit-solvent trajectory with GROMACS.
# Notes:
#   1) Ligand RMSD is computed after fitting on the protein backbone, so it reports
#      whether PFOA stays in the pocket (an r_PFOA&r_PFOA fit would only report
#      internal conformational change).
#   2) RMSD, Rg, SASA, contacts and the FEL use the same window (-b 20000 ps, i.e.
#      the final 80 ns) to keep the paired quantities aligned.
#   3) Rg and SASA are computed on the Protein group (not System, which includes
#      water and ions).
#   4) Group indices are built deterministically by make_complex_index.py rather
#      than hard-coded.
#   5) Trajectories are made whole before analysis; the stripped Protein_PFOA
#      trajectory is written for MM-GBSA.
SYS=$1

# Build index groups and print the resulting 0-based group numbers.
printf "q\n" | gmx make_ndx -f ${SYS}/md.tpr -o ${SYS}/index.ndx
python make_complex_index.py ${SYS}/index.ndx ${SYS}/atom_counts.txt
grep -n "^\s*\[" ${SYS}/index.ndx

# Periodic-boundary correction (required: xtc coordinates cross the box).
printf "Protein\nSystem\n" | gmx trjconv -s ${SYS}/md.tpr -f ${SYS}/md.xtc \
    -o ${SYS}/md_pbc.xtc -pbc mol -center

# RMSD (all quantities use -b 20000 ps = 20 ns, i.e. the final 80 ns).
printf "Backbone\nBackbone\n" | gmx rms -s ${SYS}/md.tpr -n ${SYS}/index.ndx -f ${SYS}/md_pbc.xtc -o ${SYS}/rmsd_protein.xvg -b 20000
printf "Backbone\nr_PFOA\n" | gmx rms -s ${SYS}/md.tpr -n ${SYS}/index.ndx -f ${SYS}/md_pbc.xtc -o ${SYS}/rmsd_ligand.xvg -b 20000
printf "r_PFOA\nr_PFOA\n" | gmx rms -s ${SYS}/md.tpr -n ${SYS}/index.ndx -f ${SYS}/md_pbc.xtc -o ${SYS}/rmsd_ligand_internal.xvg -b 20000

# Per-residue C-alpha RMSF.
echo "C-alpha" | gmx rmsf -s ${SYS}/md.tpr -n ${SYS}/index.ndx -f ${SYS}/md_pbc.xtc -o ${SYS}/rmsf.xvg -res -b 20000

# Rg and SASA on the Protein group.
echo "Protein" | gmx gyrate -s ${SYS}/md.tpr -n ${SYS}/index.ndx -f ${SYS}/md_pbc.xtc -o ${SYS}/rg.xvg -b 20000
echo "Protein" | gmx sasa -s ${SYS}/md.tpr -n ${SYS}/index.ndx -f ${SYS}/md_pbc.xtc -o ${SYS}/sasa.xvg -b 20000

# Protein-ligand contacts: protein atoms within 0.45 nm of PFOA.
printf "Protein\nr_PFOA\n" | gmx mindist -s ${SYS}/md.tpr -n ${SYS}/index.ndx -f ${SYS}/md_pbc.xtc \
    -on ${SYS}/contacts.xvg -d 0.45 -b 20000

# Free-energy landscape: joint backbone-RMSD/Rg distribution over the same window.
python combine_xy.py ${SYS}/rmsd_protein.xvg ${SYS}/rg.xvg ${SYS}/2d.dat
gmx sham -f ${SYS}/2d.dat -ls ${SYS}/fel.xpm -nlevels 64
python fel_plot.py ${SYS}/2d.dat ${SYS}/fel.png 310 50

# Strip solvent for MM-GBSA (Protein_PFOA group).
echo "Protein_PFOA" | gmx trjconv -s ${SYS}/md.tpr -n ${SYS}/index.ndx -f ${SYS}/md_pbc.xtc \
    -o ${SYS}/md_nw.xtc
echo "DONE analysis ${SYS}"
