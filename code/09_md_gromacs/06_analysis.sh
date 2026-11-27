#!/bin/bash
# 用法: bash 06_analysis.sh AKT1
# 修复点(全部为 A 级):
#   A1 配体 RMSD: 以 Backbone 拟合、对 r_PFOA 算位移 (原版 r_PFOA&r_PFOA 是自拟合,
#      只剩内部构象 RMSD, 完全测不出"是否留在口袋", README 检查点会失效)
#   A2 FEL 对齐: rmsd 与 rg 使用同一 -b 20000 (原版 rg 未跳段, combine_xy 错位配对)
#   A3 Rg/SASA: 用 Protein 组 (原版 System 含水+离子, 数值无意义)
#   A4 组名替代硬编码 "1 13": 先 make_ndx 建 Protein_PFOA 联合组并打印组号
#   A5 trjconv 输出 Protein_PFOA (原版 System -> "md_nw" 实际带全部水)
#   B7 新增 蛋白-配体接触数 (mindist -on, 0.45 nm, 与老论文 Table S3 口径一致)
SYS=$1
# ---- index: 建组并显示编号 (后续 07 步 gmx_MMPBSA 需要实际数字) ----
printf "q
" | gmx make_ndx -f ${SYS}/md.tpr -o ${SYS}/index.ndx   # 只取默认组(不依赖配体残基名)
python make_complex_index.py ${SYS}/index.ndx ${SYS}/atom_counts.txt   # 确定性建 [r_PFOA]+[Protein_PFOA] 并打印 0 基组号
grep -n "^\s*\[" ${SYS}/index.ndx
# ---- PBC 修复(必须): mdrun 的 xtc 坐标跨周期边界, 直接算 RMSD/Rg/SASA/氢键/接触会失真 ----
printf "Protein\nSystem\n" | gmx trjconv -s ${SYS}/md.tpr -f ${SYS}/md.xtc \
    -o ${SYS}/md_pbc.xtc -pbc mol -center
# ---- RMSD (统一 -b 20000: 跳过产出段前 ~20 ns; 全部读 md_pbc.xtc) ----
printf "Backbone\nBackbone\n" | gmx rms -s ${SYS}/md.tpr -n ${SYS}/index.ndx -f ${SYS}/md_pbc.xtc -o ${SYS}/rmsd_protein.xvg -b 20000
printf "Backbone\nr_PFOA\n" | gmx rms -s ${SYS}/md.tpr -n ${SYS}/index.ndx -f ${SYS}/md_pbc.xtc -o ${SYS}/rmsd_ligand.xvg -b 20000
# 配体内部构象 RMSD (可选, 供对照; 不是稳定性判据)
printf "r_PFOA\nr_PFOA\n" | gmx rms -s ${SYS}/md.tpr -n ${SYS}/index.ndx -f ${SYS}/md_pbc.xtc -o ${SYS}/rmsd_ligand_internal.xvg -b 20000
# ---- RMSF (逐残基 C-alpha) ----
echo "C-alpha" | gmx rmsf -s ${SYS}/md.tpr -n ${SYS}/index.ndx -f ${SYS}/md_pbc.xtc -o ${SYS}/rmsf.xvg -res -b 20000
# ---- Rg / SASA (Protein; 与 FEL 同窗口) ----
echo "Protein" | gmx gyrate -s ${SYS}/md.tpr -n ${SYS}/index.ndx -f ${SYS}/md_pbc.xtc -o ${SYS}/rg.xvg -b 20000
echo "Protein" | gmx sasa -s ${SYS}/md.tpr -n ${SYS}/index.ndx -f ${SYS}/md_pbc.xtc -o ${SYS}/sasa.xvg -b 20000
# ---- 蛋白-配体氢键 ----
printf "Protein\nr_PFOA\n" | gmx hbond -s ${SYS}/md.tpr -n ${SYS}/index.ndx -f ${SYS}/md_pbc.xtc -num ${SYS}/hbnum.xvg -n ${SYS}/index.ndx -b 20000
# ---- 蛋白-配体接触数 (<0.45 nm) ----
printf "Protein\nr_PFOA\n" | gmx mindist -s ${SYS}/md.tpr -n ${SYS}/index.ndx -f ${SYS}/md_pbc.xtc -n ${SYS}/index.ndx \
    -on ${SYS}/contacts.xvg -d 0.45 -b 20000
# ---- FEL: Backbone RMSD x Protein Rg 联合分布 (同窗口, 同步长) ----
python combine_xy.py ${SYS}/rmsd_protein.xvg ${SYS}/rg.xvg ${SYS}/2d.dat
gmx sham -f ${SYS}/2d.dat -ls ${SYS}/fel.xpm -nlevels 64
python fel_plot.py ${SYS}/2d.dat ${SYS}/fel.png 310 50   # 直接由 2d.dat 重算 FEL(xpm 格式各版本不一, 不解析)
# ---- 剥水轨迹: 输出 Protein_PFOA 组 (MM-GBSA 用; 帧数 10000, 全产出段) ----
echo "Protein_PFOA" | gmx trjconv -s ${SYS}/md.tpr -n ${SYS}/index.ndx -f ${SYS}/md_pbc.xtc -n ${SYS}/index.ndx \
    -o ${SYS}/md_nw.xtc
echo "DONE analysis ${SYS}"
