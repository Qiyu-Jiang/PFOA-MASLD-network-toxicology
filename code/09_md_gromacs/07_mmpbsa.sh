#!/bin/bash
# 用法: bash 07_mmpbsa.sh AKT1      (不需要手工传组号)
#
# 依据 gmx_MMPBSA v1.5.x 官方 CLI(源码 GMXMMPBSA/commandlineparser.py, 已抓取核验):
#   -cs = 复合物结构文件(.tpr 推荐)               -> 全体系 md.tpr
#   -cp = 复合物 GROMACS 拓扑(*.top) 【Required】 -> topol_merged.top
#         源码原文: "Required GROMACS complex topology (*.top). Parameters are converted
#         with ParmEd; ... Small-molecule ligands must be included in this topology."
#         官方 3D-RISM 示例即 -cs com.tpr + -cp topol.top + -ci + -cg + -ct;
#         -lm(mol2) 旧路径已废弃, GAFF2 小分子参数只能经 -cp 拓扑进入。
#   -cg = "Receptor and ligand groups"            -> 受体在前, 配体在后; 支持组名
#   -ct = 复合物轨迹(pbc 已去除; 刚体拟合与否不改变 GB 能量) -> md_pbc.xtc(全体系, 工具内部剥溶剂)
#
# 注意: -s 在 gmx_MMPBSA 里是 --stability 布尔开关(稳定性分析模式), 不是结构旗标;
#       误写裸 -s 会静默切换成稳定性计算而非结合能计算。结构一律用 -cs。
SYS=$1
# 兼容 py3.11 专用环境: 在 md 环境外另建 mmpbsa 环境装 gmx_MMPBSA,
# 运行时 export GMXMMPBSA_BIN=/root/miniconda3/envs/mmpbsa/bin/gmx_MMPBSA 即可
GMXMMPBSA_CMD=${GMXMMPBSA_BIN:-gmx_MMPBSA}
$GMXMMPBSA_CMD -O -i mmpbsa.in \
    -cs ${SYS}/md.tpr \
    -cp ${SYS}/topol_merged.top \
    -ci ${SYS}/index.ndx \
    -cg ${REC:-Protein} ${LIG:-r_PFOA} \
    -ct ${SYS}/md_pbc.xtc \
    -o ${SYS}/FINAL_RESULTS_MMPBSA.dat \
    -eo ${SYS}/MMPBSA_energy.csv

# 若 -cp 报找不到 amber14sb.ff: conda 环境 GMXDATA 未设, 先
#   export GMXDATA=$(conda info --base)/envs/md/share/gromacs/top   再重跑
# 若报 "atom count mismatch / trajectory does not match structure", 改用子集 tpr 兜底:
#   echo "Protein_PFOA" | gmx convert-tpr -s ${SYS}/md.tpr -n ${SYS}/index.ndx -o ${SYS}/md_nw.tpr
#   gmx make_ndx -f ${SYS}/md_nw.tpr -o ${SYS}/nw_index.ndx <<EOF
#   r PFOA
#   q
#   EOF
#   gmx_MMPBSA -O -i mmpbsa.in -cs ${SYS}/md_nw.tpr -cp ${SYS}/topol_merged.top \
#       -ci ${SYS}/nw_index.ndx -cg ${REC:-Protein} ${LIG:-r_PFOA} -ct ${SYS}/md_nw.xtc \
#       -o ${SYS}/FINAL_RESULTS_MMPBSA.dat -eo ${SYS}/MMPBSA_energy.csv
#
# 产出: FINAL_RESULTS_MMPBSA.dat(ΔVDWAALS/ΔEEL/ΔEGB/ΔESURF/ΔTOTAL ± SD, 末尾含逐残基分解)
#       MMPBSA_energy.csv(逐帧能量)