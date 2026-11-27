# -*- coding: utf-8 -*-
# 用法: python 00_split_inputs.py AKT1
# 前提: md_inputs/<SYS>/{complex_start.pdb, lig_fixed.sdf} 与本目录同级可寻
# 产出: <SYS>/protein.pdb + <SYS>/ligand.pdb (同一坐标系, 与老隐式溶剂 MD 起点完全一致)
import sys, os
sysname = sys.argv[1]
src = os.path.join("md_inputs", sysname)
dst = sysname
os.makedirs(dst, exist_ok=True)

# 实际 md_inputs 里配体残基名是 LIG(不是 PFOA) —— 自动识别, 兼容 PFOA/LIG 等命名
STD_HET = {"HOH", "WAT", "SOL", "NA", "CL", "K", "MG", "CA", "ZN", "SO4", "PO4", "GOL", "EDO"}
prot, lig, lig_names = [], [], set()
with open(os.path.join(src, "complex_start.pdb"), errors="ignore") as f:
    for line in f:
        if line.startswith("ATOM"):
            prot.append(line)
        elif line.startswith("HETATM"):
            resn = line[17:20].strip()
            if resn in STD_HET:
                continue                      # 水/离子丢弃
            lig_names.add(resn); lig.append(line)
        elif line.startswith("TER"):
            if not lig:
                prot.append(line)      # 配体之后的 TER(TER 6115 LIG L 1)不能带进 protein.pdb,
                                       # 否则 pdb2gmx 会看到一个无原子的 L 链
if len(lig_names) > 1:
    raise SystemExit(f"ERROR: 多个非标准 HETATM 残基 {sorted(lig_names)} —— 需人工指定配体")

if not lig:
    raise SystemExit("ERROR: complex_start.pdb 中未找到配体 HETATM 残基")
print("ligand resname:", sorted(lig_names))
if not any(l.startswith("TER") for l in prot):
    prot.append("TER\n")

with open(os.path.join(dst, "protein.pdb"), "w") as f:
    f.write("REMARK protein from %s complex_start.pdb (OpenMM build, same frame as implicit run)\n" % sysname)
    f.writelines(prot)
    f.write("END\n")
with open(os.path.join(dst, "ligand.pdb"), "w") as f:
    f.writelines(lig)
    f.write("END\n")

# ligand.sdf 带键级, 供 antechamber 使用 (PFOA 全氟化无氢, 不需加氢)
import shutil
shutil.copyfile(os.path.join(src, "lig_fixed.sdf"), os.path.join(dst, "ligand.sdf"))
print("protein.pdb atoms:", sum(1 for l in prot if l.startswith(("ATOM","HETATM"))))
print("ligand.pdb atoms :", sum(1 for l in lig if l.startswith(("ATOM","HETATM"))))
print("ligand.sdf copied (bond-order aware)")
