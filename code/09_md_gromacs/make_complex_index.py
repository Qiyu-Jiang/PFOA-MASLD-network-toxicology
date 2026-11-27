# -*- coding: utf-8 -*-
# 用法: python make_complex_index.py index.ndx [atom_counts.txt]
# 追加 [r_PFOA] 与 [Protein_PFOA] 组, 并打印 0 基组号清单。
# 若 index 中缺 r_PFOA(acpype 残基名可能是 PFO/PFOT 等而非 PFOA),
# 则按"体系里蛋白原子在前、配体紧随其后"的顺序重建:
#   ligand ids = protein_atoms+1 .. protein_atoms+ligand_atoms
import sys, re
fn = sys.argv[1]
counts = sys.argv[2] if len(sys.argv) > 2 else None

blocks, cur = {}, None
for line in open(fn):
    s = line.strip()
    if not s or s.startswith(";"):
        continue
    m = re.match(r'\[\s*(.+?)\s*\]', s)
    if m:
        cur = m.group(1)
        blocks.setdefault(cur, [])
        continue
    if cur is not None:
        blocks[cur].extend(int(x) for x in s.split())

assert "Protein" in blocks, "index 中没有 [Protein] 组"
if "r_PFOA" not in blocks:
    if not counts:
        raise SystemExit("index 缺 [r_PFOA], 且未给 atom_counts.txt —— 无法重建配体组")
    pc = dict(l.split() for l in open(counts) if l.strip())
    nprot, nlig = int(pc["protein"]), int(pc["ligand"])
    blocks["r_PFOA"] = list(range(nprot + 1, nprot + nlig + 1))
    print("r_PFOA 由原子数重建: %d-%d (%d atoms)" % (nprot + 1, nprot + nlig, nlig))

merged = sorted(set(blocks["Protein"]) | set(blocks["r_PFOA"]))
if "Protein_PFOA" in blocks:
    print("Protein_PFOA 已存在, 跳过追加")
else:
    blocks["Protein_PFOA"] = merged

with open(fn, "w") as f:
    for name, ids in blocks.items():
        f.write("[ %s ]\n" % name)
        for i in range(0, len(ids), 15):
            f.write(" ".join(str(x) for x in ids[i:i + 15]) + "\n")
print("=== 组号清单 (GROMACS/gmx_MMPBSA 均按 0 基) ===")
for n, (name, ids) in enumerate(blocks.items(), start=0):
    print("  %3d  %s  (%d atoms)" % (n, name, len(ids)))
print(">> 07 步: bash 07_mmpbsa.sh <体系>  (内部按组名 -cg Protein r_PFOA, 无需组号)")
