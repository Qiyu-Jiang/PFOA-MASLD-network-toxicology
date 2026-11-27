# -*- coding: utf-8 -*-
# 用法: python 03_merge_system.py AKT1
# 修复点: 1) include 幂等插入 + atomtypes 位置提示
#         2) [molecules] 只追加一次 PFOA
#         3) 合并前做同坐标系断言 (配体必须落在蛋白坐标范围内, 防 frame 错位)
import sys, os, re, shutil
sysname = sys.argv[1]

top = open(f"{sysname}/protein.top").read()
assert '#include "PFOA_GMX.itp"' not in top, "PFOA_GMX.itp 已被 include, 请检查是否重复运行"
# GAFF2 atomtypes 需在 amber14sb 的 [bondtypes] 之前生效;
# 插到第一个 #include 强力场语句之后是最稳的位置
m = re.search(r'#include\s+"[^"]*forcefield\.itp"', top)
if m:
    ins = m.end()
    top = top[:ins] + '\n#include "PFOA_GMX.itp"' + top[ins:]
else:
    top = top.replace("#include \"posre.itp\"",
                      "#include \"posre.itp\"\n#include \"PFOA_GMX.itp\"")
# [molecules] 追加一次 —— 关键: PFOA 行必须插在 Protein 行之后,
# 因为 complex.gro 的坐标顺序是 protein-first (pa + la);
# 若 PFOA 在前, grompp 会把蛋白前 17 个原子按 PFOA 拓扑读入 -> atom name mismatch fatal
# 从 acpype 的 itp 读真实 moleculetype 名(acpype 可能用 PFO/PFOA 等命名, 与文件名不必相同)
MOLNAME = "PFOA"
_itp = f"{sysname}/PFOA_GMX.itp"
if os.path.exists(_itp):
    _tail = open(_itp).read().split("[ moleculetype ]")[-1]
    for _l in _tail.splitlines():
        _st = _l.strip()
        if _st and not _st.startswith(";"):
            MOLNAME = _st.split()[0]
            break
print("moleculetype name:", MOLNAME)

# --- 让拓扑自包含: 把 ff 与配体 itp 的 #include 改成绝对路径 ---
# 原因: 07 步 gmx_MMPBSA 用 ParmEd 读 topol_merged.top; 相对 include 是否解析取决于 cwd/GMXLIB,
#       改成绝对路径后无论从哪里调用都不会报 "cannot find amber14sb.ff/forcefield.itp"
_abs_itp = os.path.abspath(_itp)
if os.path.exists(_abs_itp):
    top = top.replace('#include "PFOA_GMX.itp"', '#include "%s"' % _abs_itp)
# v5 修正: 原 V9 只改写 forcefield.itp —— pdb2gmx 拓扑还含 amber14sb.ff/tip3p.itp 与 ions.itp
#          (均在 solvate/genion 前就存在), "自包含"因此不成立; 且 GMXDATA 探测未兼容
#          "GMXDATA 指向 share/gromacs、其下为 top/" 的标准布局(ParmEd 按 GMXDATA/top 找)。
_ffdirs = []
for _k in ("GMXLIB", "GMXDATA"):
    if os.environ.get(_k):
        _ffdirs.append(os.environ[_k])
        _ffdirs.append(os.path.join(os.environ[_k], "top"))
_gmx = shutil.which("gmx")
if _gmx:
    _ffdirs.append(os.path.abspath(os.path.join(os.path.dirname(_gmx), "..", "share", "gromacs", "top")))
_ff_found = None
for _d in _ffdirs:
    if os.path.isdir(os.path.join(_d, "amber14sb.ff")):
        _ff_found = os.path.abspath(os.path.join(_d, "amber14sb.ff"))
        break
if _ff_found:
    top, _n = re.subn(r'#include\s+"[^"]*amber14sb\.ff/([^"]+)"',
                      lambda mm: '#include "%s"' % os.path.join(_ff_found, mm.group(1)),
                      top)
    print("ff includes -> absolute: %d 处 -> %s" % (_n, _ff_found))
else:
    print("WARNING: 未能定位 amber14sb.ff(GMXDATA/GMXLIB/gmx 探测均失败), ff include 保持相对路径;")
    print("         ParmEd 将按 GROMACS_TOPDIR 解析, 前提是 07 运行环境 gmx 可用(目标机满足)")
if not re.search(r'^\s*PFOA\s+1\s*$', top, flags=re.M):
    # 多链体系: protein.top 有多个 Protein_chain_X 分子(AKT1 6 条蛋白链 / PPAR 各 1 条);
    # 坐标顺序是"全部蛋白链在前、配体最后", 故 PFOA 必须追加到 [ molecules ] 末行之后;
    # 插在第一条 Protein 行之后会让 grompp 分子分配错位 -> atom name mismatch fatal
    lines = top.split("\n")
    mi = next((i for i, l in enumerate(lines) if l.strip().startswith("[ molecules ]")), None)
    assert mi is not None, "protein.top 缺少 [ molecules ] 段"
    last = mi
    for j in range(mi + 1, len(lines)):
        st = lines[j].strip()
        if st.startswith("["):
            break
        if st and not st.startswith(";"):
            last = j
    lines.insert(last + 1, MOLNAME + "             1")
    top = "\n".join(lines)

open(f"{sysname}/topol_merged.top", "w").write(top)

def read_gro(fn):
    lines = open(fn).read().splitlines()
    natoms = int(lines[1].strip())
    atoms = lines[2:2+natoms]
    box = lines[2+natoms]
    return atoms, box

pa, _ = read_gro(f"{sysname}/protein.gro")
la, _ = read_gro(f"{sysname}/PFOA_GMX.gro")

# 同坐标系断言: 配体 x 坐标须落在蛋白坐标范围附近 ( pdb2gmx/acpype 都不改 frame )
pmin = min(float(l[20:28]) for l in pa); pmax = max(float(l[20:28]) for l in pa)
lmin = min(float(l[20:28]) for l in la); lmax = max(float(l[20:28]) for l in la)
print(f"protein x-range {pmin:8.3f} .. {pmax:8.3f} nm")
print(f"ligand  x-range {lmin:8.3f} .. {lmax:8.3f} nm")
if lmax < pmin - 1.0 or lmin > pmax + 1.0:
    raise SystemExit("ERROR: 配体与蛋白坐标疑似不在同一坐标系 —— 停止, 检查 ligand 来源")

combined = pa + la
with open(f"{sysname}/complex.gro", "w") as f:
    f.write("Protein-PFOA complex\n")
    f.write(f"{len(combined)}\n")
    f.write("\n".join(combined) + "\n")
    f.write("   0.00000   0.00000   0.00000\n")  # 占位盒; 04 步 editconf 会重建
open(f"{sysname}/atom_counts.txt", "w").write(("protein %d" % len(pa)) + chr(10) + ("ligand %d" % len(la)) + chr(10))   # 06 用: 后 len(la) 个原子即配体
print(f"complex.gro ({len(combined)} atoms) + topol_merged.top written")
