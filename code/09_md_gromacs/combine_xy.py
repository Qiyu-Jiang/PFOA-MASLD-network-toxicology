# -*- coding: utf-8 -*-
# 用法: python combine_xy.py a.xvg b.xvg [out.dat]
# v2 修复: 原版只打印到 stdout —— 06 步以 3 个参数调用, 第 3 个参数被无视,
#         2d.dat 从未生成, gmx sham 随即报"文件不存在"。
#         现约定: 给第 3 参数则写文件(打印行数), 不给则维持原 stdout 行为。
import sys
def read_xvg(fn):
    rows=[]
    for l in open(fn):
        if l.startswith(("#","@")): continue
        p=l.split()
        rows.append((float(p[0]), float(p[1])))
    return rows
A=read_xvg(sys.argv[1]); B=read_xvg(sys.argv[2])
if len(A)!=len(B):
    sys.exit(f"ERROR: 两条曲线行数不等 ({len(A)} vs {len(B)}) —— 检查两者 -b 是否一致")
out=[f"{va:.5f} {vb:.5f}" for (ta,va),(tb,vb) in zip(A,B)]
if len(sys.argv)>3:
    open(sys.argv[3],"w").write("\n".join(out)+"\n")
    print(f"written {len(out)} rows -> {sys.argv[3]}")
else:
    print("\n".join(out))