# -*- coding: utf-8 -*-
# 用法: python fel_plot.py 2d.dat fel.png [T_kelvin] [bins]
# 说明: 直接从 gmx sham 的输入 2d.dat(RMSD, Rg 两列) 重算自由能面并绘图,
#       不再解析 .xpm(gmx 各版本 xpm 图例格式不一致: 有的写数值, 有的只写 #RRGGBB,
#       解析器极易崩或错位)。算法与 gmx sham 相同: dG = -kT ln(P/Pmax)。
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fn = sys.argv[1]
out = sys.argv[2]
T = float(sys.argv[3]) if len(sys.argv) > 3 else 310.0
bins = int(sys.argv[4]) if len(sys.argv) > 4 else 50

d = np.loadtxt(fn, comments=["#", "@"])
x, y = d[:, 0], d[:, 1]

H, xe, ye = np.histogram2d(x, y, bins=bins)
P = H / H.sum()
k = 0.0083145  # kJ/mol/K
with np.errstate(divide="ignore"):
    G = -k * T * np.log(P / P.max())
G = np.where(np.isfinite(G), G, np.nan)
G = np.clip(G, 0.0, 20.0)

fig, ax = plt.subplots(figsize=(4.6, 3.9), dpi=300)
im = ax.pcolormesh(xe, ye, G.T, cmap="jet", shading="auto", vmin=0, vmax=20)
ax.set_xlabel("Backbone RMSD (nm)")
ax.set_ylabel("Rg (nm)")
cb = fig.colorbar(im, ax=ax)
cb.set_label("DG (kJ/mol)")
fig.tight_layout()
fig.savefig(out)
print("saved", out, "| frames:", len(x), "| bins:", bins)
