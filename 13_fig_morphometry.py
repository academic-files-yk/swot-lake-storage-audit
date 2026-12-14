"""Fig. 6 (r5): morphometry, lake size and the transferability of the empirical error model.
Inputs: output/morphometry_lakes.csv, output/morphometry.json (12_morphometry.py), pairs_F_q0_model.csv.
"""
import json

import geopandas as gpd
import numpy as np
import pandas as pd

from common import HERE, OUT, WORK
from figstyle import *

style()
FIG = HERE / "figures"
L = pd.read_csv(OUT / "morphometry_lakes.csv")
R = json.load(open(OUT / "morphometry.json"))
P = pd.read_csv(WORK / "pairs_F_q0_model.csv")
HL = WORK / "hydrolakes/HydroLAKES_points_v10_shp/HydroLAKES_points_v10.shp"

fig, axs = plt.subplots(1, 3, figsize=(FULL, 56 * MM), constrained_layout=True)

ax = axs[0]
m = L.dropna(subset=["sdi", "wse_nmad"])
sc = ax.scatter(m.sdi, m.wse_nmad * 100, c=np.log10(m.pld_area), s=9, cmap="viridis", lw=0)
ax.set_xscale("log"); ax.set_xticks([1, 2, 4, 8]); ax.set_xticklabels(["1", "2", "4", "8"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax.set_xlabel("Shoreline development index"); ax.set_ylabel("WSE error per lake, NMAD (cm)")
ax.set_ylim(0, 30)
nout = int((m.wse_nmad * 100 > 30).sum())
if nout:
    ax.text(0.97, 0.97, f"{nout} lake{'s' if nout > 1 else ''} > 30 cm not shown", transform=ax.transAxes, ha="right", va="top", fontsize=6.3, color=INK2)
s = R["spearman"]["sdi_vs_wse_nmad"]
ax.text(0.97, 0.80, f"Spearman ρ = {s['rho']:.2f}\np = {s['p']:.2f}, {s['n']} lakes", transform=ax.transAxes,
        ha="right", va="top", fontsize=6.5)
cb = fig.colorbar(sc, ax=ax, shrink=0.8, pad=0.01); cb.set_label("log$_{10}$ area (km$^2$)", fontsize=6.5)
cb.ax.tick_params(labelsize=6)
title(ax, "a", "Level error and shoreline shape")

ax = axs[1]
c = R["cov_model_by_size"]
k = list(c)
x = np.arange(len(k))
ax.bar(x - 0.18, [100 * c[i]["within_1sigma"] for i in k], 0.36, color=PAL[0], label="Within ±1σ")
ax.bar(x + 0.18, [100 * c[i]["within_1p96sigma"] for i in k], 0.36, color=PAL[2], label="Within ±1.96σ")
ax.axhline(68.3, color=PAL[0], lw=0.8, ls=":"); ax.axhline(95, color=PAL[2], lw=0.8, ls=":")
ax.set_xticks(x); ax.set_xticklabels([f"{i}\n({c[i]['lakes']})" for i in k], fontsize=6.5)
ax.set_xlabel("PLD reference area, km$^2$ (lakes)"); ax.set_ylabel("Pairs within interval (%)")
ax.set_ylim(0, 115); ax.legend(fontsize=6.3, loc="upper left", ncol=2)
title(ax, "b", "Error-model coverage by size")

ax = axs[2]
g = gpd.read_file(HL, ignore_geometry=True, columns=["Lake_type", "Lake_area", "Shore_dev"])
g = g[(g.Lake_type == 2) & (g.Lake_area >= 0.1)]
ax.hexbin(np.log10(g.Lake_area), np.log10(g.Shore_dev), gridsize=28, cmap="Greys", mincnt=1, bins="log", lw=0)
ax.scatter(np.log10(m.pld_area), np.log10(m.sdi), s=6, color=PAL[1], lw=0, label="Audited reservoirs")
lo_s, hi_s = np.log10(R["sample"]["sdi_p5_p50_p95"][0]), np.log10(R["sample"]["sdi_p5_p50_p95"][2])
lo_a, hi_a = np.log10(R["sample"]["area_p5_p50_p95"][0]), np.log10(R["sample"]["area_p5_p50_p95"][2])
ax.add_patch(plt.Rectangle((lo_a, lo_s), hi_a - lo_a, hi_s - lo_s, fill=False, ec=PAL[1], lw=0.9, ls="--"))
ax.set_xticks([-1, 0, 1, 2, 3]); ax.set_xticklabels(["0.1", "1", "10", "100", "1000"])
ax.set_yticks(np.log10([1, 2, 4, 8])); ax.set_yticklabels(["1", "2", "4", "8"])
ax.set_xlabel("Area (km$^2$)"); ax.set_ylabel("Shoreline development index")
f = R["coverage_of_global"]["global_reservoirs_ge_0p1km2"]["frac_within_sample_range"]
ax.text(0.03, 0.97, f"Grey: global reservoirs ≥ 0.1 km$^2$\n{100 * f:.0f}% inside dashed box", transform=ax.transAxes,
        ha="left", va="top", fontsize=6.3)
title(ax, "c", "Sample vs global reservoirs")
save(fig, "Fig6", FIG)
