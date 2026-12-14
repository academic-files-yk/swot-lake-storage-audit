"""Lake morphometry and the errors of the audit (r5, TGRS revision).

Tests whether shoreline development (Caizaguano and Jaramillo, 2025) and lake size explain the
per-lake errors found in the audit, and describes the range of the sample against global
reservoirs so that the empirical error model is not used outside it.

Morphometry comes from HydroLAKES v1.0 points (Messager et al., 2016): the PLD lake centroid is
linked to the HydroLAKES pour point that minimises a combined distance/area mismatch score.
Output: output/morphometry.json, output/morphometry_lakes.csv
"""
import json

import geopandas as gpd
import numpy as np
import pandas as pd
from scipy import stats

from common import OUT, SEED, WORK
from lib import nmad

HL = WORK / "hydrolakes/HydroLAKES_points_v10_shp/HydroLAKES_points_v10.shp"
MAX_KM = 50.0          # search radius around the PLD centroid
MAX_LOGR = np.log(2)   # area ratio PLD/HydroLAKES within a factor of 2

pairs = pd.read_csv(WORK / "pairs_F_q0_model.csv")
obs = pd.read_csv(WORK / "obs_D_F_q0.csv", usecols=["swot_lake_id", "p_lon", "p_lat", "e_h", "e_a_anom"])
lakes = pairs.groupby("swot_lake_id").agg(pld_area=("pld_area", "first"), n_pairs=("dS_ins", "size")).reset_index()
lakes = lakes.merge(obs.groupby("swot_lake_id")[["p_lon", "p_lat"]].first().reset_index(), on="swot_lake_id")

# --- link to HydroLAKES ---------------------------------------------------------------------
hl = gpd.read_file(HL, bbox=(-125, 24, -66, 50))
hl = hl[hl.Lake_area >= 0.05].copy()
xy = np.radians(hl[["Pour_lat", "Pour_long"]].to_numpy())
rows = []
for _, r in lakes.iterrows():
    lat, lon = np.radians(r.p_lat), np.radians(r.p_lon)
    d = 6371 * 2 * np.arcsin(np.sqrt(np.sin((xy[:, 0] - lat) / 2) ** 2 +
                                     np.cos(lat) * np.cos(xy[:, 0]) * np.sin((xy[:, 1] - lon) / 2) ** 2))
    logr = np.abs(np.log(r.pld_area / hl.Lake_area.to_numpy()))
    ok = (d <= MAX_KM) & (logr <= MAX_LOGR)
    if not ok.any():
        rows.append({"swot_lake_id": r.swot_lake_id}); continue
    score = np.where(ok, logr / MAX_LOGR + d / MAX_KM, np.inf)
    i = int(np.argmin(score))
    h = hl.iloc[i]
    rows.append({"swot_lake_id": r.swot_lake_id, "hylak_id": int(h.Hylak_id), "hl_area": h.Lake_area,
                 "dist_km": d[i], "area_ratio": r.pld_area / h.Lake_area, "sdi": h.Shore_dev,
                 "depth_avg": h.Depth_avg, "lake_type": int(h.Lake_type), "grand_id": int(h.Grand_id)})
link = pd.DataFrame(rows)
lakes = lakes.merge(link, on="swot_lake_id", how="left")
dup = lakes.hylak_id.dropna().duplicated(keep=False)
lakes.loc[lakes.hylak_id.isin(lakes.hylak_id.dropna()[dup]), ["sdi", "depth_avg"]] = np.nan  # ambiguous links

# --- per-lake error measures ----------------------------------------------------------------
eh = obs.groupby("swot_lake_id").e_h.apply(lambda x: nmad(x.dropna()) if x.notna().sum() >= 10 else np.nan)
ea = obs.groupby("swot_lake_id").e_a_anom.apply(lambda x: nmad(x.dropna()) if x.notna().sum() >= 10 else np.nan)
z = (pairs.dS_prod - pairs.dS_ins) / pairs.sig_prod
cov = (z.abs() <= 1).groupby(pairs.swot_lake_id).mean()


def nrmse(est):
    e = pairs[est] - pairs.dS_ins
    return (e.pow(2).groupby(pairs.swot_lake_id).mean() ** 0.5) / pairs.dS_ins.groupby(pairs.swot_lake_id).std()


per = pd.DataFrame({"wse_nmad": eh, "area_nmad": ea, "cov_model": cov,
                    "nrmse_prod": nrmse("dS_prod"), "nrmse_trap": nrmse("dS_trap"),
                    "nrmse_shyp": nrmse("dS_shyp")}).reset_index().rename(columns={"index": "swot_lake_id"})
lakes = lakes.merge(per, on="swot_lake_id", how="left")
lakes["ratio_prod_trap"] = lakes.nrmse_prod / lakes.nrmse_trap
lakes.to_csv(OUT / "morphometry_lakes.csv", index=False)

# --- statistics -----------------------------------------------------------------------------
m = lakes.dropna(subset=["sdi"])
res = {"n_lakes": int(len(lakes)), "n_linked": int(len(m)),
       "link_dist_km_median": float(m.dist_km.median()), "link_area_ratio_median": float(m.area_ratio.median()),
       "sample": {"sdi_p5_p50_p95": m.sdi.quantile([.05, .5, .95]).round(2).tolist(),
                  "area_p5_p50_p95": lakes.pld_area.quantile([.05, .5, .95]).round(2).tolist(),
                  "depth_p5_p50_p95": m.depth_avg.quantile([.05, .5, .95]).round(1).tolist()}}


def spear(x, y, d):
    d = d[[x, y]].dropna()
    rho, p = stats.spearmanr(d[x], d[y])
    return {"n": int(len(d)), "rho": round(float(rho), 3), "p": float(p)}


def partial(x, y, ctl, d):
    """Spearman partial correlation of x and y given ctl (rank residuals)."""
    d = d[[x, y, ctl]].dropna()
    rk = d.rank()
    rx = rk[x] - np.polyval(np.polyfit(rk[ctl], rk[x], 1), rk[ctl])
    ry = rk[y] - np.polyval(np.polyfit(rk[ctl], rk[y], 1), rk[ctl])
    r, p = stats.pearsonr(rx, ry)
    return {"n": int(len(d)), "rho": round(float(r), 3), "p": float(p)}


m = m.assign(log_area=np.log10(m.pld_area))
res["spearman"] = {f"{x}_vs_{y}": spear(x, y, m) for x in ("sdi", "log_area")
                   for y in ("wse_nmad", "area_nmad", "nrmse_prod", "nrmse_trap", "ratio_prod_trap", "cov_model")}
res["partial_sdi_given_area"] = {y: partial("sdi", y, "log_area", m)
                                 for y in ("wse_nmad", "area_nmad", "nrmse_prod", "ratio_prod_trap", "cov_model")}
# terciles of SDI: WSE error and model coverage
m["sdi_cls"] = pd.qcut(m.sdi, 3, labels=["low", "mid", "high"])
res["by_sdi_tercile"] = {str(k): {"n": int(len(g)), "sdi_range": [round(float(g.sdi.min()), 2), round(float(g.sdi.max()), 2)],
                                  "wse_nmad_median_cm": round(100 * float(g.wse_nmad.median()), 1),
                                  "cov_model_median": round(float(g.cov_model.median()), 3),
                                  "nrmse_prod_median": round(float(g.nrmse_prod.median()), 3)}
                         for k, g in m.groupby("sdi_cls", observed=True)}

# --- the sample against global reservoirs and lakes ------------------------------------------
glob = gpd.read_file(HL, ignore_geometry=True, columns=["Lake_type", "Lake_area", "Shore_dev"])
ref = {"global_reservoirs_ge_0p1km2": glob[(glob.Lake_type == 2) & (glob.Lake_area >= 0.1)],
       "global_lakes_ge_0p1km2": glob[glob.Lake_area >= 0.1]}
lo_s, hi_s = m.sdi.quantile([.05, .95]); lo_a, hi_a = lakes.pld_area.quantile([.05, .95])
res["coverage_of_global"] = {k: {"n": int(len(g)),
                                 "sdi_p5_p50_p95": g.Shore_dev.quantile([.05, .5, .95]).round(2).tolist(),
                                 "area_p5_p50_p95": g.Lake_area.quantile([.05, .5, .95]).round(2).tolist(),
                                 "frac_within_sample_range": round(float(((g.Shore_dev.between(lo_s, hi_s)) &
                                                                          (g.Lake_area.between(lo_a, hi_a))).mean()), 3)}
                             for k, g in ref.items()}
json.dump(res, open(OUT / "morphometry.json", "w"), indent=1)
print(json.dumps(res, indent=1))

# --- coverage of the empirical model by lake size (pairs pooled) ------------------------------
cls = pd.cut(pairs.pld_area, [0, 1, 10, 100, 1e4], labels=["<1", "1-10", "10-100", ">100"])
zz = z.abs()
res["cov_model_by_size"] = {str(k): {"lakes": int(pairs.swot_lake_id[cls == k].nunique()), "pairs": int((cls == k).sum()),
                                     "within_1sigma": round(float((zz[cls == k] <= 1).mean()), 3),
                                     "within_1p96sigma": round(float((zz[cls == k] <= 1.96).mean()), 3),
                                     "k_nmad": round(float(nmad(((pairs.dS_prod - pairs.dS_ins) / pairs.sig_prod)[cls == k])), 2)}
                            for k in cls.cat.categories}
json.dump(res, open(OUT / "morphometry.json", "w"), indent=1)
print(json.dumps(res["cov_model_by_size"], indent=1))

# --- error components by lake size (explains the coverage pattern) --------------------------
oc = pd.read_csv(WORK / "obs_D_F_q0.csv", usecols=["e_h", "e_a_anom", "p_ref_area"])
ocls = pd.cut(oc.p_ref_area, [0, 1, 10, 100, 1e4], labels=["<1", "1-10", "10-100", ">100"])
res["components_by_size"] = {str(k): {"wse_nmad_cm": round(100 * float(nmad(oc.e_h[ocls == k].dropna())), 1),
                                      "level_change_nmad_cm": round(100 * float(nmad((pairs.dh_swot - pairs.dh_g)[cls == k].dropna())), 1),
                                      "area_var_share_median": round(float((pairs.sig_prod_area ** 2 / pairs.sig_prod ** 2)[cls == k].median()), 2)}
                             for k in cls.cat.categories}
json.dump(res, open(OUT / "morphometry.json", "w"), indent=1)
