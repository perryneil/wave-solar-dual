"""Rebuild every figure of the solar-wave complementarity manuscript (MTSJ rev3).

Runs the whole screening from the input files, then draws Figures 1-7.

Usage (from a terminal):
    python make_all_figures.py                      # inputs in this script's folder
    python make_all_figures.py --data "/path/to/Maalon Fernandez Fernandez"
    python make_all_figures.py --format png         # PNG instead of TIFF

Inputs (in the --data folder):
    DIB_SupplementaryMaterial_18JUL2022.xlsx                 Castro, Pascasio & Ocon (2022), Data in Brief
    POWER_Regional_Climatology_2001_2020.csv                 NASA POWER, 4.5-12.5 N
    POWER_Regional_Climatology_2001_2020 (1).csv             NASA POWER, 12.5-21 N

Outputs (in --out, default "figures_generated" inside --data):
    Fig1_maps, Fig2_profiles, Fig3_histogram, Fig4_hybrid, Fig5_sensitivity,
    Fig6_regions, Fig7_ghi_check   (400 dpi TIFF, or PNG)
    microgrid_screening_results.csv, region_ranking.csv, screening_summary.txt,
    power_vs_dib_scenarios.csv

Needs Python 3.9+ with numpy, pandas, matplotlib, openpyxl and global-land-mask.
"""
import argparse
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from global_land_mask import globe

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--data", default=str(Path(__file__).resolve().parent), help="folder holding the input files")
ap.add_argument("--out", default=None, help="output folder (default: <data>/figures_generated)")
ap.add_argument("--format", default="tif", choices=["tif", "png"], help="figure file format")
ap.add_argument("--draws", type=int, default=2000, help="Monte Carlo draws per microgrid")
args = ap.parse_args()
DATA = Path(args.data)
OUT = Path(args.out) if args.out else DATA / "figures_generated"
OUT.mkdir(parents=True, exist_ok=True)
XLSX = DATA / "DIB_SupplementaryMaterial_18JUL2022.xlsx"
POWER_FILES = [DATA / "POWER_Regional_Climatology_2001_2020.csv", DATA / "POWER_Regional_Climatology_2001_2020 (1).csv"]
for f in [XLSX, *POWER_FILES]:
    if not f.exists():
        raise SystemExit(f"Missing input file: {f}")

MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
MID_DOY = np.array([15, 46, 74, 105, 135, 166, 196, 227, 258, 288, 319, 349], float)
RCRIT = -0.497                     # one-sided p < 0.05 for n = 12
RNG = np.random.default_rng(20261122)

# ====================================================================== 1. data
print("Reading inputs ...")
mg = pd.read_excel(XLSX, "S3 - Microgrids")
mg.columns = ["id", "lat", "lon", "island", "prov", "region", "exist", "cid", "i1", "i2", "i3"]
ghi = pd.read_excel(XLSX, "S9 - GHI", header=1).set_index("Microgrid ID")[MONTHS]
wsp = pd.read_excel(XLSX, "S10 - Wind Speed", header=1).set_index("Microgrid ID")[MONTHS]
mg = mg.set_index("id").loc[ghi.index]

mg["region_clean"] = mg["region"].replace({"Sorsogon": "Bicol (Region V)", "Central Luzon": "Central Luzon (Region III)",
                                           "Ilocos Region": "Ilocos (Region I)"})
SHORT = {"MIMAROPA (Region IV-B)": "MIMAROPA", "Bangsamoro Autonomous Region in Muslim Mindanao (BARMM)": "BARMM",
         "Eastern Visayas (Region VIII)": "Eastern Visayas", "Central Visayas (Region VII)": "Central Visayas",
         "Bicol (Region V)": "Bicol", "Western Visayas (Region VI)": "Western Visayas", "CARAGA (Region XIII)": "CARAGA",
         "Zamboanga Peninsula (Region IX)": "Zamboanga Peninsula", "CALABARZON (Region IV-A)": "CALABARZON",
         "Cagayan Valley (Region II)": "Cagayan Valley", "Davao (Region XI)": "Davao",
         "Central Luzon (Region III)": "Central Luzon", "Ilocos (Region I)": "Ilocos",
         "Northern Mindanao (Region X)": "Northern Mindanao"}
mg["reg"] = mg["region_clean"].map(SHORT)
mg["loc_flag"] = mg.index.isin([20, 142, 432])      # coordinates outside the labelled province


# ====================================================================== 2. exposure classes
def rule_a(r):
    """Province-and-longitude rule (sensitivity test)."""
    if r.reg in ("CARAGA", "Cagayan Valley", "Davao"):
        return "Pacific"
    if r.reg == "Bicol" and r.lon >= 124.0:
        return "Pacific"
    if r.prov in ("Eastern Samar", "Northern Samar", "Samar") and r.lon >= 125.0:
        return "Pacific"
    if r.prov == "Quezon" and r.lon >= 122.0:
        return "Pacific"
    if r.reg in ("Ilocos", "Central Luzon"):
        return "West"
    if r.prov == "Palawan" and r.lon < 117.2 + 0.857 * (r.lat - 8.4) - 0.05:
        return "West"
    if r.prov == "Antique" and r.lon < 121.95:
        return "West"
    return "Sheltered"


def fetch_km(lat0, lon0, bearings, max_km=1500.0, step_km=2.0):
    """Open-water distance from the island shore along each bearing (GLOBE 30-arc-second land mask)."""
    dist = np.arange(0.0, max_km + step_km, step_km)
    out = []
    for b in np.deg2rad(bearings):
        dlat = dist * np.cos(b) / 111.0
        dlon = dist * np.sin(b) / (111.0 * np.cos(np.deg2rad(lat0)))
        land = globe.is_land(lat0 + dlat, ((lon0 + dlon + 180) % 360) - 180)
        water = np.where(~land)[0]
        if len(water) == 0:
            out.append(0.0); continue
        i0 = water[0]
        hit = np.where(land[i0:])[0]
        out.append(max_km - dist[i0] if len(hit) == 0 else dist[i0 + hit[0]] - dist[i0])
    return np.array(out)


def rule_b(fe, fw, thr):
    if fe >= thr and fe >= fw:
        return "Pacific"
    if fw >= thr:
        return "West"
    return "Sheltered"


print("Classifying exposure by open-water fetch (about a minute) ...")
mg["class_A"] = mg.apply(rule_a, axis=1)
E_BEAR, W_BEAR = np.arange(30, 121, 5), np.arange(210, 301, 5)
mg["fetch_E"] = [np.median(fetch_km(r.lat, r.lon, E_BEAR)) for r in mg.itertuples()]
mg["fetch_W"] = [np.median(fetch_km(r.lat, r.lon, W_BEAR)) for r in mg.itertuples()]
for thr in (500, 800, 1200):
    mg[f"class_B{thr}"] = [rule_b(a, b, thr) for a, b in zip(mg.fetch_E, mg.fetch_W)]
PRIMARY = "class_B800"

# ====================================================================== 3. wave profiles and scenarios
BASE = {"Pacific": np.array([18, 16, 13, 9, 7, 5, 6, 8, 10, 12, 14, 18], float),
        "West": np.array([3, 3, 4, 5, 8, 11, 14, 14, 12, 8, 5, 4], float),
        "Sheltered": np.array([5, 4, 3, 3, 3, 4, 5, 5, 4, 3, 4, 5], float)}
# Pacaldo et al. (2022) Cuyo means: DJF 4.05, JJA 0.34 kW/m, linear transitions (illustrative)
CUYO = np.array([4.30, 3.80, 2.90, 1.95, 1.00, 0.34, 0.34, 0.34, 1.25, 2.15, 3.10, 4.05])


def amp(p, f):
    m = p.mean()
    return np.maximum(m + f * (p - m), 0.05 * m)


rel = lambda p: (p.max() - p.min()) / p.mean()
CUYO_F = rel(BASE["Sheltered"]) / rel(CUYO)
SCEN = {
    "S0 Central": lambda c: BASE[c],
    "S1 Scale x0.7": lambda c: 0.7 * BASE[c],
    "S2 Scale x1.3": lambda c: 1.3 * BASE[c],
    "S3 Phase -1 month": lambda c: np.roll(BASE[c], -1),
    "S4 Phase +1 month": lambda c: np.roll(BASE[c], 1),
    "S5 Seasonal amplitude x0.5": lambda c: amp(BASE[c], 0.5),
    "S6 Seasonal amplitude x1.5": lambda c: amp(BASE[c], 1.5),
    "S7 Sheltered = Cuyo shape": lambda c: CUYO if c == "Sheltered" else BASE[c],
    "S8 Sheltered = Cuyo timing, central amplitude": lambda c: amp(CUYO, CUYO_F) if c == "Sheltered" else BASE[c],
}


# ====================================================================== 4. metrics
def circ(a, b):
    dd = abs(a - b) % 365.0
    return min(dd, 365.0 - dd)


def kappa(s, w):
    sn, wn = s / s.mean(), w / w.mean()
    kt = 0.5 * (circ(MID_DOY[np.argmin(sn)], MID_DOY[np.argmin(wn)]) / 182.5
                + circ(MID_DOY[np.argmax(sn)], MID_DOY[np.argmax(wn)]) / 182.5)
    ka = float(np.clip(1 - abs((sn.max() - sn.min()) - (wn.max() - wn.min())), 0, 1))
    return kt, ka


def hybrid(s, w, ws):
    h = ws * s / s.mean() + (1 - ws) * w / w.mean()
    return h.std() / h.mean(), h.mean() / h.min()


S = ghi.to_numpy() * 1000.0
WPD = 0.5 * 1.225 * wsp.to_numpy() ** 3
WEIGHTS = (0.8, 0.6, 0.5, 0.4, 0.2)


def run(classcol, scen):
    rows = []
    for k, (mid, r) in enumerate(mg.iterrows()):
        s, w = S[k], SCEN[scen](r[classcol])
        kt, ka = kappa(s, w)
        row = dict(id=mid, cls=r[classcol], rho=np.corrcoef(s, w)[0, 1],
                   rho_sp=pd.Series(s).rank().corr(pd.Series(w).rank()), kt=kt, ka=ka)
        for x in WEIGHTS:
            row[f"cv_{int(x * 100)}"], row[f"of_{int(x * 100)}"] = hybrid(s, w, x)
        rows.append(row)
    out = pd.DataFrame(rows).set_index("id")
    out["ksw"] = out.kt * out.ka
    return out


print("Computing complementarity for all scenarios ...")
res = {("B800", sc): run(PRIMARY, sc) for sc in SCEN}
for cc in ("class_A", "class_B500", "class_B1200"):
    res[(cc.replace("class_", ""), "S0 Central")] = run(cc, "S0 Central")
cen = res[("B800", "S0 Central")]
cen["cv_solar"] = S.std(1) / S.mean(1)
cen["of_solar"] = S.mean(1) / S.min(1)
cen["cv_wind"] = WPD.std(1) / WPD.mean(1)
cen["cv_wave"] = [BASE[c].std() / BASE[c].mean() for c in cen.cls]
cen["of_wave"] = [BASE[c].mean() / BASE[c].min() for c in cen.cls]

print(f"Monte Carlo perturbation ({args.draws} draws per microgrid) ...")
p_neg, p_sig = [], []
for k, (mid, r) in enumerate(mg.iterrows()):
    base = BASE[r[PRIMARY]]
    shifts = RNG.choice([-1, 0, 1], size=args.draws, p=[0.25, 0.5, 0.25])
    fa = RNG.uniform(0.5, 1.5, args.draws)
    noise = np.exp(RNG.normal(0, 0.25, (args.draws, 12)))
    s = S[k] - S[k].mean()
    rs = np.empty(args.draws)
    for j in range(args.draws):
        w = amp(np.roll(base, shifts[j]), fa[j]) * noise[j]
        wc = w - w.mean()
        rs[j] = (s @ wc) / np.sqrt((s @ s) * (wc @ wc))
    p_neg.append((rs < 0).mean()); p_sig.append((rs <= RCRIT).mean())
cen["p_neg"], cen["p_sig"] = p_neg, p_sig

d = mg.join(cen, rsuffix="_r")
d.to_csv(OUT / "microgrid_screening_results.csv")


def summ(dd):
    g = dd.groupby("cls")
    t = pd.DataFrame({"n": g.size(), "mean_rho": g.rho.mean(), "med_rho": g.rho.median(),
                      "frac_neg": g.rho.apply(lambda x: (x < 0).mean()),
                      "frac_sig": g.rho.apply(lambda x: (x <= RCRIT).mean()),
                      "kt": g.kt.mean(), "ka": g.ka.mean(), "ksw": g.ksw.mean(),
                      "med_cv50": g.cv_50.median(), "med_of50": g.of_50.median()})
    a = pd.DataFrame({"n": [len(dd)], "mean_rho": [dd.rho.mean()], "med_rho": [dd.rho.median()],
                      "frac_neg": [(dd.rho < 0).mean()], "frac_sig": [(dd.rho <= RCRIT).mean()],
                      "kt": [dd.kt.mean()], "ka": [dd.ka.mean()], "ksw": [dd.ksw.mean()],
                      "med_cv50": [dd.cv_50.median()], "med_of50": [dd.of_50.median()]}, index=["All"])
    return pd.concat([t.reindex(["Pacific", "West", "Sheltered"]), a])


sm = {" | ".join(k): summ(v).to_dict(orient="index") for k, v in res.items()}
with open(OUT / "screening_summary.txt", "w") as f:
    for k, v in res.items():
        f.write(f"\n=== classification {k[0]} | {k[1]}\n{summ(v).round(3).to_string()}\n")
reg = d[~d.loc_flag].groupby("reg").agg(n=("rho", "size"), mean_rho=("rho", "mean"), sd=("rho", "std"),
                                         p_neg=("p_neg", "mean")).sort_values("mean_rho")
reg.to_csv(OUT / "region_ranking.csv")

# ====================================================================== 5. figure style
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 8, "legend.frameon": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
                     "axes.titlelocation": "left", "xtick.direction": "out", "ytick.direction": "out",
                     "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42})
CLS = ["Pacific", "West", "Sheltered"]
COL = {"Pacific": "#2a78d6", "West": "#eb6834", "Sheltered": "#1baf7a"}
MK = {"Pacific": "o", "West": "s", "Sheltered": "^"}
INK, INK2, GRID, LAND = "#0b0b0b", "#52514e", "#e4e3df", "#ecebe7"
SOLAR, WAVE = "#eb6834", "#2a78d6"
DIV = LinearSegmentedColormap.from_list("div", ["#104281", "#3987e5", "#9ec5f4", "#f0efec", "#f4b5b4", "#e34948", "#9b1c1c"])
SEQ = LinearSegmentedColormap.from_list("seq", ["#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])


def save(fig, name):
    path = OUT / f"{name}.{args.format}"
    kw = {"pil_kwargs": {"compression": "tiff_lzw"}} if args.format == "tif" else {}
    fig.savefig(path, **kw)
    plt.close(fig)
    print("  wrote", path.name)


lon = np.linspace(116.5, 127.2, 700); lat = np.linspace(4.2, 21.3, 1100)
LG, LT = np.meshgrid(lon, lat); LM = globe.is_land(LT, LG)


def basemap(ax):
    ax.contourf(LG, LT, LM, levels=[0.5, 1.5], colors=[LAND], zorder=0)
    ax.contour(LG, LT, LM, levels=[0.5], colors=["#b9b8b2"], linewidths=0.3, zorder=1)
    ax.set_xlim(116.5, 127.2); ax.set_ylim(4.2, 21.3); ax.set_aspect(1 / np.cos(np.deg2rad(12)))
    ax.set_xticks([118, 122, 126]); ax.set_yticks([6, 10, 14, 18])
    ax.set_xticklabels([f"{x}°E" for x in [118, 122, 126]]); ax.set_yticklabels([f"{y}°N" for y in [6, 10, 14, 18]])


print("Drawing figures ...")
# ---------------------------------------------------------------- Figure 1: maps
fig, axs = plt.subplots(1, 3, figsize=(7.4, 4.2), constrained_layout=True)
ax = axs[0]; basemap(ax)
for c in CLS:
    s_ = d[d[PRIMARY] == c]
    ax.scatter(s_.lon, s_.lat, s=10, c=COL[c], marker=MK[c], edgecolor="white", linewidth=0.3, label=f"{c} (n = {len(s_)})", zorder=3)
ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.07), fontsize=7, handletextpad=0.2)
ax.set_title("(a) Exposure class (fetch rule, 800 km)", fontsize=8)
ax = axs[1]; basemap(ax)
o = d.sort_values("rho", ascending=False)
sc = ax.scatter(o.lon, o.lat, s=9, c=o.rho, cmap=DIV, norm=TwoSlopeNorm(0, -1, 1), edgecolor="white", linewidth=0.3, zorder=3)
cb = fig.colorbar(sc, ax=ax, orientation="horizontal", fraction=0.05, pad=0.02)
cb.set_ticks([-1, -0.5, 0, 0.5, 1]); cb.set_label("ρ (solar, wave), central scenario", fontsize=7); cb.ax.tick_params(labelsize=7)
ax.set_title("(b) Monthly correlation ρ", fontsize=8); ax.set_yticklabels([])
ax = axs[2]; basemap(ax)
o = d.sort_values("p_neg")
sc = ax.scatter(o.lon, o.lat, s=9, c=o.p_neg, cmap=SEQ, vmin=0.5, vmax=1, edgecolor="white", linewidth=0.3, zorder=3)
cb = fig.colorbar(sc, ax=ax, orientation="horizontal", fraction=0.05, pad=0.02)
cb.set_label("Share of perturbed profiles with ρ < 0", fontsize=7); cb.ax.tick_params(labelsize=7)
ax.set_title("(c) Robustness of the sign of ρ", fontsize=8); ax.set_yticklabels([])
save(fig, "Fig1_maps")

# ---------------------------------------------------------------- Figure 2: monthly profiles
gn = ghi.div(ghi.mean(axis=1), axis=0)
fig, axs = plt.subplots(1, 3, figsize=(7.4, 2.6), sharey=True, constrained_layout=True)
x = np.arange(12)
for ax, c in zip(axs, CLS):
    g = gn[d[PRIMARY] == c]
    ax.fill_between(x, g.quantile(0.1), g.quantile(0.9), color=SOLAR, alpha=0.18, lw=0)
    ax.plot(x, g.median(), color=SOLAR, lw=2, label="Solar GHI (median, 10–90%)")
    ax.plot(x, BASE[c] / BASE[c].mean(), color=WAVE, lw=2, marker="o", ms=3.5, label="Wave flux, central profile")
    if c == "Sheltered":
        ax.plot(x, CUYO / CUYO.mean(), color=WAVE, lw=1.4, ls="--", label="Wave flux, Cuyo-based (S7)")
    ax.axhline(1, color=GRID, lw=0.8, zorder=0)
    ax.set_xticks(x); ax.set_xticklabels([m[0] for m in MONTHS])
    ax.set_title(f"{c} (n = {len(g)})", fontsize=8)
    ax.grid(axis="y", color=GRID, lw=0.5); ax.set_axisbelow(True)
axs[0].set_ylabel("Value / annual mean")
h, l = axs[2].get_legend_handles_labels()
fig.legend(h, l, loc="outside lower center", ncol=3, fontsize=7)
save(fig, "Fig2_profiles")

# ---------------------------------------------------------------- Figure 3: histogram of rho
fig, ax = plt.subplots(figsize=(5.2, 2.8), constrained_layout=True)
bins = np.linspace(-1, 0.6, 33)
bottom = np.zeros(len(bins) - 1)
for c in ["Sheltered", "Pacific", "West"]:
    hh, _ = np.histogram(d[d[PRIMARY] == c].rho, bins)
    ax.bar(bins[:-1], hh, width=np.diff(bins) * 0.92, bottom=bottom, align="edge", color=COL[c],
           label=f"{c} (n = {(d[PRIMARY] == c).sum()})", edgecolor="white", linewidth=0.4)
    bottom += hh
ax.axvline(RCRIT, color=INK, lw=1, ls="--")
ax.text(-0.49, bottom.max() * 0.95, "one-sided p = 0.05\n(ρ = −0.497, n = 12)", fontsize=7, color=INK2, va="top")
ax.axvline(0, color=INK2, lw=0.6)
ax.set_xlabel("Pearson ρ between monthly GHI and wave power flux (central scenario)"); ax.set_ylabel("Microgrids")
ax.legend(fontsize=7, loc="upper right"); ax.grid(axis="y", color=GRID, lw=0.5); ax.set_axisbelow(True)
save(fig, "Fig3_histogram")

# ---------------------------------------------------------------- Figure 4: variability of mixes
fig, axs = plt.subplots(1, 2, figsize=(7.4, 2.9), constrained_layout=True)
lab = ["Solar", "Wave", "80:20", "60:40", "50:50", "40:60", "20:80"]
cv = [d.cv_solar, d.cv_wave, d.cv_80, d.cv_60, d.cv_50, d.cv_40, d.cv_20]
of = [d.of_solar, d.of_wave, d.of_80, d.of_60, d.of_50, d.of_40, d.of_20]
for ax, data, yl in ((axs[0], cv, "Coefficient of variation (monthly)"), (axs[1], of, "Seasonal oversizing factor  mean / min")):
    bp = ax.boxplot(data, widths=0.5, patch_artist=True, showfliers=False, medianprops=dict(color=INK, lw=1.2),
                    whiskerprops=dict(color=INK2, lw=0.7), capprops=dict(color=INK2, lw=0.7))
    for i, b in enumerate(bp["boxes"]):
        b.set_facecolor(SOLAR if i == 0 else WAVE if i == 1 else "#9ec5f4"); b.set_edgecolor(INK2); b.set_linewidth(0.6)
    ax.axhline(np.median(data[0]), color=SOLAR, lw=1, ls="--")
    ax.set_xticks(range(1, 8)); ax.set_xticklabels(lab); ax.set_ylabel(yl)
    ax.set_xlabel("Source, or solar : wave share")
    ax.grid(axis="y", color=GRID, lw=0.5); ax.set_axisbelow(True)
axs[0].set_title("(a) Month-to-month variability", fontsize=8)
axs[1].set_title("(b) Capacity multiple to meet a flat monthly demand", fontsize=8)
save(fig, "Fig4_hybrid")

# ---------------------------------------------------------------- Figure 5: sensitivity
rows = [("Central (S0)", "B800 | S0 Central"), ("Scale ×0.7 or ×1.3 (S1–S2)", "B800 | S1 Scale x0.7"),
        ("Phase −1 month (S3)", "B800 | S3 Phase -1 month"), ("Phase +1 month (S4)", "B800 | S4 Phase +1 month"),
        ("Seasonal swing ×0.5 (S5)", "B800 | S5 Seasonal amplitude x0.5"),
        ("Seasonal swing ×1.5 (S6)", "B800 | S6 Seasonal amplitude x1.5"),
        ("Sheltered = Cuyo shape (S7)", "B800 | S7 Sheltered = Cuyo shape"),
        ("Sheltered = Cuyo timing, central swing (S8)", "B800 | S8 Sheltered = Cuyo timing, central amplitude"),
        ("Classes: province-and-longitude rule", "A | S0 Central"), ("Classes: fetch ≥ 500 km", "B500 | S0 Central"),
        ("Classes: fetch ≥ 1200 km", "B1200 | S0 Central")]
fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.5), sharey=True, constrained_layout=True)
y = np.arange(len(rows))[::-1]
off = {"Pacific": 0.22, "Sheltered": 0, "West": -0.22}
for c in CLS:
    axs[0].scatter([sm[k][c]["mean_rho"] for _, k in rows], y + off[c], s=22, color=COL[c], marker=MK[c], edgecolor="white", lw=0.5, label=c, zorder=3)
    axs[1].scatter([sm[k][c]["med_cv50"] for _, k in rows], y + off[c], s=22, color=COL[c], marker=MK[c], edgecolor="white", lw=0.5, zorder=3)
solar_cv = float(np.median(d.cv_solar))
axs[0].axvline(0, color=INK2, lw=0.6); axs[0].axvline(RCRIT, color=INK2, lw=0.6, ls="--")
axs[1].axvline(solar_cv, color=SOLAR, lw=1, ls="--")
axs[1].text(solar_cv + 0.004, 1.0, f"solar alone\n(median {solar_cv:.3f})", transform=axs[1].get_xaxis_transform(), fontsize=7, color=INK2, va="bottom")
axs[0].set_yticks(y); axs[0].set_yticklabels([r[0] for r in rows])
axs[0].set_xlabel("Class mean ρ (solar, wave)"); axs[1].set_xlabel("Class median CV, 50:50 normalised mix")
for ax in axs:
    ax.grid(axis="x", color=GRID, lw=0.5); ax.set_axisbelow(True)
    for yy in y:
        ax.axhline(yy, color=GRID, lw=0.3, zorder=0)
axs[0].legend(fontsize=7, loc="lower left", ncol=3, bbox_to_anchor=(0, 1.0))
save(fig, "Fig5_sensitivity")

# ---------------------------------------------------------------- Figure 6: regions
dd = d[~d.loc_flag]
r_ = reg.sort_values("mean_rho", ascending=False)
q1 = dd.groupby("reg").rho.quantile(0.25).reindex(r_.index)
q3 = dd.groupby("reg").rho.quantile(0.75).reindex(r_.index)
med = dd.groupby("reg").rho.median().reindex(r_.index)
fig, ax = plt.subplots(figsize=(5.6, 3.6), constrained_layout=True)
yy = np.arange(len(r_))
ax.barh(yy, r_.mean_rho, color=["#86b6ef" if n < 10 else "#2a78d6" for n in r_.n], height=0.62, edgecolor="white")
ax.hlines(yy, q1, q3, color=INK, lw=1.0); ax.scatter(med, yy, s=10, color=INK, zorder=3)
ax.set_yticks(yy); ax.set_yticklabels([f"{i} (n = {n})" + (" †" if n < 10 else "") for i, n in zip(r_.index, r_.n)])
ax.axvline(RCRIT, color=INK2, lw=0.6, ls="--")
ax.set_xlabel("ρ (solar, wave), central scenario\nbar = mean, line = interquartile range, dot = median")
ax.grid(axis="x", color=GRID, lw=0.5); ax.set_axisbelow(True); ax.invert_xaxis()
ax.text(0.99, 0.02, "† n < 10: indicative only", transform=ax.transAxes, fontsize=7, color=INK2, ha="right")
save(fig, "Fig6_regions")

# ---------------------------------------------------------------- Figure 7: DIB vs NASA POWER GHI
M_UP = [m.upper() for m in MONTHS]
pw = pd.concat([pd.read_csv(f, skiprows=11) for f in POWER_FILES]).drop_duplicates(["LAT", "LON"]).reset_index(drop=True)
la, lo = pw.LAT.to_numpy(), pw.LON.to_numpy()
idx = [np.argmin((la - a) ** 2 + ((lo - b) * np.cos(np.deg2rad(a))) ** 2) for a, b in zip(d.lat, d.lon)]
P = pw.loc[idx, M_UP].to_numpy()           # kWh/m2/day
D = ghi.loc[d.index].to_numpy() * 24.0     # kW/m2 (24-h mean) -> kWh/m2/day
Dn, Pn = D / D.mean(1, keepdims=True), P / P.mean(1, keepdims=True)
cls = d[PRIMARY].to_numpy()
prow = []
for scen in ["S0 Central", "S3 Phase -1 month", "S4 Phase +1 month", "S7 Sheltered = Cuyo shape",
             "S8 Sheltered = Cuyo timing, central amplitude"]:
    for name, G in (("DIB", D), ("POWER", P)):
        rho = np.array([np.corrcoef(G[k], SCEN[scen](cls[k]))[0, 1] for k in range(len(G))])
        cvm = np.array([hybrid(G[k], SCEN[scen](cls[k]), 0.5)[0] for k in range(len(G))])
        rw = {"scenario": scen, "GHI": name, "all_mean_rho": rho.mean(), "all_frac_neg": (rho < 0).mean(),
              "all_frac_sig": (rho <= RCRIT).mean(), "all_med_cv50": np.median(cvm)}
        for c in CLS:
            m = cls == c
            rw[c + "_rho"] = rho[m].mean(); rw[c + "_sig"] = (rho[m] <= RCRIT).mean()
        prow.append(rw)
        if scen == "S0 Central":
            d[f"rho_{name}"] = rho
pd.DataFrame(prow).round(3).to_csv(OUT / "power_vs_dib_scenarios.csv", index=False)

fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9), constrained_layout=True)
ax = axs[0]
for G, labl, c, ls in ((Dn, "DIB (Castro et al., 2022)", "#52514e", "-"), (Pn, "NASA POWER 2001–2025", "#2a78d6", "--")):
    ax.fill_between(x, np.percentile(G, 10, 0), np.percentile(G, 90, 0), color=c, alpha=0.15, lw=0)
    ax.plot(x, G.mean(0), color=c, lw=1.8, ls=ls, marker="o", ms=3, label=labl)
ax.axhline(1, color="#c8c7c2", lw=0.8, zorder=0)
ax.set_xticks(x); ax.set_xticklabels([m[0] for m in MONTHS]); ax.set_ylabel("GHI / annual mean")
ax.set_title("DIB dips deeper in Jan, peaks in May")
ax.legend(loc="lower center")
ax.text(-0.18, 1.02, "a", transform=ax.transAxes, fontweight="bold", fontsize=10)
ax = axs[1]
for c in ["Sheltered", "Pacific", "West"]:
    m = cls == c
    ax.scatter(d.rho_DIB[m], d.rho_POWER[m], s=10, color=COL[c], marker=MK[c], edgecolor="white", lw=0.3,
               label=f"{c} (n = {m.sum()})", zorder=3)
ax.plot([-1.05, 0.65], [-1.05, 0.65], color="#6B6B6B", lw=0.8, ls=":", zorder=1)
ax.axhline(RCRIT, color="#6B6B6B", lw=0.6, ls="--"); ax.axvline(RCRIT, color="#6B6B6B", lw=0.6, ls="--")
ax.set_xlabel("ρ with DIB GHI"); ax.set_ylabel("ρ with NASA POWER GHI")
ax.set_xlim(-1.05, 0.65); ax.set_ylim(-1.05, 0.65)
ax.set_title("Complementarity holds with POWER GHI")
ax.legend(loc="upper left", handletextpad=0.2)
ax.text(-0.18, 1.02, "b", transform=ax.transAxes, fontweight="bold", fontsize=10)
save(fig, "Fig7_ghi_check")

# ---------------------------------------------------------------- key numbers
c0 = summ(cen)
print("\nKey numbers (central scenario, DIB GHI):")
print(f"  mean rho {cen.rho.mean():.3f}; negative at {(cen.rho < 0).sum()} of {len(cen)}; "
      f"significant at {(cen.rho <= RCRIT).mean():.1%}")
print(f"  median CV solar {cen.cv_solar.median():.3f}, 50:50 mix {cen.cv_50.median():.3f}")
print("  class counts:", d[PRIMARY].value_counts().to_dict())
print(f"\nDone. Files are in: {OUT}")
