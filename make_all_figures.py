"""Rebuild every figure and key number of the solar-wave complementarity manuscript (MTSJ rev4).

Runs the whole screening from the input files, then draws Figures 1-10 and writes
key_numbers.json, which holds every result quoted in the manuscript.

Usage (from a terminal):
    python make_all_figures.py                      # inputs in this script's folder
    python make_all_figures.py --data "/path/to/input/folder"
    python make_all_figures.py --format png         # PNG instead of TIFF

Inputs (in the --data folder):
    DIB_SupplementaryMaterial_18JUL2022.xlsx                 Castro, Pascasio & Ocon (2022), Data in Brief
    POWER_Regional_Climatology_2001_2020.csv                 NASA POWER, 4.5-12.5 N
    POWER_Regional_Climatology_2001_2020 (1).csv             NASA POWER, 12.5-21 N

Outputs (in --out, default "figures_generated" inside --data):
    Fig01_concept, Fig02_maps, Fig03_profiles, Fig04_examples, Fig05_histogram,
    Fig06_hybrid, Fig07_sensitivity, Fig08_regions, Fig09_ghi_check, Fig10_summary
    (400 dpi TIFF, or PNG)
    microgrid_screening_results.csv, region_ranking.csv, screening_summary.txt,
    power_vs_dib_scenarios.csv, key_numbers.json

Needs Python 3.9+ with numpy, pandas, matplotlib, openpyxl and global-land-mask.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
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
KEY = {}                           # every number quoted in the manuscript, written to key_numbers.json

# ====================================================================== 1. data
print("Reading inputs ...")
mg = pd.read_excel(XLSX, "S3 - Microgrids")
mg.columns = ["id", "lat", "lon", "island", "prov", "region", "exist", "cid", "i1", "i2", "i3"]
ghi = pd.read_excel(XLSX, "S9 - GHI", header=1).set_index("Microgrid ID")[MONTHS]
wsp = pd.read_excel(XLSX, "S10 - Wind Speed", header=1).set_index("Microgrid ID")[MONTHS]
mg = mg.set_index("id").loc[ghi.index]
mg.index.name = "id"                       # same column name in every pandas version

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
KEY["n_microgrids"] = int(len(mg))
KEY["n_distinct_ghi_profiles"] = int(ghi.drop_duplicates().shape[0])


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
KEY["class_counts"] = {thr: mg[f"class_B{thr}"].value_counts().to_dict() for thr in (500, 800, 1200)}
KEY["class_counts"]["A"] = mg["class_A"].value_counts().to_dict()
KEY["agree_A_B800"] = int((mg.class_A == mg[PRIMARY]).sum())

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
KEY["wave_annual_mean"] = {c: round(float(BASE[c].mean()), 2) for c in BASE}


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

# ---- key numbers of the central scenario
KEY["scenario_summary"] = sm
KEY["solar_min_month_counts"] = ghi.idxmin(axis=1).value_counts().to_dict()
KEY["solar_max_in_Mar_May"] = int(ghi.idxmax(axis=1).isin(["Mar", "Apr", "May"]).sum())
KEY["rho"] = {"mean": cen.rho.mean(), "sd": cen.rho.std(), "q25": cen.rho.quantile(0.25), "q75": cen.rho.quantile(0.75),
              "n_neg": int((cen.rho < 0).sum()), "n_sig": int((cen.rho <= RCRIT).sum()),
              "spearman_mean": cen.rho_sp.mean(), "spearman_frac_neg": (cen.rho_sp < 0).mean()}
KEY["mix"] = {"solar": {"med_cv": cen.cv_solar.median(), "med_of": cen.of_solar.median()},
              "wave": {"med_cv": cen.cv_wave.median(), "med_of": cen.of_wave.median()}}
for x in (80, 60, 50, 40, 20):
    KEY["mix"][f"{x}:{100 - x}"] = {"med_cv": cen[f"cv_{x}"].median(), "med_of": cen[f"of_{x}"].median(),
                                    "frac_steadier_than_solar": (cen[f"cv_{x}"] < cen.cv_solar).mean()}
KEY["mix_by_class"] = {c: {"med_cv_solar": d[d[PRIMARY] == c].cv_solar.median(),
                           "med_cv50": d[d[PRIMARY] == c].cv_50.median(),
                           "med_of_solar": d[d[PRIMARY] == c].of_solar.median(),
                           "med_of50": d[d[PRIMARY] == c].of_50.median(),
                           "frac_steadier_than_solar": (d[d[PRIMARY] == c].cv_50 < d[d[PRIMARY] == c].cv_solar).mean()}
                       for c in BASE}
three = [((S[k] / S[k].mean() + WPD[k] / WPD[k].mean() + BASE[c] / BASE[c].mean()) / 3) for k, c in enumerate(cen.cls)]
KEY["wind"] = {"med_cv": cen.cv_wind.median(),
               "med_rho_with_solar": float(np.median([np.corrcoef(S[k], WPD[k])[0, 1] for k in range(len(S))])),
               "med_cv_three_way_mix": float(np.median([h.std() / h.mean() for h in three]))}
KEY["monte_carlo"] = {"mean_p_neg": d.p_neg.mean(), "frac_robust_all": (d.p_neg >= 0.9).mean(), "mean_p_sig": d.p_sig.mean(),
                      "frac_robust_by_class": {c: (d[d[PRIMARY] == c].p_neg >= 0.9).mean() for c in BASE}}
KEY["regions"] = reg.round(3).to_dict(orient="index")
for scen in ("S7 Sheltered = Cuyo shape", "S8 Sheltered = Cuyo timing, central amplitude", "S4 Phase +1 month"):
    r_ = res[("B800", scen)]
    KEY[f"{scen} | details"] = {"sheltered_med_cv50": r_[r_.cls == "Sheltered"].cv_50.median(),
                               "sheltered_mean_kt": r_[r_.cls == "Sheltered"].kt.mean(),
                               "pacific_frac_pos": (r_[r_.cls == "Pacific"].rho > 0).mean()}

# ====================================================================== 5. figure style
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 8, "legend.frameon": False,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6,
                     "axes.titlelocation": "left", "axes.titleweight": "normal", "xtick.direction": "out",
                     "ytick.direction": "out", "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42})
CLS = ["Pacific", "West", "Sheltered"]
LABEL = {"Pacific": "Pacific-facing", "West": "West-facing", "Sheltered": "Sheltered"}
COL = {"Pacific": "#2a78d6", "West": "#eb6834", "Sheltered": "#1baf7a"}
MK = {"Pacific": "o", "West": "s", "Sheltered": "^"}
INK, INK2, GRID, LAND = "#0b0b0b", "#52514e", "#e4e3df", "#ecebe7"
SOLAR, WAVE, MIX = "#c2410c", "#1c5cab", "#0b0b0b"
DIV = LinearSegmentedColormap.from_list("div", ["#104281", "#3987e5", "#9ec5f4", "#f0efec", "#f4b5b4", "#e34948", "#9b1c1c"])
SEQ = LinearSegmentedColormap.from_list("seq", ["#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])
W_FULL = 6.5                       # inches: full text width of a US Letter page with 1-inch margins
x = np.arange(12)


def save(fig, name):
    path = OUT / f"{name}.{args.format}"
    kw = {"pil_kwargs": {"compression": "tiff_lzw"}} if args.format == "tif" else {}
    fig.savefig(path, **kw)
    hook = globals().get("SAVE_HOOK")          # optional check used when the script is run from another program
    if hook:
        hook(fig, path)
    plt.close(fig)
    print("  wrote", path.name)


def letter(ax, s, dx=-0.02, dy=1.02):
    ax.text(dx, dy, s, transform=ax.transAxes, fontweight="bold", fontsize=10, ha="right", va="bottom")


def month_axis(ax):
    ax.set_xticks(x); ax.set_xticklabels([m[0] for m in MONTHS])
    ax.axhline(1, color="#c8c7c2", lw=0.8, zorder=0)
    ax.grid(axis="y", color=GRID, lw=0.5); ax.set_axisbelow(True)


lon = np.linspace(116.5, 127.2, 700); lat = np.linspace(4.2, 21.3, 1100)
LG, LT = np.meshgrid(lon, lat); LM = globe.is_land(LT, LG)


def basemap(ax, ylabels=True):
    ax.contourf(LG, LT, LM, levels=[0.5, 1.5], colors=[LAND], zorder=0)
    ax.contour(LG, LT, LM, levels=[0.5], colors=["#b9b8b2"], linewidths=0.3, zorder=1)
    ax.set_xlim(116.5, 127.2); ax.set_ylim(4.2, 21.3); ax.set_aspect(1 / np.cos(np.deg2rad(12)))
    ax.set_xticks([118, 122, 126]); ax.set_yticks([6, 10, 14, 18])
    ax.set_xticklabels([f"{v}°E" for v in [118, 122, 126]])
    ax.set_yticklabels([f"{v}°N" for v in [6, 10, 14, 18]] if ylabels else [])


print("Drawing figures ...")
gn = ghi.div(ghi.mean(axis=1), axis=0)          # each microgrid's GHI divided by its annual mean

# ---------------------------------------------------------------- Figure 1: the idea and the method
fig = plt.figure(figsize=(W_FULL, 6.4))
gs = fig.add_gridspec(2, 2, height_ratios=[1.55, 1], width_ratios=[1, 1.25], hspace=0.28, wspace=0.28)
ax = fig.add_subplot(gs[0, 0])
lon1 = np.linspace(113.0, 127.6, 900); LG1, LT1 = np.meshgrid(lon1, lat); LM1 = globe.is_land(LT1, LG1)
ax.contourf(LG1, LT1, LM1, levels=[0.5, 1.5], colors=[LAND], zorder=0)
ax.contour(LG1, LT1, LM1, levels=[0.5], colors=["#b9b8b2"], linewidths=0.3, zorder=1)
ax.set_xlim(113.0, 127.6); ax.set_ylim(4.2, 21.3); ax.set_aspect(1 / np.cos(np.deg2rad(12)))
ax.set_xticks([114, 118, 122, 126]); ax.set_yticks([6, 10, 14, 18])
ax.set_xticklabels([f"{v}°E" for v in [114, 118, 122, 126]]); ax.set_yticklabels([f"{v}°N" for v in [6, 10, 14, 18]])
ax.scatter(d.lon, d.lat, s=4, color=INK2, lw=0, zorder=2, label=f"Off-grid microgrids (n = {len(d)})")
ax.add_patch(FancyArrowPatch((126.9, 20.9), (124.2, 18.2), arrowstyle="simple,head_width=7,head_length=7",
                             color=WAVE, alpha=0.85, zorder=4))
ax.add_patch(FancyArrowPatch((113.8, 11.6), (116.6, 14.2), arrowstyle="simple,head_width=7,head_length=7",
                             color=SOLAR, alpha=0.85, zorder=4))
ax.text(127.4, 17.7, "Amihan\n(NE monsoon)\nNov–Mar", fontsize=7, color=WAVE, ha="right", va="top", zorder=5)
ax.text(113.3, 16.6, "Habagat\n(SW monsoon)\nJun–Sep", fontsize=7, color=SOLAR, ha="left", va="top", zorder=5)
for t, (lo_, la_) in {"Philippine\nSea": (126.2, 14.0), "South\nChina Sea": (115.2, 19.6), "Sulu\nSea": (119.6, 8.0),
                      "Celebes Sea": (123.4, 5.0)}.items():
    ax.text(lo_, la_, t, fontsize=7, color="#6B6B6B", style="italic", ha="center", va="center", zorder=5)
ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.06), fontsize=7, handletextpad=0.2, markerscale=2)
ax.set_title("Two monsoons, two coasts", pad=6)
letter(ax, "a", dx=-0.16)

ax = fig.add_subplot(gs[0, 1])
sol_med = gn.median(axis=0).to_numpy()
wav_pac = BASE["Pacific"] / BASE["Pacific"].mean()
mix_pac = 0.5 * sol_med + 0.5 * wav_pac
ax.axvspan(-0.5, 0.5, color="#dbeafe", lw=0, zorder=0); ax.axvspan(10.5, 11.5, color="#dbeafe", lw=0, zorder=0)
ax.plot(x, sol_med, color=SOLAR, lw=2, marker="o", ms=3, label="Sunshine (median of all microgrids)")
ax.plot(x, wav_pac, color=WAVE, lw=2, marker="s", ms=3, label="Wave power (Pacific-facing coast)")
ax.plot(x, mix_pac, color=MIX, lw=2, ls="--", label="Half of each")
month_axis(ax)
ax.text(5.0, 1.66, "Shaded (Dec–Jan): waves are\nstrongest and sunshine\nis lowest", fontsize=7, color=INK2, ha="center", va="top")
ax.set_ylabel("Value / its own annual mean")
ax.set_ylim(0.35, 1.7)
ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.08), fontsize=7, ncol=1)
ax.set_title("One dips, the other fills in", pad=6)
letter(ax, "b", dx=-0.13)
KEY["fig1_solar_median_profile"] = [round(float(v), 3) for v in sol_med]

ax = fig.add_subplot(gs[1, :]); ax.set_axis_off(); ax.set_xlim(0, 100); ax.set_ylim(0, 30)
steps = ["Monthly\nsunshine for\n616 island\nmicrogrids",
         "Sort islands\nby wave\nexposure\n(open-water\nfetch)",
         "Give each\nexposure class\na monthly\nwave profile",
         "Measure fit:\ncorrelation,\ntiming, and\nsteadiness\nof a mix",
         "Stress-test:\nwave timing\nand size, class\nrules, random\nchanges, NASA"]
bw, gap = 16.4, 3.5
for i, s_ in enumerate(steps):
    x0 = 1 + i * (bw + gap)
    ax.add_patch(FancyBboxPatch((x0, 4), bw, 21, boxstyle="round,pad=0.4,rounding_size=1.5",
                                facecolor="#f4f3ef", edgecolor="#8a8984", lw=0.8))
    ax.text(x0 + bw / 2, 14.5, s_, ha="center", va="center", fontsize=7, color=INK)
    ax.text(x0 + 1.2, 23.6, str(i + 1), ha="left", va="top", fontsize=8, fontweight="bold", color=WAVE)
    if i < len(steps) - 1:
        ax.add_patch(FancyArrowPatch((x0 + bw + 0.5, 14.5), (x0 + bw + gap - 0.5, 14.5), arrowstyle="-|>",
                                     mutation_scale=9, color=INK2, lw=0.9))
ax.set_title("How the screening works", pad=2)
letter(ax, "c", dx=-0.012, dy=1.0)
save(fig, "Fig01_concept")

# ---------------------------------------------------------------- Figure 2: maps
fig, axs = plt.subplots(1, 3, figsize=(W_FULL, 4.3), constrained_layout=True)
ax = axs[0]; basemap(ax)
for c in CLS:
    s_ = d[d[PRIMARY] == c]
    ax.scatter(s_.lon, s_.lat, s=10, c=COL[c], marker=MK[c], edgecolor="white", linewidth=0.3,
               label=f"{LABEL[c]} (n = {len(s_)})", zorder=3)
ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.07), fontsize=7, handletextpad=0.2)
ax.set_title("Wave exposure", fontsize=9); letter(ax, "a", dx=-0.05)
ax = axs[1]; basemap(ax, ylabels=False)
o = d.sort_values("rho", ascending=False)
sc = ax.scatter(o.lon, o.lat, s=9, c=o.rho, cmap=DIV, norm=TwoSlopeNorm(0, -1, 1), edgecolor="white", linewidth=0.3, zorder=3)
cb = fig.colorbar(sc, ax=ax, orientation="horizontal", fraction=0.05, pad=0.02)
cb.set_ticks([-1, -0.5, 0, 0.5, 1]); cb.set_label("Correlation ρ (blue = opposite seasons)", fontsize=7)
cb.ax.tick_params(labelsize=7)
ax.set_title("Opposite seasons?", fontsize=9); letter(ax, "b", dx=-0.05)
ax = axs[2]; basemap(ax, ylabels=False)
o = d.sort_values("p_neg")
sc = ax.scatter(o.lon, o.lat, s=9, c=o.p_neg, cmap=SEQ, vmin=0.5, vmax=1, edgecolor="white", linewidth=0.3, zorder=3)
cb = fig.colorbar(sc, ax=ax, orientation="horizontal", fraction=0.05, pad=0.02)
cb.set_label("Share of 2,000 random wave\nprofiles with ρ < 0", fontsize=7); cb.ax.tick_params(labelsize=7)
ax.set_title("How often the answer holds", fontsize=9); letter(ax, "c", dx=-0.05)
save(fig, "Fig02_maps")

# ---------------------------------------------------------------- Figure 3: monthly profiles by class
fig, axs = plt.subplots(1, 3, figsize=(W_FULL, 2.7), sharey=True, constrained_layout=True)
for i, (ax, c) in enumerate(zip(axs, CLS)):
    g = gn[d[PRIMARY] == c]
    ax.fill_between(x, g.quantile(0.1), g.quantile(0.9), color=SOLAR, alpha=0.18, lw=0)
    ax.plot(x, g.median(), color=SOLAR, lw=2, label="Sunshine (median, 10–90% band)")
    ax.plot(x, BASE[c] / BASE[c].mean(), color=WAVE, lw=2, marker="o", ms=3.5, label="Wave power, central profile")
    if c == "Sheltered":
        ax.plot(x, CUYO / CUYO.mean(), color=WAVE, lw=1.4, ls="--", label="Wave power, Cuyo-based (S7)")
    month_axis(ax)
    ax.set_title(f"{LABEL[c]} (n = {len(g)})", fontsize=9)
    letter(ax, "abc"[i], dx=-0.06 if i else -0.22)
axs[0].set_ylabel("Value / its own annual mean")
h, l = axs[2].get_legend_handles_labels()
fig.legend(h, l, loc="outside lower center", ncol=3, fontsize=7)
save(fig, "Fig03_profiles")

# ---------------------------------------------------------------- Figure 4: one microgrid from each class
examples = {}
for c in CLS:
    sub = d[d[PRIMARY] == c]
    examples[c] = (sub.rho - sub.rho.median()).abs().idxmin()   # the microgrid whose rho is closest to its class median
fig, axs = plt.subplots(1, 3, figsize=(W_FULL, 3.1), sharey=True, constrained_layout=True)
KEY["examples"] = {}
for i, (ax, c) in enumerate(zip(axs, CLS)):
    mid = examples[c]
    s_ = ghi.loc[mid].to_numpy(float); s_ = s_ / s_.mean()
    w_ = BASE[c] / BASE[c].mean()
    m_ = 0.5 * s_ + 0.5 * w_
    r = d.loc[mid]
    ax.plot(x, s_, color=SOLAR, lw=1.8, marker="o", ms=3, label="Sunshine")
    ax.plot(x, w_, color=WAVE, lw=1.8, marker="s", ms=3, label="Wave power")
    ax.plot(x, m_, color=MIX, lw=2.2, ls="--", label="Half of each")
    month_axis(ax)
    ax.set_title(f"{LABEL[c]}\n{r.island}, {r.prov}\nρ = {r.rho:.2f}".replace("ρ = -", "ρ = −")
                 + f";  CV: sun {r.cv_solar:.2f}, mix {r.cv_50:.2f}", fontsize=7)
    letter(ax, "abc"[i], dx=-0.06 if i else -0.22, dy=1.0)
    KEY["examples"][c] = {"id": int(mid), "island": r.island, "prov": r.prov, "rho": r.rho,
                          "cv_solar": r.cv_solar, "cv_50": r.cv_50, "of_solar": r.of_solar, "of_50": r.of_50}
axs[0].set_ylabel("Value / its own annual mean")
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc="outside lower center", ncol=3, fontsize=7)
save(fig, "Fig04_examples")

# ---------------------------------------------------------------- Figure 5: histogram of rho
fig, ax = plt.subplots(figsize=(5.0, 2.8), constrained_layout=True)
bins = np.linspace(-1, 0.6, 33)
bottom = np.zeros(len(bins) - 1)
for c in ["Sheltered", "Pacific", "West"]:
    hh, _ = np.histogram(d[d[PRIMARY] == c].rho, bins)
    ax.bar(bins[:-1], hh, width=np.diff(bins) * 0.92, bottom=bottom, align="edge", color=COL[c],
           label=f"{LABEL[c]} (n = {(d[PRIMARY] == c).sum()})", edgecolor="white", linewidth=0.4,
           hatch={"Sheltered": None, "Pacific": "////", "West": "...."}[c])
    bottom += hh
ax.axvline(RCRIT, color=INK, lw=1, ls="--")
ax.text(-0.47, bottom.max() * 0.97, "statistically clear\nbelow ρ = −0.497", fontsize=7, color=INK2, va="top")
ax.axvline(0, color=INK2, lw=0.6)
ax.set_xlabel("Correlation ρ between monthly sunshine and wave power")
ax.set_ylabel("Microgrids")
ax.set_title("Nearly all microgrids have ρ < 0, two thirds clearly so")
ax.legend(fontsize=7, loc="upper right"); ax.grid(axis="y", color=GRID, lw=0.5); ax.set_axisbelow(True)
save(fig, "Fig05_histogram")

# ---------------------------------------------------------------- Figure 6: variability of mixes
fig, axs = plt.subplots(1, 2, figsize=(W_FULL, 3.0), constrained_layout=True)
lab = ["Sun", "Wave", "80:20", "60:40", "50:50", "40:60", "20:80"]
cv = [d.cv_solar, d.cv_wave, d.cv_80, d.cv_60, d.cv_50, d.cv_40, d.cv_20]
of = [d.of_solar, d.of_wave, d.of_80, d.of_60, d.of_50, d.of_40, d.of_20]
for i, (ax, data, yl, tt) in enumerate(((axs[0], cv, "Month-to-month variation (CV)", "Mixes vary less than sun alone"),
                                        (axs[1], of, "Oversizing factor (mean / min)",
                                         "…and need less spare capacity"))):
    bp = ax.boxplot(data, widths=0.5, patch_artist=True, showfliers=False, medianprops=dict(color=INK, lw=1.2),
                    whiskerprops=dict(color=INK2, lw=0.7), capprops=dict(color=INK2, lw=0.7))
    for j, b in enumerate(bp["boxes"]):
        b.set_facecolor(SOLAR if j == 0 else WAVE if j == 1 else "#9ec5f4"); b.set_edgecolor(INK2); b.set_linewidth(0.6)
    ax.axhline(np.median(data[0]), color=SOLAR, lw=1, ls="--")
    ax.set_xticks(range(1, 8)); ax.set_xticklabels(lab); ax.set_ylabel(yl)
    ax.set_xlabel("Source alone, or sun : wave share")
    ax.grid(axis="y", color=GRID, lw=0.5); ax.set_axisbelow(True)
    ax.set_title(tt); letter(ax, "ab"[i], dx=-0.17)
save(fig, "Fig06_hybrid")

# ---------------------------------------------------------------- Figure 7: sensitivity
rows = [("Central (S0)", "B800 | S0 Central"), ("Scale ×0.7 or ×1.3 (S1–S2)", "B800 | S1 Scale x0.7"),
        ("Waves 1 month earlier (S3)", "B800 | S3 Phase -1 month"),
        ("Waves 1 month later (S4)", "B800 | S4 Phase +1 month"),
        ("Smaller seasonal swing (S5)", "B800 | S5 Seasonal amplitude x0.5"),
        ("Larger seasonal swing (S6)", "B800 | S6 Seasonal amplitude x1.5"),
        ("Sheltered = Cuyo shape (S7)", "B800 | S7 Sheltered = Cuyo shape"),
        ("Sheltered = Cuyo timing (S8)", "B800 | S8 Sheltered = Cuyo timing, central amplitude"),
        ("Classes: province rule", "A | S0 Central"), ("Classes: fetch ≥ 500 km", "B500 | S0 Central"),
        ("Classes: fetch ≥ 1,200 km", "B1200 | S0 Central")]
fig, axs = plt.subplots(1, 2, figsize=(5.75, 3.6), sharey=True, constrained_layout=True)
yy = np.arange(len(rows))[::-1]
off = {"Pacific": 0.22, "Sheltered": 0, "West": -0.22}
for c in CLS:
    axs[0].scatter([sm[k][c]["mean_rho"] for _, k in rows], yy + off[c], s=22, color=COL[c], marker=MK[c],
                   edgecolor="white", lw=0.5, label=LABEL[c], zorder=3)
    axs[1].scatter([sm[k][c]["med_cv50"] for _, k in rows], yy + off[c], s=22, color=COL[c], marker=MK[c],
                   edgecolor="white", lw=0.5, zorder=3)
solar_cv = float(np.median(d.cv_solar))
axs[0].axvline(0, color=INK2, lw=0.6); axs[0].axvline(RCRIT, color=INK2, lw=0.6, ls="--")
axs[1].axvline(solar_cv, color=SOLAR, lw=1, ls="--")
axs[0].set_yticks(yy); axs[0].set_yticklabels([r_[0] for r_ in rows])
axs[0].set_xlabel("Class mean correlation ρ")
axs[1].set_xlabel(f"Class median CV of a 50:50 mix\n(dashed: sun alone, {solar_cv:.3f})")
axs[0].set_title("Wave timing moves ρ most"); axs[1].set_title("Mix steadiness under each test")
for i, ax in enumerate(axs):
    ax.grid(axis="x", color=GRID, lw=0.5); ax.set_axisbelow(True)
    for v in yy:
        ax.axhline(v, color=GRID, lw=0.3, zorder=0)
    letter(ax, "ab"[i], dx=-0.04)
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, loc="outside lower center", ncol=3, fontsize=7)
save(fig, "Fig07_sensitivity")

# ---------------------------------------------------------------- Figure 8: regions
dd = d[~d.loc_flag]
r_ = reg.sort_values("mean_rho", ascending=False)
q1 = dd.groupby("reg").rho.quantile(0.25).reindex(r_.index)
q3 = dd.groupby("reg").rho.quantile(0.75).reindex(r_.index)
med = dd.groupby("reg").rho.median().reindex(r_.index)
fig, ax = plt.subplots(figsize=(5.0, 3.6), constrained_layout=True)
yr = np.arange(len(r_))
ax.barh(yr, r_.mean_rho, color=["#86b6ef" if n < 10 else "#2a78d6" for n in r_.n], height=0.62, edgecolor="white")
ax.hlines(yr, q1, q3, color=INK, lw=1.0); ax.scatter(med, yr, s=10, color=INK, zorder=3)
ax.set_yticks(yr); ax.set_yticklabels([f"{i} (n = {n})" + (" †" if n < 10 else "") for i, n in zip(r_.index, r_.n)])
ax.axvline(RCRIT, color=INK2, lw=0.6, ls="--")
ax.set_xlabel("Correlation ρ, central scenario\nbar = mean, line = middle half, dot = median")
ax.grid(axis="x", color=GRID, lw=0.5); ax.set_axisbelow(True); ax.invert_xaxis()
ax.text(0.99, 0.02, "† fewer than 10 microgrids", transform=ax.transAxes, fontsize=7, color=INK2, ha="right")
ax.set_title("Larger regions all average ρ < −0.5")
save(fig, "Fig08_regions")
big = reg[reg.n >= 10]
KEY["regions_n10_range"] = [float(big.mean_rho.min()), float(big.mean_rho.max())]
ct = pd.crosstab(dd.reg, dd[PRIMARY])
KEY["region_pacific_share"] = (ct.get("Pacific", 0) / ct.sum(axis=1)).round(3).to_dict()
dis = d[d.class_A != d[PRIMARY]]
KEY["reclassified_by_province"] = {f"{p_} | {a_} -> {b_}": int(n_) for (p_, a_, b_), n_ in
                                   dis.groupby(["prov", "class_A", PRIMARY]).size().items()}

# ---------------------------------------------------------------- Figure 9: DIB vs NASA POWER GHI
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
            d[f"cv50_{name}"] = cvm
pd.DataFrame(prow).round(3).to_csv(OUT / "power_vs_dib_scenarios.csv", index=False)
shape_r = np.array([np.corrcoef(D[k], P[k])[0, 1] for k in range(len(D))])
cv_sol_P = P.std(1) / P.mean(1)
KEY["power"] = {"n_cells": int(len(set(idx))), "rows": prow,
                "shape_corr_median": float(np.median(shape_r)), "n_shape_corr_below_0.5": int((shape_r < 0.5).sum()),
                "low_shape_regions": d[shape_r < 0.5].reg.value_counts().to_dict(),
                "dib_jan_to_feb_rise": float(Dn.mean(0)[1] / Dn.mean(0)[0] - 1),
                "power_jan_to_feb_rise": float(Pn.mean(0)[1] / Pn.mean(0)[0] - 1),
                "dib_peak_ratio": float(Dn.mean(0).max()), "dib_peak_month": MONTHS[int(Dn.mean(0).argmax())],
                "power_peak_ratio": float(Pn.mean(0).max()), "power_peak_month": MONTHS[int(Pn.mean(0).argmax())],
                "power_max_month_counts": pd.Series([MONTHS[i] for i in P.argmax(1)]).value_counts().to_dict(),
                "power_min_month_counts": pd.Series([MONTHS[i] for i in P.argmin(1)]).value_counts().to_dict(),
                "dib_vs_power_annual_level_mean": float((D.mean(1) / P.mean(1)).mean() - 1),
                "dib_vs_power_annual_level_median": float(np.median(D.mean(1) / P.mean(1)) - 1),
                "power_may_ratio": float(Pn.mean(0)[4]),
                "power_med_cv_solar": float(np.median(cv_sol_P)),
                "power_frac_mix_steadier": float((d.cv50_POWER.to_numpy() < cv_sol_P).mean()),
                "power_n_neg": int((d.rho_POWER < 0).sum())}

fig, axs = plt.subplots(1, 2, figsize=(W_FULL, 2.9), constrained_layout=True)
ax = axs[0]
for G, labl, c, ls in ((Dn, "Dataset used (Castro et al., 2022)", "#52514e", "-"),
                       (Pn, "NASA POWER 2001–2025", "#2a78d6", "--")):
    ax.fill_between(x, np.percentile(G, 10, 0), np.percentile(G, 90, 0), color=c, alpha=0.15, lw=0)
    ax.plot(x, G.mean(0), color=c, lw=1.8, ls=ls, marker="o", ms=3, label=labl)
month_axis(ax); ax.set_ylabel("Sunshine / its annual mean")
ax.set_title("Same seasons, different details")
ax.legend(loc="lower center", fontsize=7)
letter(ax, "a", dx=-0.16)
ax = axs[1]
for c in ["Sheltered", "Pacific", "West"]:
    m = cls == c
    ax.scatter(d.rho_DIB[m], d.rho_POWER[m], s=10, color=COL[c], marker=MK[c], edgecolor="white", lw=0.3,
               label=f"{LABEL[c]} (n = {m.sum()})", zorder=3)
ax.plot([-1.05, 0.65], [-1.05, 0.65], color="#6B6B6B", lw=0.8, ls=":", zorder=1)
ax.axhline(RCRIT, color="#6B6B6B", lw=0.6, ls="--"); ax.axvline(RCRIT, color="#6B6B6B", lw=0.6, ls="--")
ax.set_xlabel("ρ with the dataset used"); ax.set_ylabel("ρ with NASA POWER")
ax.set_xlim(-1.05, 0.65); ax.set_ylim(-1.05, 0.65)
ax.set_title("The result holds with NASA data")
ax.legend(loc="upper left", fontsize=7, handletextpad=0.2)
letter(ax, "b", dx=-0.16)
save(fig, "Fig09_ghi_check")

# ---------------------------------------------------------------- Figure 10: where a wave option is worth testing
# Rule, applied in this order:
#   Sheltered class                                 -> "Uncertain: needs inland-sea wave data" (wave seasonality unmeasured)
#   50:50 mix no steadier than sunshine alone        -> "Unlikely to help"
#   rho <= -0.497 with both solar datasets and rho < 0
#     in at least 90% of random wave profiles        -> "Promising: test first"
#   otherwise                                        -> "Uncertain: weak or fragile signal"
CAT = ["Promising: test first", "Uncertain: needs inland-sea wave data", "Uncertain: weak or fragile signal",
       "Unlikely to help"]


def category(r):
    if r[PRIMARY] == "Sheltered":
        return CAT[1]
    if r.cv_50 >= r.cv_solar:
        return CAT[3]
    if r.rho <= RCRIT and r.rho_POWER <= RCRIT and r.p_neg >= 0.9:
        return CAT[0]
    return CAT[2]


d["category"] = d.apply(category, axis=1)
d[["category", "rho_DIB", "rho_POWER"]].to_csv(OUT / "microgrid_categories.csv")
CCOL = {CAT[0]: "#1c5cab", CAT[1]: "#8a8984", CAT[2]: "#d9a400", CAT[3]: "#9b1c1c"}
CMK = {CAT[0]: "o", CAT[1]: "^", CAT[2]: "D", CAT[3]: "s"}
KEY["summary_categories"] = d.category.value_counts().reindex(CAT, fill_value=0).astype(int).to_dict()
KEY["summary_categories_by_class"] = pd.crosstab(d.category, d[PRIMARY]).to_dict()

fig = plt.figure(figsize=(W_FULL, 4.6), constrained_layout=True)
gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.35])
ax = fig.add_subplot(gs[0, 0]); basemap(ax)
for c_ in [CAT[1], CAT[2], CAT[3], CAT[0]]:
    s_ = d[d.category == c_]
    ax.scatter(s_.lon, s_.lat, s=12 if c_ == CAT[0] else 9, color=CCOL[c_], marker=CMK[c_], edgecolor="white",
               linewidth=0.3, zorder=4 if c_ == CAT[0] else 3)
ax.set_title("Where a wave option is worth testing"); letter(ax, "a", dx=-0.12)
ax = fig.add_subplot(gs[0, 1])
tab = pd.crosstab(dd.reg, d.loc[dd.index, "category"]).reindex(columns=CAT, fill_value=0)
tab = tab.loc[tab.sum(axis=1).sort_values().index]
left = np.zeros(len(tab))
for c_ in CAT:
    ax.barh(np.arange(len(tab)), tab[c_], left=left, color=CCOL[c_], edgecolor="white", lw=0.4, height=0.7,
            label=f"{c_} ({KEY['summary_categories'][c_]})")
    left += tab[c_].to_numpy()
ax.set_yticks(np.arange(len(tab))); ax.set_yticklabels(tab.index)
ax.set_xlabel("Microgrids"); ax.grid(axis="x", color=GRID, lw=0.5); ax.set_axisbelow(True)
ax.set_title("Most microgrids wait on inland-sea wave data"); letter(ax, "b", dx=-0.02)
from matplotlib.lines import Line2D
handles = [Line2D([], [], marker=CMK[c_], ls="", color=CCOL[c_], markeredgecolor="white", markersize=7,
                  label=f"{c_} (n = {KEY['summary_categories'][c_]})") for c_ in CAT]
fig.legend(handles=handles, loc="outside lower center", ncol=2, fontsize=7, handletextpad=0.2)
save(fig, "Fig10_summary")

# ---------------------------------------------------------------- key numbers


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating, float)):
        return float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o


with open(OUT / "key_numbers.json", "w") as f:
    json.dump(clean(KEY), f, indent=1, ensure_ascii=False)

print("\nKey numbers (central scenario):")
print(f"  mean rho {cen.rho.mean():.3f}; negative at {(cen.rho < 0).sum()} of {len(cen)}; "
      f"clearly negative (rho <= -0.497) at {(cen.rho <= RCRIT).mean():.1%}")
print(f"  median CV sunshine {cen.cv_solar.median():.3f}, 50:50 mix {cen.cv_50.median():.3f}")
print("  class counts:", d[PRIMARY].value_counts().to_dict())
print("  summary categories:", KEY["summary_categories"])
print(f"\nDone. Files are in: {OUT}")
