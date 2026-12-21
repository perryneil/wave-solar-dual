# Solar–wave seasonal complementarity for off-grid Philippine island microgrids

Code and per-microgrid results for:

> Fernandez, P.N.J. & Fernandez, E.G.B. (2026). *Solar–Wave Seasonal Complementarity for Off-Grid Philippine Island Microgrids: An Exploratory Screening and Its Sensitivity to Wave-Climate Assumptions.* Manuscript submitted to the *Marine Technology Society Journal*.

The script runs the whole screening from the public input files, draws Figures 1–10 of the manuscript and writes every number quoted in it to `key_numbers.json`. It covers 616 off-grid microgrids that serve 634 islands. The steps are:

- assign each microgrid an exposure class (Pacific-facing, West-facing or Sheltered) by an open-water fetch rule;
- pair its monthly irradiance with a class-based wave-power climatology;
- compute the complementarity metrics, the scenario and classification sensitivity tests, and the Monte Carlo perturbation;
- compare the irradiance data against NASA POWER.

## Contents

| File | Description |
|---|---|
| `make_all_figures.py` | Runs the full analysis and writes all figures, result tables and key numbers |
| `microgrid_screening_results.csv` | Per-microgrid results for the central scenario (616 rows; columns listed below) |
| `requirements.txt` | Python packages needed |

## Input data (not included; download separately)

Put these three files in one folder:

1. **`DIB_SupplementaryMaterial_18JUL2022.xlsx`**: the supplementary workbook of Castro, M.T., Pascasio, J.D.A. & Ocon, J.D. (2022), *Data in Brief*, 44: 108485, https://doi.org/10.1016/j.dib.2022.108485. The script reads sheets S3 (microgrids), S9 (GHI) and S10 (wind).
2. **`POWER_Regional_Climatology_2001_2020.csv`** and
3. **`POWER_Regional_Climatology_2001_2020 (1).csv`**: these come from the NASA POWER Data Access Viewer (https://power.larc.nasa.gov). Use these settings:
   - Community: Renewable Energy
   - Temporal: Climatology
   - Parameter: ALLSKY_SFC_SW_DWN
   - Format: CSV
   - Box 1: latitude 4.5–12.5° N
   - Box 2: latitude 12.5–21° N
   - Both boxes: longitude 117–127° E

   The download is split into two boxes because the viewer limits a region to 10° of latitude. Keep the default file names, including the browser's ` (1)` on the second file.

## How to run

```bash
python3 -m venv ~/venvs/maalon
source ~/venvs/maalon/bin/activate          # Windows: ~/venvs/maalon/Scripts/activate
python -m pip install -r requirements.txt

python make_all_figures.py --data "/path/to/input/folder"
```

Options:

- `--out DIR`: output folder (default `<data>/figures_generated`)
- `--format tif|png`: figure format (default 400-dpi TIFF)
- `--draws N`: Monte Carlo draws per microgrid (default 2000)

The random seed is fixed (20261122), so repeated runs give identical results. A full run takes a few minutes.

If the input files sit in a cloud-synced folder (OneDrive, Google Drive), make them available offline first, or copy them to a local folder. Otherwise pandas may time out while reading them.

### Outputs

- `Fig01_concept` … `Fig10_summary`: Figures 1–10 of the manuscript
- `key_numbers.json`: every result quoted in the manuscript
- `microgrid_categories.csv`: the screening category of each microgrid (Figure 10)
- `microgrid_screening_results.csv`: per-microgrid results; the same file as the one in this repository
- `region_ranking.csv`: mean correlation by administrative region
- `screening_summary.txt`: summary statistics by exposure class and overall, for every scenario
- `power_vs_dib_scenarios.csv`: key results recomputed with NASA POWER irradiance

## Columns of `microgrid_screening_results.csv`

| Column | Meaning |
|---|---|
| `id`, `lat`, `lon`, `island`, `prov`, `region`, `exist`, `cid`, `i1`–`i3` | As in sheet S3 of the Data in Brief workbook |
| `region_clean`, `reg` | Harmonised region name, and its short form |
| `loc_flag` | True where the coordinates fall outside the labelled province (left out of the regional ranking) |
| `class_A` | Exposure class by the province-and-longitude rule (sensitivity test) |
| `fetch_E`, `fetch_W` | Median open-water fetch (km) over the east (30–120°) and west (210–300°) sectors |
| `class_B500`, `class_B800`, `class_B1200` | Exposure class by the fetch rule at 500, 800 and 1,200 km thresholds |
| `cls` | Exposure class used in the main analysis (fetch rule, 800 km) |
| `rho`, `rho_sp` | Pearson and Spearman correlation of monthly solar and wave resources (n = 12; one-sided p < 0.05 at ρ ≤ −0.497) |
| `kt`, `ka`, `ksw` | Time, amplitude and combined (κt·κa) complementarity indices |
| `cv_XX`, `of_XX` | Coefficient of variation and oversizing factor (mean/min) of the normalised mix, with XX % solar weight (80, 60, 50, 40, 20) |
| `cv_solar`, `of_solar`, `cv_wave`, `of_wave`, `cv_wind` | The same for each resource alone |
| `p_neg`, `p_sig` | Share of the Monte Carlo draws with ρ < 0, and with ρ ≤ −0.497 |

## Notes and limitations

The wave climatologies are class-based profiles. They are not site-specific hindcasts: the Sheltered class's seasonality has not yet been measured or hindcast. Results for that class should therefore be read as exploratory. See the manuscript for details.

Other data sources:

- The land mask comes from the `global-land-mask` package, which is based on GLOBE (Hastings & Dunbar 1999).
- The Cuyo Island wave profile follows Pacaldo et al. (2022), *Energies* 15: 8637, https://doi.org/10.3390/en15228637.

## Funding

This work is part of the MAALON project, funded by the Department of Science and Technology – Philippine Council for Industry, Energy and Emerging Technology Research and Development (DOST-PCIEERD).

## Contact

Perry Neil J. Fernandez, University of the Philippines Visayas — pjfernandez@up.edu.ph — ORCID 0000-0003-0789-8135
