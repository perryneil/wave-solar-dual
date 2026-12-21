# Solar–wave seasonal complementarity for off-grid Philippine island microgrids

Code and per-microgrid results for:

> Fernandez, P.N.J. & Fernandez, E.G.B. (2026). *Solar–Wave Seasonal Complementarity for Off-Grid Philippine Island Microgrids: An Exploratory Screening and Its Sensitivity to Wave-Climate Assumptions.* Manuscript submitted to the *Marine Technology Society Journal*.

The script runs the whole screening from one public input file, draws Figures 1–9 of the manuscript and writes every number quoted in it to `key_numbers.json`. It covers 616 off-grid microgrids that serve 634 islands. The steps are:

- assign each microgrid an exposure class (Pacific-facing, West-facing or Sheltered) by an open-water fetch rule;
- pair its monthly irradiance with a class-based wave-power climatology;
- compute the complementarity metrics and test how they change with the timing, size and shape of the wave profiles;
- sort the microgrids into screening categories (Figure 9).

## Contents

| File | Description |
|---|---|
| `make_all_figures.py` | Runs the full analysis and writes all figures, result tables and key numbers |
| `microgrid_screening_results.csv` | Per-microgrid results for the central scenario (616 rows; columns listed below) |
| `requirements.txt` | Python packages needed |

## Input data (not included; download separately)

**`DIB_SupplementaryMaterial_18JUL2022.xlsx`**: the supplementary workbook of Castro, M.T., Pascasio, J.D.A. & Ocon, J.D. (2022), *Data in Brief*, 44: 108485, https://doi.org/10.1016/j.dib.2022.108485. The script reads sheets S3 (microgrids) and S9 (monthly irradiance).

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

The script has no random steps, so repeated runs give identical results. A full run takes under a minute.

If the input file sits in a cloud-synced folder (OneDrive, Google Drive), make it available offline first, or copy it to a local folder. Otherwise pandas may time out while reading it.

### Outputs

- `Fig01_concept` … `Fig09_summary`: Figures 1–9 of the manuscript
- `key_numbers.json`: every result quoted in the manuscript
- `microgrid_categories.csv`: the screening category of each microgrid (Figure 9)
- `microgrid_screening_results.csv`: per-microgrid results; the same file as the one in this repository
- `region_ranking.csv`: mean correlation by administrative region
- `screening_summary.txt`: summary statistics by exposure class and overall, for every scenario

## Columns of `microgrid_screening_results.csv`

| Column | Meaning |
|---|---|
| `id`, `lat`, `lon`, `island`, `prov`, `region`, `exist`, `cid`, `i1`–`i3` | As in sheet S3 of the Data in Brief workbook |
| `region_clean`, `reg` | Harmonised region name, and its short form |
| `loc_flag` | True where the coordinates fall outside the labelled province (left out of the regional ranking) |
| `fetch_E`, `fetch_W` | Median open-water fetch (km) over the east (30–120°) and west (210–300°) sectors |
| `cls` | Exposure class (fetch rule, 800 km threshold) |
| `rho`, `rho_sp` | Pearson and Spearman correlation of monthly solar and wave resources (n = 12; one-sided p < 0.05 at ρ ≤ −0.497) |
| `kt`, `ka`, `ksw` | Time, amplitude and combined (κt·κa) complementarity indices |
| `cv_XX`, `of_XX` | Coefficient of variation and oversizing factor (mean/min) of the normalised mix, with XX % solar weight (80, 60, 50, 40, 20) |
| `cv_solar`, `of_solar`, `cv_wave`, `of_wave` | The same for each resource alone |
| `rho_S3`, `rho_S4` | ρ with the wave season moved one month earlier (S3) or later (S4) |

## Notes and limitations

The wave climatologies are class-based profiles. They are not site-specific hindcasts: the Sheltered class's seasonality has not yet been measured or hindcast. Results for that class should therefore be read as exploratory. See the manuscript for details.

Other data sources:

- The land mask comes from the `global-land-mask` package, which is based on GLOBE (Hastings & Dunbar 1999).
- The Cuyo Island wave profile follows Pacaldo et al. (2022), *Energies* 15: 8637, https://doi.org/10.3390/en15228637.

## Funding

This work is part of the MAALON project, funded by the Department of Science and Technology – Philippine Council for Industry, Energy and Emerging Technology Research and Development (DOST-PCIEERD).

## Contact

Perry Neil J. Fernandez, University of the Philippines Visayas — pjfernandez@up.edu.ph — ORCID 0000-0003-0789-8135
