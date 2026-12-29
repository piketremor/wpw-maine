# WPW probability model — Maine FIA reanalysis

**Noone-Price M.E., Premer M.I., Livingston W.H.**  
Maine Forest Management Laboratory, University of Maine

Modeling the probability of white pine weevil (*Pissodes strobi*) damage to eastern white pine (*Pinus strobus*) across Maine using FIA data and high-resolution site covariates.

---

## What's new in v2 (December 2026)

| Item | Original (Noone-Price 2025 thesis) | This version |
|------|-----------------------------------|--------------|
| Plot population | EWP-present subplots only | All naturally regenerated subplots |
| Primary density covariate | `TPA.alltrees` (all species) | `TPH.ewp` (EWP stems·ha⁻¹) |
| Water surplus | 30-yr PRISM normal − SWC2 (800 m) | `nf_water_surplus()`: 20 m terrain-corrected, plot-specific 3-yr window (Premer 2026) |
| Soil covariates | NCSS pedon extractions | Regional 20 m soil property maps (Premer 2026) |
| Resolution | 28 m | 20 m |
| Computation | Local R | Ohio Supercomputer Center (SLURM) |

---

## Repository structure

```
wpw-maine/
├── analysis/
│   ├── WPW_analysis_v2.R      # Main analysis: data prep → VSURF → GLMM
│   ├── WPW_figures_v2.R       # Publication figures (ggplot2 / sf)
│   └── install_packages.R     # Package installation script for OSC
├── slurm/
│   └── wpw_osc.sh             # SLURM job script (OSC Pitzer/Owens)
├── data/                      # Empty — data files are not committed (see below)
└── README.md
```

---

## Data requirements

Data files are **not committed** to this repository. Place the following in `data/` or point the SLURM script to their location on OSC:

| File | Source |
|------|--------|
| `MEFIA_09.26.2024.csv` | FIA Data Mart — Maine TREE file |
| `ME_COND.csv` | FIA Data Mart — Maine COND file |
| `secretlocs.csv` | FIA research-grade plot locations — **never commit** |
| `zenodo_ws_v1/` | Zenodo doi:[10.5281/zenodo.24323776](https://doi.org/10.5281/zenodo.24323776) — WS data for `nf_water_surplus()` |
| `NF_soil_rasters/` | 20 m regional soil property maps — Premer 2026, available on request |
| `Maine_2023Stack_v2.tif` | Maine terrain covariate stack — Premer 2025 figshare |

> **Note:** Plot locations (`secretlocs.csv`) contain FIA research-grade coordinates and must remain confidential. All output files use coordinates fuzzed to a 500 m radius (seed 2025, UTM 19N).

---

## Running the analysis

### 1. Install packages (once on OSC)
```bash
module load R/4.4.1-gnu12.3
Rscript analysis/install_packages.R
```

### 2. Download Zenodo water surplus data
```bash
# On OSC scratch
wget https://zenodo.org/records/24323776/files/zenodo_ws_v1.zip
unzip zenodo_ws_v1.zip
```

### 3. Edit and submit SLURM job
```bash
# Edit slurm/wpw_osc.sh:
#   - set your OSC account (#SBATCH --account=PASxxxx)
#   - set paths to data files
sbatch slurm/wpw_osc.sh
```

Expected runtime: ~2–3 hours (VSURF dominates; 20 cores, 11,000+ subplots).

---

## Key outputs

| File | Description |
|------|-------------|
| `vsurf_selected.csv` | VSURF-selected covariates ranked by importance |
| `model_comparison.csv` | AUC, sensitivity, specificity, VIF for all candidate models |
| `best_model_summary.txt` | Full GLMM summary for preferred model |
| `standardized_coefficients.txt` | Standardized β for effect-size comparison |
| `WPW_subplot_data_fuzzed.csv` | Subplot dataset with fuzzed coords (safe to share) |

---

## Citation

Noone-Price M.E., Premer M.I., and Livingston W.H. (*in prep*). Modeling the probability of white pine weevil damage across Maine, USA.

Water surplus: Premer M. 2026. Water surplus, recharge, and water limitation across the Northern Forest. Maine Forest Management Laboratory Research Note. doi:[10.5281/zenodo.24323794](https://doi.org/10.5281/zenodo.24323794)

Soil properties: Premer M. 2026. Regional 20 m soil property maps for the Northern Forest. Maine Forest Management Laboratory.

---

## License

Code: MIT  
Data: see individual data source licenses (FIA public data; Zenodo CC BY-NC 4.0)
