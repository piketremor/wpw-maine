#!/bin/bash
## Run this on OSC to locate all data files needed for WPW analysis v2
## Usage: bash find_data_osc.sh | tee osc_paths.txt

echo "=== WPW data file search on OSC ==="
echo "Run: $(date)"
echo "User: $(whoami)"
echo ""

search_dirs="/fs/ess /fs/scratch /fs/project $HOME"

find_file() {
    local pattern="$1"
    local label="$2"
    echo "--- $label ---"
    find $search_dirs -name "$pattern" 2>/dev/null | grep -v "/.git/" | head -10
    echo ""
}

find_dir() {
    local pattern="$1"
    local label="$2"
    echo "--- $label ---"
    find $search_dirs -type d -name "$pattern" 2>/dev/null | head -10
    echo ""
}

## FIA data
find_file "MEFIA*.csv"           "FIA tree data (MEFIA...csv)"
find_file "ME_COND.csv"          "FIA condition data"
find_file "secretlocs.csv"       "Plot locations (secretlocs)"
find_file "maeve_locs.csv"       "Plot locations (maeve_locs alt name)"

## Terrain / covariate stack
find_file "Maine_2023Stack*.tif" "Maine terrain covariate stack"
find_file "Maine_Mean_WSI.tif"   "Old WSI raster (for reference)"
find_file "MeanWD.tif"           "Mean water deficit raster"

## Water surplus Zenodo data
find_dir  "zenodo_ws*"           "Zenodo WS data directory"
find_file "nfws_*.rds"           "nf_water_surplus cached data"
find_file "radiation_ratio*.tif" "Terrain radiation ratio (WS input)"

## New soil rasters (Premer 2026)
find_dir  "NF_soil*"             "NF soil raster directory"
find_dir  "soil_rasters*"        "Soil rasters alt name"
find_file "ph_cacl2*.tif"        "pH raster (soil property)"
find_file "org_c*.tif"           "Organic carbon raster"
find_file "clay*.tif"            "Clay raster"

## R library location
echo "--- R library path ---"
module load R/4.4.1-gnu12.3 2>/dev/null
Rscript -e '.libPaths()' 2>/dev/null
echo ""

## OSC project allocations
echo "--- OSC project allocations ---"
groups 2>/dev/null
ls /fs/ess/ 2>/dev/null | head -20
echo ""

echo "=== Search complete ==="
echo "Copy osc_paths.txt back and share with Claude to update the SLURM script."
