#!/bin/bash
#SBATCH --job-name=wpw_analysis
#SBATCH --account=PAS0000          # <-- replace with your OSC project
#SBATCH --time=4:00:00
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=96GB
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=michael.premer@maine.edu

## Load R module (check: module spider R)
module load R/4.4.1-gnu12.3

## Set paths — edit to match your OSC filesystem
WORK_DIR=/fs/ess/PAS0000/wpw_analysis    # <-- your project scratch
ZENODO_WS=/fs/ess/PAS0000/zenodo_ws_v1  # <-- Zenodo WS data
SOIL_DIR=/fs/ess/PAS0000/NF_soil_rasters # <-- 20m soil rasters
DATA_DIR=/fs/ess/PAS0000/wpw_data        # <-- FIA csvs + secretlocs

mkdir -p ${WORK_DIR}
cd ${WORK_DIR}

echo "Job started: $(date)"
echo "Node: $(hostname)"
echo "Cores: ${SLURM_CPUS_PER_TASK}"

Rscript --vanilla WPW_analysis_v2.R \
  --tree_csv    ${DATA_DIR}/MEFIA_09.26.2024.csv \
  --cond_csv    ${DATA_DIR}/ME_COND.csv \
  --locs_csv    ${DATA_DIR}/secretlocs.csv \
  --zenodo_ws   ${ZENODO_WS} \
  --soil_dir    ${SOIL_DIR} \
  --terrain_tif ${DATA_DIR}/Maine_2023Stack_v2.tif \
  --out_dir     ${WORK_DIR}/output \
  --ncores      ${SLURM_CPUS_PER_TASK}

echo "Job finished: $(date)"
