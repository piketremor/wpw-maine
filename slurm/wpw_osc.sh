#!/bin/bash
#SBATCH --job-name=wpw_analysis
#SBATCH --account=PUOM0025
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
WORK_DIR=/fs/ess/PUOM0025/wpw-maine
ZENODO_WS=/users/PUOM0008/premerm/deliverables/zenodo_ws_v1
SOIL_DIR=/fs/ess/PUOM0025/premerm/NF_pipeline/11_properties_20m_final
FIA_DIR=/fs/scratch/PUOM0008/crsfaaron/fia_datamart_20261221

mkdir -p ${WORK_DIR}
cd ${WORK_DIR}

echo "Job started: $(date)"
echo "Node: $(hostname)"
echo "Cores: ${SLURM_CPUS_PER_TASK}"

Rscript --vanilla ${WORK_DIR}/analysis/WPW_analysis_v2.R \
  --tree_csv    ${FIA_DIR}/ME_TREE.csv \
  --cond_csv    ${FIA_DIR}/ME_COND.csv \
  --locs_csv    /users/PUOM0008/premerm/fia_restricted/secretlocs.csv \
  --zenodo_ws   ${ZENODO_WS} \
  --soil_dir    ${SOIL_DIR} \
  --terrain_tif /fs/scratch/PUOM0008/premerm/dsm_inputs/Maine_2023Stack_v2.tif \
  --out_dir     ${WORK_DIR}/output \
  --ncores      ${SLURM_CPUS_PER_TASK}

echo "Job finished: $(date)"
