#!/bin/bash
#SBATCH --job-name=SET #change this line for record keeping
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8gb
#SBATCH --time=1:00:00
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=ry00555@uga.edu
#SBATCH --output=AF3_Pool_Scraper.%j.out
#SBATCH --error=AF3_Pool_Scraper.%j.err

#EAF3KEY_CSV="/scratch/ry00555/EpigeneticMemoryPaper2026/AlphaFold3/PooledPPI/EAF3_AF3_PooledJSONs/EAF3_pool_key_scraper_lower.csv"
#EAF3BASE_DIR="/scratch/ry00555/EpigeneticMemoryPaper2026/AlphaFold3PPI/EAF3_AF3_PooledJSON_output"
#EAF3OUTPUT_CSV="/scratch/ry00555/EpigeneticMemoryPaper2026/AlphaFold3/PooledPPI/EAF3_AF3_ipTM_scores.csv"
SCRIPTS_DIR="/home/ry00555/Research/FungiCutAndRun"
KEY_CSV="/scratch/ry00555/AlphaFold/input/AF3/SET/SET_octamer_key.csv"
BASE_DIR="/scratch/ry00555/AlphaFold/output/AF3/SET"
OUT_DIR="/scratch/ry00555/AlphaFold/output/AF3/SET"

echo "SET (row-index 1)..."
 python3 ${SCRIPTS_DIR}/CoAIP_extract_FINAL.py \
     $KEY_CSV $BASE_DIR ${OUT_DIR}/SETvariants_HistoneOct_ipTM.csv --row-index 1
#
#     echo "SUZ12 (row-index 2)..."
#     python3 ${SCRIPTS_DIR}/AF3pool_scraper_v1.py \
#         $KEY_CSV $BASE_DIR ${OUT_DIR}/PRC2_AF3_SUZ12_ipTM_scores.csv --row-index 2
#
#     echo "EED (row-index 3)..."
#     python3 ${SCRIPTS_DIR}/AF3pool_scraper_v1.py \
#         $KEY_CSV $BASE_DIR ${OUT_DIR}/PRC2_AF3_EED_ipTM_scores.csv --row-index 3

echo "Done!"

#eaf3
#python3 ${SCRIPTS_DIR}/AF3pool_scraper_v1.py $KEY_CSV $BASE_DIR $OUTPUT_CSV --row-index 1

echo "Done! Scores written to $OUTPUT_CSV"
