#!/bin/bash
#SBATCH --job-name=SET		#Name your job something original
#SBATCH --partition=gpu_p			#Use the GPU partition
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32			#If you use the default options, AlphaFold3 will run four simutaneous Jackhmmer processes with 8 CPUs each
#SBATCH --gres=gpu:1				#If you don’t care whether your job uses an A100 node or an H100 node (and there isn’t much difference in run time)…
#SBATCH --constraint=Milan|SapphireRapids	#…this is the easiest way to specify either one without accidentally using a P100 or L4, which lack sufficient device memory
#SBATCH --mem=60gb
#SBATCH --time=10:00:00
#SBATCH --output=../SET.%j.out
#SBATCH --error=../SET.%j.err
#SBATCH --mail-type=ALL
#SBATCH --mail-user=ry00555@uga.edu


cd $SLURM_SUBMIT_DIR
# Directories
INPUT_DIR="/scratch/ry00555/AlphaFold/input/AF3/SET"
OUTPUT_DIR="/scratch/ry00555/AlphaFold/output/AF3/SET"
MODEL_DIR="/home/ry00555/Research/AlphaFold3ModelParameters"        # where your AlphaFold3 parameters live
PUBLIC_DB="/db/AlphaFold3/20241114"                # Sapelo2 path for public database

mapfile -t FILES < <(ls $INPUT_DIR/*.json | sort)
file="${FILES[$1]}"

echo "Running: $(basename $file)"

singularity exec \
     --nv \
     --bind ${INPUT_DIR}:/root/af_input \
     --bind ${OUTPUT_DIR}:/root/af_output \
     --bind ${MODEL_DIR}:/root/models \
     --bind ${PUBLIC_DB}:/root/public_databases \
     /apps/singularity-images/alphafold-3.0.0.sif \
     python /app/alphafold/run_alphafold.py \
     --json_path=/root/af_input/$(basename $file) \
     --model_dir=/root/models \
     --db_dir=/root/public_databases \
     --output_dir=/root/af_output
