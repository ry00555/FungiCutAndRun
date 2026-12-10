#!/bin/bash
#SBATCH --job-name=SET		#Name your job something original
#SBATCH --partition=gpu_p			#Use the GPU partition
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32			#If you use the default options, AlphaFold3 will run four simutaneous Jackhmmer processes with 8 CPUs each
#SBATCH --gres=gpu:1				#If you don’t care whether your job uses an A100 node or an H100 node (and there isn’t much difference in run time)…
#SBATCH --constraint=Milan|SapphireRapids	#…this is the easiest way to specify either one without accidentally using a P100 or L4, which lack sufficient device memory
#SBATCH --mem=60gb
#SBATCH --time=3:00:00
#SBATCH --output=../SET.%j.out
#SBATCH --error=../SET.%j.err
#SBATCH --mail-type=FAILED
#SBATCH --mail-user=ry00555@uga.edu

cd $SLURM_SUBMIT_DIR

INPUT_DIR="/scratch/ry00555/AlphaFold/input/AF3/SET"
DONE_DIR="/scratch/ry00555/AlphaFold/input/AF3/SET/done"
OUTPUT_DIR="/scratch/ry00555/AlphaFold/output/AF3/SET"
MODEL_DIR="/home/ry00555/Research/AlphaFold3ModelParameters"
PUBLIC_DB="/db/AlphaFold3/20241114"

mkdir -p $DONE_DIR logs

file=$1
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

# Move completed JSON to done/
if [ $? -eq 0 ]; then
    mv $file $DONE_DIR/
    echo "SUCCESS: $(basename $file) moved to done/"
else
    echo "FAILED: $(basename $file) stays in input/ for retry"
fi

# Submit next available JSON if any remain
next=$(ls $INPUT_DIR/*.json 2>/dev/null | head -1)
if [ -n "$next" ]; then
    echo "Submitting next job: $(basename $next)"
    sbatch AlphaFold3.sh $next
else
    echo "All predictions complete."
fi
