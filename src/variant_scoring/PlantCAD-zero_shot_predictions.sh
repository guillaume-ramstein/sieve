#!/bin/bash
#--------------------------------------------------------------------------#
# Job Specifications for GPU Usage
#--------------------------------------------------------------------------#
#SBATCH -p ghpc_gpu            # Name of the GPU partition
#SBATCH -N 1                   # Number of nodes (DO NOT CHANGE)
#SBATCH -n 5                   # Number of CPU cores
#SBATCH --mem=10240             # Memory in MiB 
#SBATCH --gres=gpu:1           # Request 1 GPU (DO NOT CHANGE)
#SBATCH -J zero_shot_job             # Job name
#SBATCH --output=slurm_%x_%A.out   # STDOUT file
#SBATCH --error=slurm_%x_%A.err    # STDERR file
#SBATCH -t 192:00:00             # Maximum job runtime (1 hour)

# Temporary directory creation for the job (DO NOT CHANGE)
TMPDIR=/scratch/$USER/$SLURM_JOBID
export TMPDIR
mkdir -p $TMPDIR

#=========================================================================#
# Your GPU Job
#=========================================================================#

# Activate Python virtual environment
#source /usr/lib/python3.11/venv/bin/activate

# Confirm that the virtual environment is active
#echo "Activated Python Virtual Environment: $(which python)"

eval "$($HOME/miniconda3/bin/conda shell.bash hook)"
conda activate /usr/home/qgg/camo/miniforge3/envs/mamba_env

# Execute your GPU workload
python /usr/home/qgg/camo/PlantCaduceus/PlantCaduceus-main/src/zero_shot_score.py \
    -input-vcf /usr/home/qgg/camo/PlantCaduceus/snps.combined.vcf \
    -input-fasta /usr/home/qgg/camo/PlantCaduceus/BdistachyonBd21_3_537_v1.0.fa \
    -output /usr/home/qgg/camo/PlantCaduceus/zeroshot_output.vcf \
    -model '/usr/home/qgg/camo/PlantCaduceus/PlantCaduceus_l32' \
    -device 'cuda:0'

#=========================================================================#
# Cleanup (DO NOT CHANGE)
#=========================================================================#
cd $SLURM_SUBMIT_DIR
rm -rf /scratch/$USER/$SLURM_JOBID
