#!/bin/bash -l
#SBATCH -t 72:00:00
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=6gb
#SBATCH --mail-type=ALL  
#SBATCH --mail-user=
#SBATCH --job-name canimpute
#SBATCH -o %j.canimpute.out
#SBATCH -e %j.canimpute.err
#SBATCH -p 

set -e
source ~/.bashrc

conda activate snakemake
cd $SLURM_SUBMIT_DIR

# folders the container needs to see, separate multiple folders with commas
INPUT_DIR=/path/to/input/directory
PHASED_POP=/path/to/reference_panel/directory
# only needed if using your own fasta, linkage map or chr_rename_map, otherwise leave blank
REF_DIR=

snakemake -s canimpute.smk \
    --use-singularity \
    --singularity-args "-B $PWD,$INPUT_DIR,$PHASED_POP${REF_DIR:+,$REF_DIR}" \
    --profile profile/slurm/ \
    --configfile config.yaml \
    --rerun-triggers mtime \
    --keep-going

