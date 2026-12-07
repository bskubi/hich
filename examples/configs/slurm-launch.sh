#!/bin/bash
# Runs hich's Nextflow head job as a SLURM job of its own, so a run outlives your login
# session. The head job only submits and watches tasks: one CPU and a few GB suffice, but
# its time limit must cover the whole run.
#
#     sbatch slurm-launch.sh run.yaml
#
#SBATCH --job-name=hich
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=7-00:00:00
#SBATCH --output=hich-%j.log
# EDIT: #SBATCH --partition=long   (one that allows long jobs)
# EDIT: #SBATCH --account=mylab

set -euo pipefail
params=${1:?usage: sbatch slurm-launch.sh run.yaml}

# EDIT: activate hich's environment, e.g. one of:
#   eval "$(micromamba shell hook -s bash)"; micromamba activate hich
#   source "$(conda info --base)/etc/profile.d/conda.sh"; conda activate hich

# The head job's own memory: Nextflow's JVM.
export NXF_OPTS='-Xms1g -Xmx3g'

nextflow run hich -params-file "$params" -c slurm.config -resume -ansi-log false
