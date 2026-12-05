#!/bin/bash
set -euo pipefail
# Submit every archived calculation stage in dependency order. The property stages
# read the geometry that the frequency stage converged, so run them in this order.
for stage in optimization frequency static td_dft dynamic_shg; do
  for input in $(find "inputs/gaussian/${stage}" -name 'M*.gjf' | sort); do
    sbatch inputs/slurm_templates/gaussian_single_job.slurm "$input"
  done
done
