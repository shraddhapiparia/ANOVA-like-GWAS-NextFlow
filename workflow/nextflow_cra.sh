#!/bin/bash -l
# SLURM driver job. Submit from workflow/ after editing params-file.yaml.
# Customize driver resources/account/partition for your cluster.
#SBATCH --job-name=gwas_nextflow
#SBATCH --output=gwas_driver_%j.log
#SBATCH --error=gwas_driver_%j.err
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --time=24:00:00

set -euo pipefail

# Optional scratch directory for this driver and every task:
#   GWAS_TMPDIR=/scratch/$USER sbatch nextflow_cra.sh
# Overrides "tmpdir" in params-file.yaml. Leave unset to use that value.
tmp_args=()
if [[ -n "${GWAS_TMPDIR:-}" ]]; then
    export TMPDIR="$GWAS_TMPDIR"
    mkdir -p "$TMPDIR"
    tmp_args=(--tmpdir "$GWAS_TMPDIR")
fi

if ! type module >/dev/null 2>&1; then
    source /etc/profile.d/modules.sh
fi
module load java/17
module load nextflow

cd "${SLURM_SUBMIT_DIR:-$PWD}"
[[ -f main.nf && -f params-file.yaml ]] || {
    echo "Submit this driver from workflow/." >&2
    exit 1
}

nextflow run main.nf -params-file params-file.yaml -profile slurm -resume \
    -with-trace -with-report -with-timeline \
    ${tmp_args[@]+"${tmp_args[@]}"}
