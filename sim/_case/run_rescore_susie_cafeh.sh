#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --time=8:00:00
#SBATCH --mem=10Gb
#SBATCH --cpus-per-task=1
#SBATCH --array=1-200
#SBATCH --partition=main
#SBATCH --output=/scratch1/%u/locked_rescore_logs/%x-%A_%a.out
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=crui@usc.edu

# Locked scoring for SuSiE and CAFEH (docs/MASTER.md §9.1, 2026-09-28):
# SuSiE maximum PIP, CAFEH get_pip(), SuSiE credible-set size per signal.
# One gene per array task; every replicate of the sweep tag TAG found in the
# gene directory is rescored. TAG is passed with --export, e.g.
#   sbatch -M discovery --job-name=rs_sweep_N --export=ALL,TAG=sweep_N_final run_rescore_susie_cafeh.sh
# Valid for every sim family (shared sweeps, overspec_L, cts_strength,
# mixed-effects): replicates are found through their <prefix>.pip.tsv.
# Reads the persisted X/Y; writes only to OUTDIR on scratch.
#
# The log directory must exist: mkdir -p /scratch1/$USER/locked_rescore_logs

module purge
source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm_new
export PYTHONPATH=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_utils:$PYTHONPATH
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
CASEDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_case
IDX_file=/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv
OUTDIR=/scratch1/$USER/locked_rescore/$TAG

[ -n "$TAG" ] || { echo "TAG not set"; exit 1; }

read ID CHR SYMBOL P0 P1 <<< "$(sed "${NR}q;d" "$IDX_file")"
echo "${NR} ${ID} TAG=${TAG}"

mkdir -p "$OUTDIR"
cd "$DATADIR/$ID"

shopt -s nullglob
n=0
# The digit before ".$TAG" is the end of the seed; it keeps e.g. sweep_k_final
# from matching me_sweep_k_final.
for f in ${ID}_*[0-9]."${TAG}".pip.tsv; do
    prefix=${f%.pip.tsv}
    # overspec_L keeps X/Y under the prefix without the _Li<L_infer> field.
    data_prefix=$(echo "$prefix" | sed -E 's/_Li[0-9]+_/_/')
    python "$CASEDIR/rescore_susie_cafeh.py" "$prefix" "$OUTDIR" --data-prefix "$data_prefix"
    n=$((n + 1))
done
echo "rescored $n replicates for ${ID} ${TAG}"
[ "$n" -gt 0 ] || exit 1
