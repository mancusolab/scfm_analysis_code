#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --time=6:00:00
#SBATCH --mem=10Gb
#SBATCH --cpus-per-task=1
#SBATCH --array=1-200
#SBATCH --partition=main
#SBATCH --output=/scratch1/%u/case_diagnostic_logs/preview-%x-%A_%a.out
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=crui@usc.edu

# CASE cell-type activity PREVIEW (docs/sim_case_rerun.md): CASE with the
# null-SNP V on the cell-type-activity replicates behind the cell-type strips.
# One gene per array task, looping the parameter lines. TAG, passed with
# --export, selects the campaign:
#   ctact_sweepk -> Figure 2 "cell type power"   (sweep_k grid, seed mult 14000)
#   ctfdr        -> Figure 3 cell-type FDR/power (membership grid, lines 1-4,
#                   seed mult 12000)
# Reads the X/Y persisted by the original Python leg. Every output goes to
# OUTDIR on scratch; nothing in the sim data directory is written or removed.
#
#   sbatch -M discovery --job-name=ctact_k --export=ALL,TAG=ctact_sweepk run_ctact_case_rerun_preview.sh

module purge
module load gcc/13.3.0
module load r/4.4.2

export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
CASEDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_case
IDXDIR=/project2/nmancuso_8/users/crui/scfm_analysis/idx_file
OUTDIR=/scratch1/$USER/case_rerun_preview/$TAG

case "$TAG" in
    ctact_sweepk) params_set_file="$IDXDIR/sim_params_sweep_k_final.tsv"
                  MULT=14000; total_lines=$(wc -l < "$params_set_file") ;;
    ctfdr)        params_set_file="$IDXDIR/sim_params_celltype_membership.tsv"
                  MULT=12000; total_lines=4 ;;
    *) echo "unknown TAG: $TAG"; exit 1 ;;
esac

IDX=$NR
read ID CHR SYMBOL P0 P1 <<< "$(sed "${IDX}q;d" "$IDXDIR/200_genes_sampled.tsv")"
echo "${IDX} ${ID} TAG=${TAG}"

mkdir -p "$OUTDIR"
cd "$DATADIR/$ID"

for LINE in $(seq 1 "$total_lines"); do
    read _N _L _k _c _rho_g _rho_y _h2g <<< "$(sed "${LINE}q;d" "$params_set_file")"
    seed=$((LINE * MULT + IDX))

    Rscript "$CASEDIR/run_ctact_case_nullV.r" \
        "$DATADIR/${ID}/${ID}" \
        "$_N" "$_L" "$_k" "$_c" \
        "$_rho_g" "$_rho_y" "$_h2g" \
        "$seed" "$LINE" "$TAG" "$OUTDIR"
done
