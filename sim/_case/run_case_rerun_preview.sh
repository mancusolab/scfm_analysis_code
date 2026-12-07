#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --time=8:00:00
#SBATCH --mem=10Gb
#SBATCH --cpus-per-task=1
#SBATCH --array=1-200
#SBATCH --partition=main
#SBATCH --output=/scratch1/%u/case_diagnostic_logs/preview-%x-%A_%a.out
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=crui@usc.edu

# CASE rerun PREVIEW for Figures 2 and 3 (docs/sim_case_rerun.md). One gene per
# array task, looping every parameter line of the sweep. Two variables select
# the work, passed with --export:
#   TAG  = sweep_k_final | sweep_c_final | calibration_baseline
#   WHAT = case  -> CASE with the null-SNP V, PIP = maximum over cell types
#          pips  -> SuSiE maximum PIP and CAFEH native PIP at the causal SNPs
# Reads the X/Y matrices persisted by the original sweep. Every output goes to
# OUTDIR on scratch; nothing in the sim data directory is written or removed.
#
#   sbatch -M discovery --job-name=case_k --export=ALL,TAG=sweep_k_final,WHAT=case run_case_rerun_preview.sh

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
CASEDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_case
IDXDIR=/project2/nmancuso_8/users/crui/scfm_analysis/idx_file
OUTDIR=/scratch1/$USER/case_rerun_preview/$TAG

# Seed multipliers follow the original launch scripts (MASTER §9.7).
case "$TAG" in
    sweep_k_final) params_set_file="$IDXDIR/sim_params_sweep_k_final.tsv"; MULT=7000 ;;
    sweep_c_final) params_set_file="$IDXDIR/sim_params_sweep_c_final.tsv"; MULT=4000 ;;
    calibration_baseline)
        params_set_file=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/calibration_baseline/params_calibration_baseline.tsv
        MULT=13000 ;;
    *) echo "unknown TAG: $TAG"; exit 1 ;;
esac

module purge
if [ "$WHAT" = "case" ]; then
    module load gcc/13.3.0
    module load r/4.4.2
elif [ "$WHAT" = "pips" ]; then
    source /home1/crui/anaconda3/etc/profile.d/conda.sh
    conda activate scfm_new
    export PYTHONPATH=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_utils:$PYTHONPATH
else
    echo "unknown WHAT: $WHAT"; exit 1
fi

IDX_file="$IDXDIR/200_genes_sampled.tsv"
total_lines=$(wc -l < "$params_set_file")

IDX=$NR
read ID CHR SYMBOL P0 P1 <<< "$(sed "${IDX}q;d" "$IDX_file")"
echo "${IDX} ${ID} TAG=${TAG} WHAT=${WHAT}"

mkdir -p "$OUTDIR"
cd "$DATADIR/$ID"

for LINE in $(seq 1 "$total_lines"); do
    read _N _L _k _c _rho_g _rho_y _h2g <<< "$(sed "${LINE}q;d" "$params_set_file")"
    h2g_string=$(echo $_h2g | tr -d '[] ' | tr ',' '_')
    seed=$((LINE * MULT + IDX))
    prefix="${ID}_${_N}_${_L}_${_k}_${_c}_${_rho_g}_${_rho_y}_${h2g_string}_${seed}.${TAG}"

    if [ "$WHAT" = "case" ]; then
        Rscript "$CASEDIR/run_CASE_on_sim_sweep_shared_nullV.r" \
            "${ID}" "$_N" "$_L" "$_k" "$_c" \
            "$_rho_g" "$_rho_y" "$h2g_string" "$seed" "$LINE" "$TAG" "$OUTDIR"
    elif [ "$TAG" = "calibration_baseline" ]; then
        python "$CASEDIR/run_pip_definitions_on_sim_sweep_shared.py" "$prefix" "$_L" "$OUTDIR" --all-snps
    else
        python "$CASEDIR/run_pip_definitions_on_sim_sweep_shared.py" "$prefix" "$_L" "$OUTDIR"
    fi
done
