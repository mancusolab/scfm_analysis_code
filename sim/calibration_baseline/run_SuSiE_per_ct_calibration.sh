#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --time=1:00:00
#SBATCH --mem=8Gb
#SBATCH --cpus-per-task=1
#SBATCH --array=1-200
#SBATCH --partition=main
#SBATCH --output=/scratch1/%u/case_diagnostic_logs/susie_ct-%A_%a.out

# Per-cell-type SuSiE PIPs for the calibration baseline (docs/sim_case_rerun.md).
# One gene per array task. Reads the X/Y matrices persisted by Stage 1 and
# writes <gene>.susie_per_ct.tsv to OUTDIR; nothing in the sim data directory
# is modified. Environment as in run_sim_calibration_baseline.sh.

module purge
source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm_new
export PYTHONPATH=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_utils:$PYTHONPATH

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
SCRIPTDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/calibration_baseline
OUTDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/results/sim_calibration_baseline/case_diagnostics/susie_per_ct

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
params_set_file="$SCRIPTDIR/params_calibration_baseline.tsv"

IDX=$NR
read ID CHR SYMBOL P0 P1 <<< "$(sed "${IDX}q;d" "$IDX_file")"
echo "${IDX} ${ID}"

mkdir -p "$OUTDIR"
cd "$DATADIR/$ID"

LINE=1
read _N _L _k _c _rho_g _rho_y _h2g <<< "$(sed "${LINE}q;d" "$params_set_file")"
h2g_string=$(echo $_h2g | tr -d '[] ' | tr ',' '_')
seed=$((LINE * 13000 + IDX))
prefix="${ID}_${_N}_${_L}_${_k}_${_c}_${_rho_g}_${_rho_y}_${h2g_string}_${seed}.calibration_baseline"

python "$SCRIPTDIR/run_SuSiE_per_ct_calibration.py" "$prefix" "$_L" "$ID" "$OUTDIR"
