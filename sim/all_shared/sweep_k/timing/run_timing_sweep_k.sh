#!/bin/bash
#SBATCH --time=4:00:00
#SBATCH --mem=10Gb
#SBATCH --array=1-200
#SBATCH --partition=conti

# Per-gene runtime benchmark for the 4 individual-level methods
# (scFM / SuSiE / CAFEH / mvSuSiE) on the persisted sweep_k_final X.sim/Y.sim,
# one gene per task, all 5 k-values. CASE timing is parsed separately from its
# own run logs (extract_case_timing.sh). Outputs per-gene timing TSVs into
# timing/results/ for concat + plot.

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
TIMEDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/all_shared/sweep_k/timing
OUTDIR=$TIMEDIR/results
mkdir -p "$OUTDIR"

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
read ID CHR SYMBOL P0 P1 <<< "$(sed "${NR}q;d" "$IDX_file")"
echo "task ${NR} -> gene ${ID}"

GENEDIR="$DATADIR/$ID"

# --- Python methods: scFM / SuSiE / CAFEH (conda env) ---
source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm_new
export PYTHONPATH=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_utils:$PYTHONPATH
python "$TIMEDIR/time_baseline_methods.py" "$GENEDIR" "$ID" "$OUTDIR/${ID}.timing_baseline.tsv"
conda deactivate

# --- mvSuSiE (R module env) ---
module purge
module load gcc/13.3.0
module load r/4.4.2
Rscript "$TIMEDIR/time_mvsusie.r" "$GENEDIR" "$ID" "$OUTDIR/${ID}.timing_mvsusie.tsv"

echo "done gene ${ID}"
