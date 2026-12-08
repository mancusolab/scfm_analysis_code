#!/bin/sh
#SBATCH --time=12:00:00
#SBATCH --mem=6Gb
#SBATCH --array=1-200
#SBATCH --partition=conti

source /home1/crui/anaconda3/etc/profile.d/conda.sh
conda activate scfm_new
export PYTHONPATH=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/_utils:$PYTHONPATH

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
SCRIPTDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/calibration_baseline

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
params_set_file="$SCRIPTDIR/params_calibration_baseline.tsv"
total_lines=$(wc -l < "$params_set_file")

IDX=$NR
read ID CHR SYMBOL P0 P1 <<< "$(sed "${IDX}q;d" "$IDX_file")"
echo "${IDX} ${ID}"

cd "$DATADIR/$ID"
rm -f ${ID}*.calibration_baseline.*.tsv

for LINE in $(seq 1 "$total_lines"); do
    read _N _L _k _c _rho_g _rho_y _h2g <<< "$(sed "${LINE}q;d" "$params_set_file")"
    # Seed multiplier 13000 (§9.7 registry, calibration_baseline slot)
    seed=$((LINE * 13000 + IDX))

    # No --pcf flag: pcf=None disables the prior-covariance filter.
    # Per §1, pcf=0.8 is a no-op atop check_null=0 (verified on a
    # 100-gene pilot); the calibration figure runs without it for a
    # cleaner setup.
    python "$SCRIPTDIR/sim_pheno_calibration_baseline.py" \
        "$DATADIR/${ID}/${ID}" \
        "$_N" "$_L" "$_k" "$_c" \
        "$_rho_g" "$_rho_y" "$_h2g" \
        "$seed" "$LINE" "calibration_baseline"
done
