#!/bin/sh
#SBATCH --time=24:00:00
#SBATCH --mem=10Gb
#SBATCH --array=1-200
#SBATCH --partition=conti

# Stage 2b -- CASE for overspec_L_final. One gene per array task.
#
# Unlike the other sweeps, this does NOT loop the parameter lines: CASE()
# has no effect-count parameter, so its fit is identical across all four
# L_infer arms of a gene. The runner is called ONCE with the full L_infer
# grid and emits per-arm metric files from a single fit -- 1/4 the compute
# of a per-arm loop, with byte-identical output.
#
# Seed must match run_overspec_L_final.sh (15500 + IDX) so the shared X/Y
# filenames resolve.

module purge
module load gcc/13.3.0
module load r/4.4.2

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
SCRIPTDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/all_shared/overspec_L

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
params_set_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/sim_params_overspec_L_final.tsv"

IDX=$NR
params=$(sed "${IDX}q;d" "$IDX_file")
echo "${IDX} ${params}"
read ID CHR SYMBOL P0 P1 <<< "$params"

cd $DATADIR/$ID

# Idempotent: clear any prior CASE metric files for this tag before rerunning.
rm -f ${ID}*.overspec_L_final.case.*.tsv

# Fixed params come from line 1; the L_infer grid is column 3 over all lines.
read _N _L_sim _L_infer1 _k _c _rho_g _rho_y _h2g <<< "$(sed "1q;d" "$params_set_file")"
L_infer_all=$(cut -f3 "$params_set_file" | paste -sd, -)

h2g_string=$(echo $_h2g | tr -d '[] ' | tr ',' '_')
seed=$((15500 + IDX))

echo "Running CASE once for overspec_L_final, arms L_infer={${L_infer_all}}..."

Rscript "$SCRIPTDIR/run_CASE_on_sim_overspec_L.r" \
    "${ID}" "$_N" "$_L_sim" "$L_infer_all" "$_k" "$_c" \
    "$_rho_g" "$_rho_y" "$h2g_string" "$seed" "1" "overspec_L_final"
