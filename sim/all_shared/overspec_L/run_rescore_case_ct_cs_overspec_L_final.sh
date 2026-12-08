#!/bin/sh
#SBATCH --time=2:00:00
#SBATCH --mem=8Gb
#SBATCH --array=1-200
#SBATCH --partition=conti

# Stage 2c (CASE) -- per-cell-type CS counts for overspec_L_final from the
# persisted M x C posterior. One gene per array task; no CASE refit.

module purge
module load gcc/13.3.0
module load r/4.4.2

NR=${SLURM_ARRAY_TASK_ID:-$1}

DATADIR=/project2/nmancuso_8/users/crui/scfm_analysis/sim_data/200G
SCRIPTDIR=/project2/nmancuso_8/users/crui/scfm_analysis_v2/sim/all_shared/overspec_L

IDX_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/200_genes_sampled.tsv"
params_set_file="/project2/nmancuso_8/users/crui/scfm_analysis/idx_file/sim_params_overspec_L_final.tsv"

IDX=$NR
read ID CHR SYMBOL P0 P1 <<< "$(sed "${IDX}q;d" "$IDX_file")"
echo "${IDX} ${ID}"

cd $DATADIR/$ID
rm -f ${ID}*.overspec_L_final.case.ct_cs.tsv

read _N _L_sim _L_infer1 _k _c _rho_g _rho_y _h2g <<< "$(sed "1q;d" "$params_set_file")"
L_infer_all=$(cut -f3 "$params_set_file" | paste -sd, -)
h2g_string=$(echo $_h2g | tr -d '[] ' | tr ',' '_')
seed=$((15500 + IDX))

Rscript "$SCRIPTDIR/rescore_case_ct_cs_overspec_L.r" \
    "${ID}" "$_N" "$_L_sim" "$L_infer_all" "$_k" "$_c" \
    "$_rho_g" "$_rho_y" "$h2g_string" "$seed" "1" "overspec_L_final"
