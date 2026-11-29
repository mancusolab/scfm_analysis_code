#!/bin/bash
#SBATCH --account=nmancuso_8
#SBATCH --partition=debug
#SBATCH --time=0:45:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --job-name=fig_5methods
#SBATCH --output=/project2/nmancuso_8/users/crui/scfm_analysis_v2/real_data/08_method_comparison/logs/fig_5methods.%j.out
# Five-method eGene + credible-set-count figure (2026-10-10). Aggregates in the
# scfm_new conda env, plots with r/4.4.2. Writes only under
# real_data/08_method_comparison/output/five_methods/ plus a copy in output/real_data/.
set -euo pipefail
export TMPDIR=/scratch1/$USER/tmp; mkdir -p "$TMPDIR"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
ROOT=/project2/nmancuso_8/users/crui/scfm_analysis_v2
S=$ROOT/real_data/08_method_comparison/scripts
OUT_DIR=$ROOT/real_data/08_method_comparison/output/five_methods

module purge
set +u; source /home1/crui/anaconda3/etc/profile.d/conda.sh; conda activate scfm_new; set -u
echo "== aggregate"
OUT_DIR=$OUT_DIR python "$S/aggregate_5methods_egenes_cscount.py"
set +u; conda deactivate; set -u

module purge
module load gcc/13.3.0 r/4.4.2
export R_LIBS_USER=$HOME/R/scfm_v2_libs/4.4:$HOME/R/x86_64-pc-linux-gnu-library/4.4
echo "== plot"
IN_DIR=$OUT_DIR OUT=$OUT_DIR/figures/methods_5methods_egenes_cscount.png Rscript "$S/plot_5methods_egenes_cscount.R"
cp "$OUT_DIR/figures/methods_5methods_egenes_cscount.png" "$ROOT/output/real_data/"
ls -la "$OUT_DIR/figures/"
