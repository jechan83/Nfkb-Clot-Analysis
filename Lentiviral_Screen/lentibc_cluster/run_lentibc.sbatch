#!/bin/bash
# lentibc on a full BAM.  Submit FROM THIS DIRECTORY:   sbatch run_lentibc.sbatch
#   BAM=/other/final.bam sbatch run_lentibc.sbatch              (override the BAM)
#   OUT=out_x WHITELIST=my_barcodes.tsv.gz sbatch run_lentibc.sbatch
# The first run parses the BAM and saves the collapsed molecules to $CACHE. A later run with the same
# CACHE (e.g. a different cell list) skips the BAM entirely and finishes in minutes.
#SBATCH --job-name=lentibc
#SBATCH --cpus-per-task=12          # main process + samtools threads + NPROC parse workers
#SBATCH --mem=96G                   # the previous full run fit in this request; raise it if OOM-killed
#SBATCH --time=08:00:00             # measured about 0.2M reads/s -> roughly 1 h for 644M reads; generous on purpose
#SBATCH --output=lentibc_%j.log
##SBATCH --mail-user=UPDATE EMAIL
##SBATCH --partition=

set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$(dirname "$0")}"      # sbatch runs a copy of this script, so use the submit directory

# --- Python environment. A batch job does NOT inherit your interactive `conda activate`, so choose ONE:
#  (a) put the environment's bin first on PATH (simplest; also finds samtools if it is installed there):
#        ENV_BIN=/home/chanj8/.conda/envs/part2a-depertpy/bin sbatch run_lentibc.sbatch
#  (b) or edit the next line, e.g. ENV_BIN=/home/<you>/.conda/envs/<env>/bin
ENV_BIN=${ENV_BIN:-/home/chanj8/.conda/envs/part2a-depertpy/bin}
#  (c) or activate here:  source <conda base>/etc/profile.d/conda.sh && conda activate <env>   |   module load samtools python
[ -n "$ENV_BIN" ] && export PATH="$ENV_BIN:$PATH"
echo "python: $(command -v python)   samtools: $(command -v samtools || echo MISSING)"
python -c "import numpy, pandas, scipy, sklearn, matplotlib" 2>/dev/null || {
  echo "ERROR: this python lacks numpy/pandas/scipy/scikit-learn/matplotlib. A batch job needs the environment activated (see above)." >&2; exit 1; }
command -v samtools >/dev/null || { echo "ERROR: samtools not found on PATH (install it in the environment or load the module)." >&2; exit 1; }

#RUNPREFIX="Library1/cDNA-B"
BAM=${BAM:-/common/chanj8lab/users/chanj8/data/LUAD/${RUNPREFIX}/final.bam}
HASHES=${HASHES:-data/barcodes.csv}
WHITELIST=${WHITELIST:-data/${RUNPREFIX}/barcodes.tsv.gz}   # Cell Ranger filtered barcodes (9,206 cells); data/cellwhitelist0.txt = the 7,114-cell subset used first
OUT=${OUT:-out_${RUNPREFIX}}
CACHE=${CACHE:-$OUT/molecules.pkl.gz}
NPROC=${NPROC:-10}

python run_tests.py                                # fail fast if the environment is broken
mkdir -p "$OUT"
if [ -s "$CACHE" ]; then
  echo "using cached molecules: $CACHE (BAM not read)"
  SRC=(--molecules "$CACHE")
else
  [ -s "$BAM" ] || { echo "ERROR: BAM not found or empty: $BAM" >&2; exit 1; }
  SRC=(--bam "$BAM" --nproc "$NPROC" --save-molecules "$CACHE")
fi
python -m lentibc "${SRC[@]}" --hashes "$HASHES" --whitelist "$WHITELIST" --out "$OUT"
python -m lentibc.evaluate --run "$OUT" --sim-cells 2000    # optional: method comparison + plots
[ -d out_final ] && python examples/compare_runs.py out_final "$OUT" || true   # old vs new, if the old run is here
echo "done. adata-ready table: $OUT/cell_annotations.csv"
