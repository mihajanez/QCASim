#!/usr/bin/env bash
# Scaling of a single simulation with the number of threads: simulates each
# design once per thread count, inside one allocation, and appends a line per
# run to <output dir>/threads.tsv (node, architecture, design, cells, threads,
# wall time, iterations and an MD5 of the simulated data, which must be the
# same for every thread count).
#
#   sbatch -p amd -c 64 --exclusive qcasim-threads.sbatch <output dir> "1 2 4 8 16 32 64" a.qcd [b.qcd ...]
#
# Only designs whose model updates cells in parallel use more than one thread
# (simultaneous update order of the ICHA and bistable models, coherence vector
# model with at least 2048 cells); the others serve as a single-thread reference.
#SBATCH --job-name=qcasim-threads
#SBATCH --cpus-per-task=64
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=qcasim-threads_%j.out
set -euo pipefail

OUT=${1:?usage: sbatch qcasim-threads.sbatch <output dir> "<thread counts>" <design.qcd>...}
THREADS=${2:?thread counts, e.g. "1 2 4 8 16 32 64"}
shift 2
HPC_DIR=${QCASIM_HPC_DIR:-${SLURM_SUBMIT_DIR:-$PWD}}
[[ -f $HPC_DIR/qcasim-env.sh ]] || HPC_DIR=$HOME/QCASim/hpc/frida
# shellcheck source=qcasim-env.sh
source "$HPC_DIR/qcasim-env.sh"
BIN=$(qcasim_binary)
mkdir -p "$OUT"
TABLE=$OUT/threads.tsv
[[ -f $TABLE ]] || printf 'node\tarch\tcpu\tversion\tdesign\tcells\tthreads\twall_s\titerations\tdata_md5\n' > "$TABLE"
CPU=$(lscpu | sed -n 's/^Model name: *//p' | head -1)
VERSION=$("$BIN" --version | awk '{print $NF}')
WORK_DIR=$(mktemp -d "${TMPDIR:-/tmp}/qcasim-threads.XXXXXX")
trap 'rm -rf "$WORK_DIR"' EXIT

for design in "$@"; do
    name=$(basename "${design%.*}")
    cells=$(grep -o '"typ"' "$design" | wc -l)
    for t in $THREADS; do
        (( t <= ${SLURM_CPUS_PER_TASK:-$t} )) || continue
        result=$WORK_DIR/$name-$t.qcs
        start=$(date +%s%N)
        RAYON_NUM_THREADS=$t "$BIN" sim "$design" -o "$result" > "$WORK_DIR/$name-$t.log" 2>&1
        end=$(date +%s%N)
        md5=$(tar -xOf "$result" DATA.bin | md5sum | cut -d' ' -f1)
        iterations=$(tar -xOf "$result" METADATA.json | grep -o '"total_iterations": *[0-9]*' | grep -o '[0-9]*$' || true)
        ms=$(( (end - start) / 1000000 ))
        wall=$(printf '%d.%03d' $((ms / 1000)) $((ms % 1000)))
        printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$(hostname)" "$(uname -m)" "$CPU" "$VERSION" \
            "$name" "$cells" "$t" "$wall" "$iterations" "$md5" | tee -a "$TABLE"
        rm -f "$result"
    done
done
