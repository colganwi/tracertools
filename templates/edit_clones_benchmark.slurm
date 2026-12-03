#!/bin/bash
#SBATCH --job-name=edit_clones_benchmark  # friendly name for job
#SBATCH --nodes=1                 # ensure cpus are on one node
#SBATCH --ntasks=1                # run a single task
#SBATCH --cpus-per-task=16        # number of cpus/threads requested
#SBATCH --mem=8gb                 # memory requested
#SBATCH --time=1:00:00            # ~2 min per task at 16 threads
#SBATCH --partition=20            # partition (queue) to use
#SBATCH --output log/%x_%A_%a.out # name of output file
#SBATCH --array=0-11              # one task per configuration of tracertools.edit_clones_sim.BENCHMARK_GRID

# Benchmark edit-based clone calling (tracertools.edit_clones) on simulations calibrated to a real dataset.
# Each task simulates one grid configuration (g0 x n_tumors x eps) with 2 replicates, runs edit_clones and the
# peclonecallR-style baseline, and writes one CSV. Combine with:
#   python -c "import pandas as pd, glob; print(pd.concat(map(pd.read_csv, glob.glob('benchmark/*.csv'))) \
#              .groupby(['g0', 'n_tumors', 'eps', 'method']).mean(numeric_only=True).round(3))"

source activate tracertools

# Parameters
tdata="./tdata.h5td"     # h5td with a string character matrix in obsm[key]
key="characters"
out_dir="./benchmark"
reps=2

mkdir -p "$out_dir"
python - "$tdata" "$key" "$out_dir" "$reps" "$SLURM_ARRAY_TASK_ID" "$SLURM_CPUS_PER_TASK" <<'EOF'
import sys

import numba
import treedata as td

from tracertools.edit_clones_sim import BENCHMARK_GRID, benchmark

tdata, key, out_dir, reps, task, threads = sys.argv[1:]
numba.set_num_threads(int(threads))
chars = td.read_h5td(tdata).obsm[key]
cfg = BENCHMARK_GRID[int(task)]
print(cfg, flush=True)
df = benchmark(chars, grid=[cfg], reps=int(reps))
df.to_csv(f"{out_dir}/benchmark_{int(task):02d}.csv", index=False)
EOF
