#!/bin/bash
# One array task of a thesis reproduction script: task $SGE_TASK_ID of examples/<script>.
# Submit from the login node, one array per script, e.g.
#   qsub -q scc -cwd -j y -pe smp 1 -l h_rt=04:00:00 -t 1-38 -N densityl25 \
#        examples/cluster/thesis_array.sh thesis_densityl25.jl
# The task counts and run times are in `examples/cluster/thesis_submit.sh`. When the array is
# done, `julia --project=examples examples/<script>.jl collect` joins the rows into
# examples/thesis_data/. PIMC_ROOT is the clone of the package (default: the one holding this
# script), THESIS_RUNS the directory of the raw rows.
#$ -S /bin/bash
export PIMC_ROOT=${PIMC_ROOT:-$HOME/pimc-runs/thesis/repo}
export THESIS_RUNS=${THESIS_RUNS:-$HOME/pimc-runs/thesis/runs}
export JULIA_NUM_THREADS=${NSLOTS:-1}
exec $HOME/.juliaup/bin/julia +1.13.4 --startup-file=no --project=$PIMC_ROOT/examples $PIMC_ROOT/examples/$1
