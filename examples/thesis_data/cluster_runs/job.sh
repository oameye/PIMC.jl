#!/bin/bash
#$ -S /bin/bash
#$ -cwd
#$ -j y
#$ -o logs/
#$ -q long
#$ -l h_rt=12:00:00
export PATH=$HOME/.juliaup/bin:$PATH
export JULIA_NUM_THREADS=1
line=$(sed -n "${SGE_TASK_ID}p" $TASKS)
cd ~/pimc-runs/thesis
nice -n 10 julia +1.13.4 --startup-file=no --project=code/examples driver.jl $line
