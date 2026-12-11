#!/bin/bash
export PATH=$HOME/.juliaup/bin:$PATH
cd ~/pimc-runs/thesis
mkdir -p logs
cat tasks.txt | xargs -P 32 -L 1 bash -c 'nice -n 10 julia +1.13.4 --startup-file=no --project=code/examples driver.jl "$@" > logs/$(echo "$@" | tr " " "_").log 2>&1' _
