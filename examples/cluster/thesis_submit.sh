#!/bin/bash
# Submit every thesis reproduction array from the login node (run once the package is
# precompiled: julia --project=examples -e 'using Pkg; Pkg.instantiate(); using PIMC').
# Task counts follow the task lists of the scripts; h_rt is the longest task with margin.
cd "$(dirname "$0")/../.."
mkdir -p "$HOME/pimc-runs/thesis/logs"
sub() { qsub -q scc -cwd -j y -o "$HOME/pimc-runs/thesis/logs/" -pe smp 1 -l h_rt=$1 -t 1-$2 -N $3 examples/cluster/thesis_array.sh $4; }
sub 06:00:00 38 dl25 thesis_densityl25.jl
sub 12:00:00 54 dl65 thesis_densityl65.jl
sub 01:00:00 30 e1 thesis_energy_trapped_boson.jl
sub 12:00:00 28 eT thesis_energy_trapped_bosons_temperature.jl
sub 02:00:00 16 acc thesis_acceptance_ratios.jl
sub 01:00:00 8 gs thesis_ground_state_density.jl
sub 02:00:00 72 sec thesis_sector_ratio.jl
sub 02:00:00 144 hist thesis_energy_histogram.jl
sub 04:00:00 78 nn thesis_particle_number.jl
