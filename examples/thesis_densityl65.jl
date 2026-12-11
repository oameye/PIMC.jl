# Figure "densityl65" of arXiv:2406.03959 (Ch. 5): density of bosons in the ring lattice of
# field norm 65 at the depths V₀ = 10, 6, 4 and the couplings g̃ = 2 and 20, with the local
# and global superfluid fraction, in the commensurate box of the thesis density (see
# `ring_lattice_density.jl`). The chains are 54 jobs, the cold ones of two hours: run on the cluster
# (`cluster/thesis_array.sh`), then `julia --project=examples examples/thesis_densityl65.jl collect`.
include("thesis_ring_lattice.jl")
ring_lattice_figure(65)
