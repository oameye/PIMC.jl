# Figure "densityl25" of arXiv:2406.03959 (Ch. 5): density of bosons in the ring lattice of
# field norm 25 at the depths V₀ = 10, 6, 4 and coupling g = 2, with the superfluid fraction,
# in the commensurate box of the thesis density (see `ring_lattice_density.jl`).
# Run: julia --project=examples examples/thesis_densityl25.jl
include("ring_lattice_density.jl")
thesis_figure(25)
