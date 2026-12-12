using BenchmarkTools: BenchmarkGroup, @benchmarkable

# The move timed and the workload it is timed on, one per code path: every move on a
# harmonic pair interaction (unpruned, all pairs), on a pruned contact table in two
# dimensions and on the squared Aziz table in three, the primitive Aziz action of bulk helium in
# three (bead terms: the pair sum of a window, of a whole worldline and of an insertion); the worm moves in the grand-canonical
# ensemble in a trap with an interaction (Gaussian insertion tail, pair action of a new
# worldline); Displace and Reshape under the Takahashi-Imada action (potential gradient at
# every bead) and, with a pair potential, the squared total force of every slice (Displace
# and Reshape, and the insertion of a worldline in the grand-canonical ensemble); Displace
# into hard cores (the pair sum ends at its first impossible link) and on the partial-wave
# sum of the inverse-square interaction in three dimensions.
const MOVE_CASES = (
    (Displace, :worm_N4_M16), (Reshape, :worm_N4_M16), (Permute, :pair_N2_M10),
    (OpenClose, :worm_N4_M16), (AdvanceRecede, :worm_N4_M16), (Swap, :worm_N4_M16),
    (Displace, :contact_N8_M20), (Reshape, :contact_N8_M20), (Permute, :contact_N8_M20),
    (OpenClose, :worm_contact_N4_M12), (AdvanceRecede, :worm_contact_N4_M12), (Swap, :worm_contact_N4_M12),
    (Displace, :helium_N4_M20), (Reshape, :helium_N4_M20), (Permute, :helium_N4_M20),
    (OpenClose, :helium_N4_M20), (AdvanceRecede, :helium_N4_M20), (Swap, :helium_N4_M20),
    (Displace, :helium_primitive_N64_M50), (Reshape, :helium_primitive_N64_M50), (OpenClose, :helium_primitive_N64_M50),
    (OpenClose, :grand_canonical_N2_M10), (AdvanceRecede, :grand_canonical_N2_M10), (Swap, :grand_canonical_N2_M10),
    (Displace, :takahashi_lattice_N16_M25), (Reshape, :takahashi_lattice_N16_M25),
    (Displace, :takahashi_pair_N3_M8), (Reshape, :takahashi_pair_N3_M8), (OpenClose, :takahashi_grand_canonical_pair_N2_M8),
    (Displace, :hardcore_N16_M20), (Displace, :inverse_square_N3_M8),
)

# Moves / <move> / <workload>: 1000 attempts of one move alone, started in the sector where it
# acts, on the thermalised start of the workload. The cost per attempt is the time divided by
# 1000. Every sample starts from a copy of the same configuration, moves and generator, so it
# runs the same trajectory and the minimum time is a property of the code alone.
function benchmark_moves!(SUITE::BenchmarkGroup, starts)
    for (M, name) in MOVE_CASES
        s, moves, _ = starts[name]
        move = only(filter(m -> m isa M, moves))
        start = deepcopy(s)
        to_sector!(start, deepcopy(moves), lone_sector(move))
        alone = (move,)
        SUITE["Moves"][string(nameof(M))][string(name)] =
            @benchmarkable measure!(x, mv, (); steps = 1_000) setup = (x = deepcopy($start); mv = deepcopy($alone)) evals = 1 seconds = 1
    end
    return SUITE
end
