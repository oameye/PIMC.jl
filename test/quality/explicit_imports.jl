using PIMC, ExplicitImports, Test

@testset "ExplicitImports" begin
    # @enumx generates the IntegerLattice and Sector submodules, which have no source to analyse.
    generated = (; allow_unanalyzable = (PIMC.IntegerLattice, PIMC.Sector))
    test_explicit_imports(PIMC; no_implicit_imports = generated, no_stale_explicit_imports = generated)
end
