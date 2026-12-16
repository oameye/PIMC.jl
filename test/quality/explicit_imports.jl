using PIMC, ExplicitImports, Test

@testset "ExplicitImports" begin
    # @enumx generates the Sector, CutoffMode and Parameter submodules, which have no source to analyse.
    generated = (; allow_unanalyzable = (PIMC.Sector, PIMC.CutoffMode, PIMC.Parameter))
    test_explicit_imports(PIMC; no_implicit_imports = generated, no_stale_explicit_imports = generated)
end
