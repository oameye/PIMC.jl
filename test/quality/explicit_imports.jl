using PathIntegralMonteCarlo, ExplicitImports, Test

@testset "ExplicitImports" begin
    # @enumx generates the Sector, CutoffMode and Parameter submodules, which have no source to analyse.
    generated = (; allow_unanalyzable = (PathIntegralMonteCarlo.Sector, PathIntegralMonteCarlo.CutoffMode, PathIntegralMonteCarlo.Parameter))
    test_explicit_imports(PathIntegralMonteCarlo; no_implicit_imports = generated, no_stale_explicit_imports = generated)
end
