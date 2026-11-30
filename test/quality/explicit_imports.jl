using PIMC, ExplicitImports, Test

@testset "ExplicitImports" begin
    # Optim does not mark `minimizer` public although it is its documented accessor.
    test_explicit_imports(PIMC; all_explicit_imports_are_public = (; ignore = (:minimizer,)))
end
