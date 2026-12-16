# Two interacting bosons in a 2D harmonic trap run through Carlo.jl (PIMCCarloExt).
#
# Run on one core:
#   julia --project=examples/carlo examples/carlo/two_boson_trap.jl run --single
# Run with MPI (e.g. 4 ranks):
#   mpiexec -n 4 julia --project=examples/carlo examples/carlo/two_boson_trap.jl run
# Inspect results after completion:
#   using Carlo.ResultTools; ResultTools.dataframe("two_boson_trap.results.json")

using Carlo
using Carlo.JobTools
using PathIntegralMonteCarlo

tm = TaskMaker()
tm.thermalization = 2_000
tm.sweeps = 20_000
tm.binsize = 100
tm.steps_per_sweep = 16

tm.potential = "harmonic"
tm.k = 1.0
tm.interaction = "harmonic"
tm.κ = 1.0
tm.N = 2
tm.M = 8
tm.dim = 2
tm.L = 16.0
tm.initial_extent = 2.0
tm.seed = 42

for β in (1.0, 2.0)
    task(tm; β = β)
end

job = JobInfo(
    joinpath(@__DIR__, "two_boson_trap"),
    carlo_mc();
    checkpoint_time = "00:05:00",
    run_time = "00:10:00",
    tasks = make_tasks(tm),
)

Carlo.start(job, isempty(ARGS) ? ["run", "--single"] : ARGS)
