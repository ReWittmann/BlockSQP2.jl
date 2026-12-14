using BlockOptStructures: continuity_rows, dependent_columns, is_system_link, nconstraints, nstages, nsystems
using LinearAlgebra: I
using Test
using Optimization.SciMLBase: successful_retcode

include("../../examples/lotka_multistage_Corleone.jl")

@testset "Two- and three-species fishery with Corleone" begin
    intervals = 20
    example = lotka_multistage_corleone_problem(; intervals)
    (; problem, layout, model) = example
    @test diff(BlockSQP2.compute_hessian_blocks(layout)) == vcat(1, fill(4, intervals - 1), fill(5, intervals))
    @test length(problem.lcons) == 7intervals - 3
    @test nsystems(layout) == 2
    link = only(k for k in 1:nstages(layout) if is_system_link(layout, k))
    link_rows = continuity_rows(layout, link)
    @test link_rows == (7(intervals - 1) + 1):(7(intervals - 1) + 4)
    variables, constraints = BlockSQP2.layout_permutations(layout)
    @test variables != eachindex(problem.u0)
    @test constraints != eachindex(problem.lcons)

    _, reconstruct = pack(default_vectorizer(), model.ps)
    residuals(x) = optimization_constraints(model, reconstruct(x))
    jacobian = ForwardDiff.jacobian(residuals, problem.u0)
    pattern = copy(problem.f.cons_jac_prototype)
    fill!(nonzeros(pattern), 1.0)
    @test maximum(abs, jacobian[iszero.(Matrix(pattern))]) ≤ 1.0e-12
    incoming = dependent_columns(layout, link)
    @test jacobian[link_rows, incoming] ≈ I

    reference = solve_lotka_multistage_corleone(example; options = BlockSQP2.Options(sparse = false, print_level = 0))
    @test successful_retcode(reference)
    @test reference.objective ≈ 1.5337534 atol = 5.0e-5
    @test maximum(abs, residuals(reference.u)) ≤ 2.0e-6
    full = BlockSQP2.Condenser(layout; jacobian_pattern = problem.f.cons_jac_prototype)
    for kwargs in ((; condenser = full), (; N_pcond = 3), (; N_pcond = 2, split_policy = :subsystems))
        condensed = solve_lotka_multistage_corleone(example; kwargs...)
        @test successful_retcode(condensed)
        @test condensed.objective ≈ reference.objective atol = 2.0e-6
        @test maximum(abs, residuals(condensed.u)) ≤ 2.0e-6
    end
end

@testset "Lotka fishery with a direct Corleone transition" begin
    intervals = 20
    example = lotka_multistage_corleone_problem(; intervals, lifted = false)
    (; problem, layout, model) = example
    @test diff(BlockSQP2.compute_hessian_blocks(layout)) == vcat(1, fill(4, intervals - 2), fill(5, intervals))
    @test nsystems(layout) == 1
    @test nstages(layout) == 2intervals - 1
    full = BlockSQP2.Condenser(layout; jacobian_pattern = problem.f.cons_jac_prototype)
    solution = solve_lotka_multistage_corleone(example; condenser = full)
    @test successful_retcode(solution)
    @test solution.objective ≈ 1.5337534 atol = 5.0e-5
    _, reconstruct = pack(default_vectorizer(), model.ps)
    @test maximum(abs, optimization_constraints(model, reconstruct(solution.u))) ≤ 2.0e-6
end

@testset "One shooting interval per phase" begin
    for lifted in (true, false)
        (; problem, layout) = lotka_multistage_corleone_problem(; intervals = 1, lifted)
        @test nconstraints(layout) == (lifted ? 4 : 0)
        @test last(BlockSQP2.compute_hessian_blocks(layout)) == length(problem.u0)
    end
end
