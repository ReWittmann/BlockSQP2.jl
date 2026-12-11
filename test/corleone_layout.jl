using BlockOptStructures: analyze, continuity_rows, dependent_columns, nstages
using BlockSQP2, Corleone, ForwardDiff, Optimization, OrdinaryDiffEqTsit5, Test
using LinearAlgebra: I

@testset "Corleone state matchings with a shared lookup" begin
    # States 1 and 3 share a lookup. Corleone packs them before state 2,
    # while the boundary residuals follow physical state order.
    function dynamics(u, p, t)
        return fill(prod(u), 3)
    end
    ode = ODEProblem(dynamics, fill(0.1, 3), (0.0, 2.0), Float64[])
    shooting = ShootingLayer(
        ode, Tsit5(),
        Tunable([1, 3]; kind = Val(:variable)) => [1.0],
        Tunable(2; kind = Val(:variable)) => [0.0, 1.0]
    )
    model = CorleoneDynamicOptProblem(shooting, :(u₁(2.0)))
    cons_jac_prototype = Corleone.constraint_jacobian_sparsity(model)
    lag_hess_prototype = Corleone.lagrangian_hessian_sparsity(model)
    problem = OptimizationProblem(
        model, AutoForwardDiff(); function_kwargs = (; cons_jac_prototype, lag_hess_prototype)
    )
    layout = analyze(model, problem; global_columns = :none)
    @test nstages(layout) == 2
    variables, constraints = BlockSQP2.layout_permutations(layout)
    @test variables == [3, 1, 4, 2]
    @test constraints == 1:3
    @test BlockSQP2.compute_hessian_blocks(layout) == [0, 1, 4]
    blocks = BlockSQP2.create_vblocks(layout)
    @test [(block.size, block.dependent) for block in blocks] == [(1, false), (3, true), (0, false)]

    _, reconstruct = pack(default_vectorizer(), model.ps)
    residuals(x) = optimization_constraints(model, reconstruct(x))
    jacobian = ForwardDiff.jacobian(residuals, problem.u0)
    @test jacobian[continuity_rows(layout, 2), dependent_columns(layout, 2)] ≈ I
    condenser = BlockSQP2.Condenser(layout; jacobian_pattern = cons_jac_prototype)
    @test BlockSQP2.condensed_nBlocks(condenser) == 1
end
