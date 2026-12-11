using BlockOptStructures: continuity_rows, nstages, row_kind
using Test
using Optimization.SciMLBase: successful_retcode

include("../../examples/lotka_oc_Corleone.jl")

(; prob, layout, model, ps) = lotka_corleone_problem()
variables, constraints = BlockSQP2.layout_permutations(layout)
@test variables != eachindex(prob.u0)
@test constraints != eachindex(prob.lcons)
@test row_kind(layout, 1) != :continuity
@test 1 ∉ reduce(vcat, [continuity_rows(layout, k) for k in 1:nstages(layout)])
@test last(BlockSQP2.compute_hessian_blocks(layout)) == length(prob.u0)

_, reconstruct = pack(default_vectorizer(), ps)
optimizer = BlockSQP2.Optimizer()
function check_solution(sol)
    @test successful_retcode(sol)
    @test sol.objective ≈ 1.3443364833694484 atol = 2.0e-5
    parameters = reconstruct(sol.u)
    @test optimization_objective(model, parameters) ≈ sol.objective atol = 1.0e-8
    return @test maximum(abs, optimization_constraints(model, parameters)) ≤ 2.0e-6
end

solver_options = (; options = BlockSQP2.Options(print_level = 0), maxiters = 300, opt_tol = 1.0e-5)
baseline = solve(prob, optimizer; solver_options...)
check_solution(baseline)
for N_pcond in (1, 4)
    check_solution(solve(prob, optimizer; layout, N_pcond, solver_options...))
end
condenser = BlockSQP2.Condenser(layout; jacobian_pattern = prob.f.cons_jac_prototype)
check_solution(solve(prob, optimizer; layout, condenser, solver_options...))
