using BlockSQP2
using BlockOptStructures: analyze
using Corleone
using ForwardDiff, Optimization, SparseArrays
using OrdinaryDiffEqTsit5, Random

# Share the dynamics, running cost, and population jump with the RK4 example.
include("lotka_multistage_dynamics.jl")

function lotka_corleone_phase(initial, intervals)
    function dynamics(u, p, _)
        population = u[1:(end - 1)]
        return vcat(lotka_multistage_rhs(population, p), lotka_multistage_cost(population))
    end
    n = length(initial)
    ode = ODEProblem(dynamics, initial, (0.0, 12.0), [0.0]; abstol = 1.0e-10, reltol = 1.0e-9)
    grid = collect(range(0.0, 12.0; length = intervals + 1))[2:(end - 1)]
    return ShootingLayer(
        ode, Tsit5(),
        Tunable(collect(1:(n - 1)); kind = Val(:variable), lowerbound = 0.0) => grid,
        Tunable(n; kind = Val(:variable)) => grid,
        Tunable(1; kind = Val(:parameter), default = 0.0, lowerbound = 0.0, upperbound = 1.0) => grid;
        quadratures = [n], controls = [1]
    )
end

# Corleone 2.4 supplies derivative patterns for single phases. For this
# multistage example, build the patterns from the phase schedules and packed ids.
function lotka_corleone_phase_columns(ids, intervals, incoming)
    controls = collect(ids.parameter.parameters)
    states = [incoming]
    if intervals > 1
        resets = reshape(collect(ids.initialcondition.initialconditions), intervals - 1, :)
        append!(states, eachrow(resets))
    end
    columns = [vcat(states[k], controls[k]) for k in 1:intervals]
    return states, columns
end

function lotka_corleone_multistage_prototypes(model, intervals; lifted)
    x, reconstruct = pack(default_vectorizer(), model.ps)
    ids = reconstruct(collect(eachindex(x)))
    incoming = lifted ? collect(ids.stage_2.u0) : Int[]
    states1, columns1 = lotka_corleone_phase_columns(ids.stage_1, intervals, Int[])
    states2, columns2 = lotka_corleone_phase_columns(ids.stage_3, intervals, incoming)
    if !lifted
        # A direct transition couples the two intervals on either side.
        columns2[1] = vcat(columns1[end], columns2[1])
    end

    dependencies = Vector{Int}[]
    for (states, columns) in ((states1, columns1), (states2, columns2))
        for k in 2:intervals, column in states[k]
            push!(dependencies, vcat(columns[k - 1], column))
        end
    end
    for column in incoming
        push!(dependencies, vcat(columns1[end], column))
    end
    cons_jac_prototype = if isempty(dependencies)
        spzeros(Float64, length(model.lcons), length(x))
    else
        rows = [row for (row, columns) in enumerate(dependencies) for _ in columns]
        columns = reduce(vcat, dependencies)
        spzeros(Float64, rows, columns, length(model.lcons), length(x))
    end

    blocks = vcat(lifted ? columns1 : columns1[1:(end - 1)], columns2)
    hess_rows = [i for block in blocks for j in block for i in block]
    hess_columns = [j for block in blocks for j in block for i in block]
    lag_hess_prototype = spzeros(Float64, hess_rows, hess_columns, length(x), length(x))
    return (; cons_jac_prototype, lag_hess_prototype)
end

function lotka_multistage_corleone_problem(; intervals::Integer = 20, lifted::Bool = true)
    intervals >= 1 || throw(ArgumentError("Each phase needs at least one shooting interval."))
    initial = [0.5, 0.7]
    phase1 = lotka_corleone_phase(vcat(initial, 0.0), intervals)
    phase2_initial = vcat(lotka_multistage_transition(initial), 0.0)
    phase2 = lotka_corleone_phase(phase2_initial, intervals)
    # Carry over both populations and the running cost, and introduce species 3.
    jump(xf, _) = vcat(lotka_multistage_transition(xf), last(xf))
    linkage = if lifted
        StageLinkage(jump; u0 = phase2_initial, bounds_u0 = ([0.0, 0.0, 0.0, -Inf], fill(Inf, 4)))
    else
        StageTransition((traj, p) -> jump(last(traj.u), p))
    end
    stages = Stages(phase1, linkage, phase2)
    model = CorleoneDynamicOptProblem(stages, :u₄; rng = MersenneTwister(42))
    function_kwargs = lotka_corleone_multistage_prototypes(model, intervals; lifted)
    problem = OptimizationProblem(model, AutoForwardDiff(); function_kwargs)
    layout = analyze(model, problem; nuser = 0, global_columns = :none)
    return (; problem, layout, model)
end

function solve_lotka_multistage_corleone(example; options = BlockSQP2.Options(print_level = 0), kwargs...)
    return solve(
        example.problem, BlockSQP2.Optimizer();
        layout = example.layout, options, maxiters = 300, opt_tol = 1.0e-6, kwargs...
    )
end

if abspath(PROGRAM_FILE) == @__FILE__
    example = lotka_multistage_corleone_problem()
    condenser = BlockSQP2.Condenser(example.layout; jacobian_pattern = example.problem.f.cons_jac_prototype)
    solution = solve_lotka_multistage_corleone(example; condenser)
    println("Return code = ", solution.retcode, ", objective = ", solution.objective)
end
