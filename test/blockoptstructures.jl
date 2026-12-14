using BlockOptStructures, BlockSQP2, ForwardDiff, LinearAlgebra, Optimization, SparseArrays, Test
using Optimization.SciMLBase: successful_retcode

function blockopt_qp(; parents = 0:5, link = nothing, copies = false, global_matching = false)
    stages = length(parents)
    n = 2stages + 1
    H = sparse(2.0I, n, n)
    for k in 1:stages
        H[k, stages + k] = H[stages + k, k] = 0.2
    end
    linear = fill(-0.2, n)
    rows = 2(stages - 1) + 1 + copies * (stages - 1)
    J = spzeros(rows, n)
    matches = collect(2:2:(2stages - 2))
    copy_rows = (2stages):(rows)
    for (k, row) in enumerate(matches)
        parent = parents[k + 1]
        J[row, k + 1] = 1.0
        J[row, parent] = -0.5
        J[row, stages + parent] = -1.0
        J[row - 1, k] = 1.0
        if copies
            J[copy_rows[k], stages + k + 1] = 1.0
            J[copy_rows[k], stages + parent] = -1.0
        end
    end
    J[2stages - 1, n] = 1.0
    global_matching && (J[first(matches), n] = 0.25)
    equalities = copies ? vcat(matches, copy_rows) : matches
    lb, ub = fill(-3.0, rows), fill(3.0, rows)
    lb[equalities] .= ub[equalities] .= 0
    ii, jj, _ = findnz(J)
    prototype = spzeros(Float64, ii, jj, size(J)...)
    f = OptimizationFunction(
        (x, _) -> dot(x, H * x) / 2 + dot(linear, x), AutoForwardDiff();
        cons = (res, x, _) -> mul!(res, J, x), cons_jac_prototype = prototype, lag_hess_prototype = H
    )
    prob = OptimizationProblem(f, zeros(n); lcons = lb, ucons = ub)
    hints = isnothing(link) ? equalities : setdiff(equalities, [matches[link - 1]])
    parameters = (; x = zeros(stages), u = zeros(stages), shared = zeros(1))
    kind(path) = only(path) === :x ? :state : :parameter
    layout = analyze(
        prob; continuity_rows = hints, detect = !isnothing(link), parameters,
        collection_kind = kind, global_columns = [n], initial_columns = [1]
    )
    A = Matrix(J[equalities, :])
    reference = (
        [Matrix(H) A'; A zeros(length(equalities), length(equalities))] \
            vcat(-linear, zeros(length(equalities)))
    )[1:n]
    return (; prob, layout, J, reference, matches, equalities)
end

@testset "Native BlockOptStructures conversion" begin
    (; prob, layout, J, reference, matches) = blockopt_qp(; link = 4)
    @test nsystems(layout) == 2
    columns, rows = BlockSQP2.layout_permutations(layout)
    @test columns == [1, 7, 2, 8, 3, 9, 4, 10, 5, 11, 6, 12, 13]
    @test rows == vcat(matches, [1, 3, 5, 7, 9, 11])
    @test BlockSQP2.compute_hessian_blocks(layout) == [0, 2, 4, 6, 8, 10, 12, 13]
    vblocks = BlockSQP2.create_vblocks(layout)
    @test getproperty.(vblocks, :size) == [2; ones(Int, 11)]
    @test findall(getproperty.(vblocks, :dependent)) == [2, 4, 6, 8, 10]
    args = BlockSQP2.create_condenser_args(layout; jacobian_pattern = prob.f.cons_jac_prototype)
    @test first(args) == vblocks
    @test getproperty.(args[2], :size) == [1, 1, 1, 1, 1, 6]
    @test only(last(args)).n_stages == 5
    @test BlockSQP2.condensed_nBlocks(BlockSQP2.Condenser(layout)) == 2
    @test BlockSQP2.condensed_nBlocks(BlockSQP2.PartialCondenser(layout, 2)) == 3
    @test BlockSQP2.condensed_nBlocks(BlockSQP2.PartialCondenser(layout, 1; split_policy = :subsystems)) == 3
    @test_throws ArgumentError BlockSQP2.PartialCondenser(layout, 3)

    for kwargs in (
            (; condenser = BlockSQP2.Condenser(layout)), (; N_pcond = 2),
            (; N_pcond = 1, split_policy = :subsystems),
        )
        sol = solve(
            prob, BlockSQP2.Optimizer(); layout, kwargs...,
            options = BlockSQP2.Options(sparse = true, print_level = 0), opt_tol = 1.0e-8, maxiters = 150
        )
        @test successful_retcode(sol)
        @test sol.u ≈ reference atol = 2.0e-6
        @test maximum(abs, J[matches, :] * sol.u) ≤ 1.0e-7
    end

    # No extra Hessian block when the trailing global block is empty.
    plain = analyze(sparse(1.0I, 2, 2), spzeros(0, 2); global_columns = :none)
    @test BlockSQP2.compute_hessian_blocks(plain) == [0, 1, 2]
    @test isnothing(BlockSQP2.Condenser(plain))
    approximate = NLPLayout(
        variable_layout(layout), collection_layout(layout), constraint_layout(layout);
        hessian_block_diagonal = false
    )
    @test BlockSQP2.compute_hessian_blocks(approximate) == [0, 13]
    @test isnothing(BlockSQP2.Condenser(approximate))
end

@testset "Retaining branch edges, copies and globally coupled matchings" begin
    (; prob, layout, reference, matches) = blockopt_qp(; parents = [0, 1, 2, 1, 4, 5], copies = true, global_matching = true)
    @test any(row -> is_copy_row(layout, row), setdiff(1:nconstraints(layout), matches))
    vblocks, _, sizes, targets = BlockSQP2.create_condenser_args(layout; jacobian_pattern = prob.f.cons_jac_prototype)
    @test sum(getproperty.(filter(b -> b.dependent, vblocks), :size)) == 5
    @test sizes == [2, 2, 2, 2, 2, 2, 1]
    @test [t.n_stages for t in targets] == [1, 2]
    sol = solve(
        prob, BlockSQP2.Optimizer(); layout,
        options = BlockSQP2.Options(sparse = true, print_level = 0), opt_tol = 1.0e-8, maxiters = 150
    )
    @test successful_retcode(sol)
    @test sol.u ≈ reference atol = 2.0e-6
end

@testset "Stages with no free columns" begin
    H = sparse(1.0I, 4, 4)
    J = sparse([-1.0 1.0 0.0 0.0; 0.0 -1.0 1.0 0.0; 0.0 0.0 -1.0 1.0])
    layout = analyze(
        H, J; continuity_rows = 1:3, initial_columns = [1],
        global_columns = :none, clustering = GivenStages(1:4)
    )
    blocks = BlockSQP2.create_vblocks(layout)
    @test getproperty.(blocks, :size) == [1, 1, 0, 1, 0, 1, 0]

    condenser = BlockSQP2.Condenser(layout, 0; jacobian_pattern = J)
    @test BlockSQP2.condensed_nBlocks(condenser) == 1
    gradient, jac, hess, _, _, _, _ = BlockSQP2.full_condense!(
        condenser, ones(4), J, fill([1.0;;], 4), fill(-Inf, 4), fill(Inf, 4), zeros(3), zeros(3)
    )
    @test gradient ≈ [4.0]
    @test size(jac) == (0, 1)
    @test only(hess) ≈ [4.0;;]
end
