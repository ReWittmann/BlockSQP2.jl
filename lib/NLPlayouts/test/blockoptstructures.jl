using BlockOptStructures, LinearAlgebra, SparseArrays

# A quadratic shooting problem packed by state, control, and global columns.
function shooting_structure(; parents = 0:5, links = Int[], copies = false, global_column = false)
    stages = length(parents)
    n = 2stages + global_column
    H = sparse(2.0I, n, n)
    for k in 1:stages
        H[k, stages + k] = H[stages + k, k] = 0.2
    end
    m = 2(stages - 1) + copies * (stages - 1) + global_column
    J = spzeros(m, n)
    matching_rows = collect(2:2:(2stages - 2))
    copy_rows = copies ? collect((2stages - 1):(3(stages - 1))) : Int[]
    for (k, row) in enumerate(matching_rows)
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
    if global_column
        J[m, n] = 1.0
        H[1, n] = H[n, 1] = 0.1
    end
    equalities = vcat(matching_rows, copy_rows)
    hints = setdiff(equalities, matching_rows[links .- 1])
    lb, ub = fill(-3.0, m), fill(3.0, m)
    lb[equalities] .= ub[equalities] .= 0
    parameters = (; x = zeros(stages), u = zeros(stages), shared = zeros(Int(global_column)))
    collection_kind(path) = only(path) === :x ? :state : :parameter
    globals = global_column ? [n] : Int[]
    source = analyze(
        H, J; continuity_rows = hints, detect = !isempty(links), parameters, collection_kind,
        global_columns = globals, initial_columns = [1], lcons = lb, ucons = ub,
        jacobian_values = J
    )
    return (; source, J, matching_rows, copy_rows)
end

function ordered_blocks(type, layout)
    return sort_blocks!(blocks_of_type(type, layout), layout)
end

function original_indices(block, layout)
    return layout.permutation[subrange(block, layout)]
end

const MatchingBlock = Union{nlpMatching, nlpMultiStageMatching}

function matching_coordinates(layout)
    variables = ordered_blocks(nlpDependent, layout.vLayout)
    constraints = ordered_blocks(MatchingBlock, layout.cLayout)
    return (
        [original_indices(block, layout.vLayout) for block in variables],
        [original_indices(block, layout.cLayout) for block in constraints],
    )
end

function check_permutations_and_matchings(layout, J)
    @test sort(layout.vLayout.permutation) == axes(J, 2)
    @test sort(layout.cLayout.permutation) == axes(J, 1)
    columns, rows = matching_coordinates(layout)
    @test length(columns) == length(rows)
    @test all(J[r, c] == I for (c, r) in zip(columns, rows))
end

@testset "Shooting chain and system links" begin
    (; source, J, matching_rows) = shooting_structure(; links = [4])
    @test nsystems(source) == 2
    layout = to_nlplayout(source)
    @test to_nlplayout(layout) === layout
    @test get_layout(source).vLayout.permutation == layout.vLayout.permutation
    @test layout.vLayout.ordering == NLPlayouts.Ordering.stages
    @test layout.vLayout.permutation == [1, 7, 2, 8, 3, 9, 4, 10, 5, 11, 6, 12]
    @test layout.cLayout.permutation == [matching_rows; 1:2:9]
    @test hessBlockIndexZeroBased(layout) == 0:2:12
    system = only(blocks_of_type(nlpMultiStage, layout.vLayout))
    @test blocktypeof.(subblocks(system, layout.vLayout)) == [nlpShootingStages, nlpShootingStages]
    link = only(blocks_of_type(nlpMultiStageMatching, layout.cLayout))
    @test original_indices(link, layout.cLayout) == [6]
    @test length(blocks_of_type(nlpMatching, layout.cLayout)) == 4
    check_permutations_and_matchings(layout, J)

    (; source, J) = shooting_structure(; links = [2, 3, 6])
    layout = to_nlplayout(source)
    system = only(blocks_of_type(nlpMultiStage, layout.vLayout))
    @test blocktypeof.(subblocks(system, layout.vLayout)) ==
        [nlpHess, nlpHess, nlpShootingStages, nlpHess]
    @test length(blocks_of_type(nlpMultiStageMatching, layout.cLayout)) == 3
    check_permutations_and_matchings(layout, J)
end

@testset "Branch cuts and parameter copies" begin
    (; source, J, matching_rows, copy_rows) = shooting_structure(; parents = [0, 1, 1, 2, 3, 3], copies = true)
    @test all(row -> is_copy_row(source, row), copy_rows)
    free = to_nlplayout(source)
    dependent = to_nlplayout(source; parameter_copies = :dependent)
    for layout in (free, dependent)
        systems = ordered_blocks(nlpShootingStages, layout.vLayout)
        @test length.(subblocks.(systems, Ref(layout.vLayout))) == [3, 2]
        @test hessBlockSizes(layout) == fill(2, 6)
        check_permutations_and_matchings(layout, J)
    end
    _, free_matches = matching_coordinates(free)
    _, dependent_matches = matching_coordinates(dependent)
    @test intersect(vcat(free_matches...), copy_rows) == Int[]
    @test sort(intersect(vcat(dependent_matches...), copy_rows)) == copy_rows[[1, 3, 4]]
    @test sort(setdiff(matching_rows, vcat(free_matches...))) == matching_rows[[2, 5]]
end

@testset "Empty free blocks and matching row order" begin
    H = sparse(1.0I, 4, 4)
    J = sparse([-1.0 1.0 0.0 0.0; 0.0 -1.0 1.0 0.0; 0.0 0.0 -1.0 1.0])
    source = analyze(H, J; continuity_rows = 1:3, initial_columns = [1], global_columns = :none, clustering = GivenStages(1:4))
    layout = to_nlplayout(source)
    free_blocks = ordered_blocks(nlpFree, layout.vLayout)
    @test sublength.(free_blocks, Ref(layout.vLayout)) == [1, 0, 0, 0]
    check_permutations_and_matchings(layout, J)

    J = sparse([-0.5 -1.0 0.0 1.0; -1.0 -0.5 1.0 0.0])
    source = analyze(
        H, J; continuity_rows = 1:2, initial_columns = [1, 2],
        global_columns = :none, clustering = GivenStages([1, 1, 2, 2])
    )
    layout = to_nlplayout(source)
    @test matching_coordinates(layout) == ([[4, 3]], [[1, 2]])
    check_permutations_and_matchings(layout, J)
end

@testset "Globals, empty constraints, and unsupported Hessians" begin
    (; source, J) = shooting_structure(; global_column = true)
    @test_throws ArgumentError to_nlplayout(source)
    @test_throws ArgumentError to_nlplayout(source; globals = :other)
    @test_throws ArgumentError to_nlplayout(source; globals = :block, parameter_copies = :other)
    layout = to_nlplayout(source; globals = :block)
    @test last(hessBlockSizes(layout)) == 1
    @test last(layout.vLayout.permutation) == only(global_columns(source))
    @test last(layout.cLayout.permutation) == only(global_rows(source))
    check_permutations_and_matchings(layout, J)

    plain = analyze(sparse(1.0I, 2, 2), spzeros(0, 2); global_columns = :none)
    layout = to_nlplayout(plain)
    @test hessBlockIndexZeroBased(layout) == [0, 1, 2]
    @test isempty(layout.cLayout.permutation)
    @test isempty(blocks_of_type(nlpShootingStages, layout.vLayout))

    empty = analyze(spzeros(0, 0), spzeros(0, 0); global_columns = :none)
    layout = to_nlplayout(empty)
    @test isempty(layout.vLayout.permutation)
    @test isempty(layout.cLayout.permutation)

    coupled = NLPLayout(
        variable_layout(source), collection_layout(source), constraint_layout(source);
        hessian_block_diagonal = false
    )
    @test_throws ArgumentError to_nlplayout(coupled; globals = :block)
end
