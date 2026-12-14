module BlockOptStructuresExtension

import BlockSQP2
using BlockOptStructures: NLPLayout, ncolumns, nconstraints, nstages,
    stage_columns, stage_parent, stage_system, is_system_link, continuity_rows, row_dependent,
    column_stage, column_collection, collections, is_copy_row,
    global_columns, stage_permutation, is_hessian_block_diagonal
using SparseArrays: AbstractSparseMatrixCSC, sparse, nzrange, rowvals

# Copy equalities and columns identified as controls or parameters stay in the QP.
function state_matching_rows(layout)
    groups = collections(layout)
    return map(1:nstages(layout)) do stage
        filter(continuity_rows(layout, stage)) do row
            collection = column_collection(layout, row_dependent(layout, row))
            return !is_copy_row(layout, row) &&
                (collection == 0 || groups[collection].kind ∉ (:control, :parameter))
        end
    end
end

function BlockSQP2.layout_permutations(layout::NLPLayout)
    order = stage_permutation(layout)
    columns, rows = Int[], Int[]
    dependent = falses(ncolumns(layout))
    matching = falses(nconstraints(layout))
    for (stage, matches) in enumerate(state_matching_rows(layout))
        for row in matches
            column = row_dependent(layout, row)
            push!(columns, column)
            push!(rows, row)
            dependent[column] = true
            matching[row] = true
        end
        append!(columns, (column for column in stage_columns(layout, stage) if !dependent[column]))
    end
    append!(columns, global_columns(layout))
    append!(rows, (row for row in order.rowperm if !matching[row]))
    return columns, rows
end

function hessian_sizes(layout)
    sizes = [length(stage_columns(layout, stage)) for stage in 1:nstages(layout)]
    isempty(global_columns(layout)) || push!(sizes, length(global_columns(layout)))
    return sizes
end

"""
    BlockSQP2.compute_hessian_blocks(layout::NLPLayout)

Zero-based Hessian block boundaries in BlockSQP2's solver order. A layout
without a block-diagonal Hessian uses a single block.
"""
function BlockSQP2.compute_hessian_blocks(layout::NLPLayout)
    sizes = is_hessian_block_diagonal(layout) ? hessian_sizes(layout) : [ncolumns(layout)]
    return cumsum([0; sizes])
end

"""
    BlockSQP2.create_vblocks(layout::NLPLayout)

Return native variable blocks in BlockSQP2's solver order. Parameter and
control copies stay free. Empty free blocks separate dependent stages.
"""
BlockSQP2.create_vblocks(layout::NLPLayout) = create_vblocks(layout, state_matching_rows(layout))

function create_vblocks(layout, matchings)
    blocks = BlockSQP2.vblock[]
    for (stage, matches) in enumerate(matchings)
        dependent = length(matches)
        dependent > 0 && push!(blocks, BlockSQP2.vblock(dependent, true))
        # Keep empty free blocks as separators between consecutive dependent blocks.
        push!(blocks, BlockSQP2.vblock(length(stage_columns(layout, stage)) - dependent, false))
    end
    globals = length(global_columns(layout))
    globals > 0 && push!(blocks, BlockSQP2.vblock(globals, false))
    return blocks
end

function native_matching_stages(layout, matchings, pattern::AbstractSparseMatrixCSC)
    size(pattern) == (nconstraints(layout), ncolumns(layout)) ||
        throw(DimensionMismatch("The Jacobian prototype does not match the NLPLayout dimensions."))
    transposed = sparse(transpose(pattern))
    columns = rowvals(transposed)
    return map(eachindex(matchings)) do stage
        parent = stage_parent(layout, stage)
        all(matchings[stage]) do row
            dependent = row_dependent(layout, row)
            support = view(columns, nzrange(transposed, row))
            return dependent in support &&
                all(column -> column == dependent || column_stage(layout, column) == parent, support)
        end
    end
end
native_matching_stages(layout, matchings, ::Nothing) = trues(length(matchings))

"""
    BlockSQP2.create_condenser_args(layout::NLPLayout; split_policy=:global, jacobian_pattern=nothing)

Build native arguments in `BlockSQP2.layout_permutations(layout)` order. Targets
span adjacent parent-child stages. The `:subsystems` policy cuts targets at
system boundaries. Edges with unsupported dependencies stay constraints when
you supply the original sparse Jacobian pattern. The native condenser requires
equalities with a consistently signed identity block on the dependent columns.
Return `(nothing,)` when the layout has no eligible targets.
"""
function BlockSQP2.create_condenser_args(layout::NLPLayout; split_policy::Symbol = :global, jacobian_pattern = nothing)
    split_policy in (:global, :subsystems) ||
        throw(ArgumentError("split_policy must be :global or :subsystems."))
    is_hessian_block_diagonal(layout) || return (nothing,)
    matchings = state_matching_rows(layout)
    nonempty = .!isempty.(matchings)
    compatible = native_matching_stages(layout, matchings, jacobian_pattern)
    v_offsets = cumsum([0; 1 .+ nonempty])
    c_offsets = cumsum([0; nonempty])
    targets = BlockSQP2.condensing_target[]
    head = 1
    for stage in 2:(nstages(layout) + 1)
        if stage <= nstages(layout) && nonempty[stage] && compatible[stage] &&
                stage_parent(layout, stage) == stage - 1 &&
                (
                split_policy === :global ||
                    (!is_system_link(layout, stage) && stage_system(layout, stage) == stage_system(layout, stage - 1))
            )
            continue
        end
        if stage > head + 1
            push!(
                targets, BlockSQP2.condensing_target(
                    stage - head - 1, v_offsets[head], v_offsets[stage],
                    c_offsets[head + 1], c_offsets[stage]
                )
            )
        end
        head = stage
    end
    isempty(targets) && return (nothing,)

    cblocks = BlockSQP2.cblock[BlockSQP2.cblock(length(rows)) for rows in matchings if !isempty(rows)]
    remaining = nconstraints(layout) - sum(length, matchings; init = 0)
    remaining > 0 && push!(cblocks, BlockSQP2.cblock(remaining))
    return create_vblocks(layout, matchings), cblocks, hessian_sizes(layout), targets
end

function BlockSQP2.Condenser(layout::NLPLayout, add_dep_bounds::Integer = 1; jacobian_pattern = nothing)
    args = BlockSQP2.create_condenser_args(layout; jacobian_pattern)
    return first(args) === nothing ? nothing : BlockSQP2.Condenser(args..., Int(add_dep_bounds))
end

function BlockSQP2.PartialCondenser(
        layout::NLPLayout, N_pcond::Union{Integer, Nothing} = nothing,
        add_dep_bounds::Integer = 1; split_policy::Symbol = :global, jacobian_pattern = nothing
    )
    args = BlockSQP2.create_condenser_args(layout; split_policy, jacobian_pattern)
    return BlockSQP2.partial_condenser(args, N_pcond, add_dep_bounds)
end

BlockSQP2.layout_condenser(layout::NLPLayout, N_pcond, split_policy, jacobian_pattern) =
    BlockSQP2.PartialCondenser(layout, N_pcond; split_policy, jacobian_pattern)

end
