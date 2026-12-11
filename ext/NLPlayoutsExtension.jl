module NLPlayoutsExtension

import BlockSQP2
using NLPlayouts

BlockSQP2.layout_permutations(layout::NLPlayout) = (layout.vLayout.permutation, layout.cLayout.permutation)
BlockSQP2.compute_hessian_blocks(layout::NLPlayout) = hessBlockIndexZeroBased(layout)

function BlockSQP2.create_vblocks(nlpLayout::NLPlayout)
    return simple_blocks(nlpLayout.vLayout) .|> blk -> BlockSQP2.vblock(sublength(blk, nlpLayout.vLayout), has_parent_type(blk, nlpDependent), false)
end

# Native condensing consumes one constraint block per matching, even when
# that matching describes its rows using several child blocks.
function condenser_constraint_block(block)
    while !isnothing(block)
        blocktypeof(block) <: Union{nlpMatching, nlpMultiStageMatching} && return block
        block = block.parent
    end
    return nothing
end

function BlockSQP2.create_condenser_args(layout::NLPlayout; split_policy::Symbol = :global)
    split_policy in (:global, :subsystems) ||
        throw(ArgumentError("split_policy must be :global or :subsystems."))
    variables, constraints = layout.vLayout, layout.cLayout
    systems = if split_policy === :subsystems
        blocks_of_type(nlpShootingStages, variables)
    else
        filter(variables.blocks) do block
            blocktypeof(block) <: Union{nlpShootingStages, nlpMultiStage} &&
                (isnothing(block.parent) || !has_parent_subtype(block.parent, nlpMultiStage))
        end |> collect
    end
    sort_blocks!(systems, variables)
    isempty(systems) && return (nothing,)

    variable_blocks = simple_blocks(variables)
    constraint_blocks = unique(
        [
            something(condenser_constraint_block(block), block)
                for block in simple_blocks(constraints) if sublength(block, constraints) > 0
        ]
    )
    hessians = sort_blocks!(blocks_of_type(nlpHess, variables), variables)
    blocks = BlockSQP2.create_vblocks(layout)
    targets = BlockSQP2.condensing_target[]
    for system in systems
        matching_group = system.attr[:matchings]
        first_matching = findfirst(block -> has_parent(block, matching_group), constraint_blocks)
        isnothing(first_matching) && continue
        last_matching = findlast(block -> has_parent(block, matching_group), constraint_blocks)
        first_variable = findfirst(block -> has_parent(block, system), variable_blocks)
        last_variable = findlast(block -> has_parent(block, system), variable_blocks)
        push!(
            targets, BlockSQP2.condensing_target(
                last_matching - first_matching + 1, first_variable - 1, last_variable,
                first_matching - 1, last_matching
            )
        )
    end
    isempty(targets) && return (nothing,)
    cblocks = [BlockSQP2.cblock(sublength(block, constraints)) for block in constraint_blocks]
    hsizes = [sublength(block, variables) for block in hessians]
    return blocks, cblocks, hsizes, targets
end

"""Condense every shooting chain, including stage transitions inside a `MultiStage`."""
function BlockSQP2.Condenser(layout::NLPlayout, add_dep_bounds::Integer = 1)
    args = BlockSQP2.create_condenser_args(layout)
    return first(args) === nothing ? nothing : BlockSQP2.Condenser(args..., Int(add_dep_bounds))
end

"""
    BlockSQP2.PartialCondenser(layout, N_pcond=nothing, add_dep_bounds=1; split_policy=:global)

With `:global`, split each complete shooting chain, including any stage
transitions. With `:subsystems`, retain the stage transitions as constraints
and split each `ShootingStages` subsystem independently. `N_pcond` is the
number of pieces per target. Use `1` to condense each selected target without
splitting it. By default, use up to four pieces that each eliminate at least
one matching row block.
"""
function BlockSQP2.PartialCondenser(
        layout::NLPlayout, N_pcond::Union{Integer, Nothing} = nothing,
        add_dep_bounds::Integer = 1; split_policy::Symbol = :global
    )
    args = BlockSQP2.create_condenser_args(layout; split_policy)
    return BlockSQP2.partial_condenser(args, N_pcond, add_dep_bounds)
end

end
