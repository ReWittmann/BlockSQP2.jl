module BlockOptStructuresExt

using NLPlayouts: NLPlayouts, BlockDescriptor, get_layout, nlpHess, nlpFree,
    nlpDependent, nlpShootingStages, nlpMatchings, nlpMatching, nlpMultiStage,
    nlpMultiStageMatchings, nlpMultiStageMatching, nlpVariables, nlpConstraints
using BlockOptStructures: NLPLayout, CondensingChain, condensing_description, stage_columns,
    continuity_rows, stage_rows, global_columns, global_rows, is_hessian_block_diagonal

const Blocks = Vector{Tuple{BlockDescriptor, AbstractVector}}

function stage_hessian(stage, parent, dependent, free)
    hessian = BlockDescriptor{nlpHess}(; tag = Symbol(:stage_, stage), parent)
    sections = Blocks()
    if !isempty(dependent)
        block = BlockDescriptor{nlpDependent}(tag = Symbol(:stage_, stage, :_dependent), parent = hessian)
        push!(sections, (block, dependent))
    end
    block = BlockDescriptor{nlpFree}(tag = Symbol(:stage_, stage, :_free), parent = hessian)
    push!(sections, (block, free))
    return hessian, sections
end

function describe_stage(layout, chain, i, parent, ordinary)
    stage = chain.stages[i]
    matched = chain.ptr[i]:(chain.ptr[i + 1] - 1)
    dependent = chain.eliminated[matched]
    matching_rows = chain.rows[matched]
    free = sort!(setdiff(stage_columns(layout, stage), dependent))
    retained = sort!(vcat(setdiff(continuity_rows(layout, stage), matching_rows), stage_rows(layout, stage)))
    if !isempty(retained)
        block = BlockDescriptor{nlpConstraints}(tag = Symbol(:stage_, stage, :_constraints))
        push!(ordinary, (block, retained))
    end
    return stage_hessian(stage, parent, dependent, free), matching_rows
end

function append_chain!(variables, matchings, ordinary, layout, chain::CondensingChain, chain_index)
    stages = chain.stages
    if length(stages) == 1
        hessian, _ = describe_stage(layout, chain, 1, nothing, ordinary)
        push!(variables, hessian)
        return nothing
    end

    chain_tag = Symbol(:chain_, chain_index)
    breaks = findall(chain.link) .+ 1
    starts = [1; breaks; length(stages) + 1]
    multi = !isempty(breaks)
    matching_group = multi ? BlockDescriptor{nlpMultiStageMatchings}(tag = Symbol(chain_tag, :_matchings)) : nothing
    system = multi ? BlockDescriptor{nlpMultiStage}(tag = chain_tag, matchings = matching_group) : nothing
    subsystems = multi ? Blocks() : variables
    groups = multi ? Blocks() : matchings

    for segment in 1:(length(starts) - 1)
        first_stage, last_stage = starts[segment], starts[segment + 1] - 1
        name = Symbol(chain_tag, :_system_, segment)
        shooting = first_stage < last_stage
        group = shooting ? BlockDescriptor{nlpMatchings}(tag = Symbol(name, :_matchings), parent = matching_group) : nothing
        subsystem = shooting ? BlockDescriptor{nlpShootingStages}(tag = name, parent = system, matchings = group) : system
        hessians = shooting ? Blocks() : subsystems
        rows = Blocks()
        for i in first_stage:last_stage
            hessian, matching_rows = describe_stage(layout, chain, i, subsystem, ordinary)
            push!(hessians, hessian)
            stage = stages[i]
            if i > first_stage
                block = BlockDescriptor{nlpMatching}(tag = Symbol(:stage_, stage, :_matching), parent = group)
                push!(rows, (block, matching_rows))
            elseif segment > 1
                block = BlockDescriptor{nlpMultiStageMatching}(tag = Symbol(:stage_, stage, :_link), parent = matching_group)
                push!(groups, (block, matching_rows))
            end
        end
        if shooting
            push!(subsystems, (subsystem, hessians))
            push!(groups, (group, rows))
        end
    end
    if multi
        push!(variables, (system, subsystems))
        push!(matchings, (matching_group, groups))
    end
    return nothing
end

NLPlayouts.variable_ordering(::NLPLayout) = NLPlayouts.Ordering.stages

function NLPlayouts.get_preLayouts(layout::NLPLayout; parameter_copies::Symbol = :free, globals::Symbol = :error)
    parameter_copies in (:free, :dependent) ||
        throw(ArgumentError("parameter_copies must be :free or :dependent."))
    globals in (:error, :block) || throw(ArgumentError("globals must be :error or :block."))
    is_hessian_block_diagonal(layout) ||
        throw(ArgumentError("The Hessian has entries between stages and cannot be represented by separate stage blocks."))
    columns = global_columns(layout)
    if !isempty(columns) && globals === :error
        throw(ArgumentError("The layout has $(length(columns)) global columns. Pass globals = :block to put them in a separate Hessian block."))
    end

    description = condensing_description(layout; eliminate_copies = parameter_copies === :dependent)
    # Put shooting systems before isolated stages without changing order within either group.
    chains = sort(description.chains; by = chain -> length(chain.stages) == 1)
    variables, matchings, ordinary = Blocks(), Blocks(), Blocks()
    for (i, chain) in enumerate(chains)
        append_chain!(variables, matchings, ordinary, layout, chain, i)
    end
    if !isempty(columns)
        hessian = BlockDescriptor{nlpHess}(tag = :globals)
        block = BlockDescriptor{nlpFree}(tag = :globals_free, parent = hessian)
        push!(variables, (hessian, [(block, copy(columns))]))
    end
    if !isempty(global_rows(layout))
        block = BlockDescriptor{nlpConstraints}(tag = :global_constraints)
        push!(ordinary, (block, copy(global_rows(layout))))
    end
    isempty(variables) && push!(variables, (BlockDescriptor{nlpVariables}(tag = :variables), Int[]))
    constraints = vcat(matchings, ordinary)
    isempty(constraints) && push!(constraints, (BlockDescriptor{nlpConstraints}(tag = :constraints), Int[]))
    return variables, constraints
end

"""
    to_nlplayout(layout::BlockOptStructures.NLPLayout; parameter_copies=:free, globals=:error)

Convert shooting chains and system links to `NLPlayout` descriptors. Each
boundary orders its matching rows and dependent columns together. Branch cuts
stay ordinary constraints, and parameter copy rows stay ordinary unless
`parameter_copies = :dependent`.

With `globals = :block`, append global columns as one Hessian block.
Cross terms involving global columns are outside that block representation.
Check the Jacobian of each matching before using the layout for elimination.
"""
function NLPlayouts.to_nlplayout(layout::NLPLayout; kwargs...)
    return get_layout(layout; kwargs...)
end

end
