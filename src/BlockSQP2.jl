module BlockSQP2
using EnumX, SparseArrays
import Base.setproperty!, Base.getproperty

#See Julia documentation of Indirect Calls
macro dlsym(lib, func)
    z = Ref{Ptr{Cvoid}}(C_NULL)
    return quote
        let zlocal = $z[]
            if zlocal == C_NULL
                zlocal = Base.Libc.Libdl.dlsym($(esc(lib))::Ptr{Cvoid}, $(esc(func)))::Ptr{Cvoid}
                $z[] = zlocal
            end
            zlocal
        end
    end
end

#Module holder
const libblockSQP2 = Ref{Ptr{Nothing}}(Ptr{Nothing}())

### Release version: Load BlockSQP2 via blockSQP2_jll ###
import blockSQP2_jll
import LinearAlgebra
import OpenBLAS32_jll

function __init__()
    LinearAlgebra.BLAS.lbt_forward(OpenBLAS32_jll.libopenblas_path)
    libblockSQP2[] = Base.Libc.Libdl.dlopen(blockSQP2_jll.libblockSQP2_jl)
end
### End ###

### Development version: Use locally built BlockSQP2_jl ###
# function __dev__()
#     return libblockSQP2[] = Base.Libc.Libdl.dlopen(joinpath(Base.@__DIR__, "..", "bin", "libblockSQP2_jl"))
# end
# __init__() = __dev__()
### End ###


function fnothing(args...)
end

export setindex!

function __lowerbounds(x::AbstractVector)
    return x
end
function __upperbounds(x::AbstractVector)
    return x
end
function __initial_values(x::AbstractVector)
    return x
end

"""
Struct to hold Optimization.jl solver.
"""
struct Optimizer end
BlockSQP2Optimizer = Optimizer
export BlockSQP2Optimizer

# Structs to hold structure data used for scaling and condensing
struct vblock
    size::Int64
    dependent::Bool
    bounds_implicit::Bool

    vblock(arg_size, arg_dependent, arg_bounds_implicit = false) = new(arg_size, arg_dependent, arg_bounds_implicit)
end

struct cblock
    size::Int64
end

include("utils.jl")

include("eval.jl")

include("condenser.jl")

include("problem.jl")
BlockSQP2Problem = Problem
export BlockSQP2Problem

include("options.jl")
BlockSQP2Options = Options
export BlockSQP2Options

# Some utilities for computing the block structure using Symbolics.
function compute_hessian_blocks(args...; kwargs...)
    error("Symbolics.jl being loaded is required for Hessian block computation")
end

include("solver.jl")
BlockSQP2Stats = Stats
BlockSQP2Solver = Solver
export BlockSQP2Stats, BlockSQP2Solver,
    init!, run!, finish!, get_itCount,
    get_primal_solution, get_dual_solution, get_dual_solution_full

"""
    layout_permutations(layout)

Return the variable and constraint permutations used by BlockSQP2. Each
permutation maps solver positions to positions in the original problem.
"""
function layout_permutations end

"""Create the native variable blocks for a problem layout."""
function create_vblocks end

"""Create the native constructor arguments for condensing a problem layout."""
function create_condenser_args end

export create_vblocks, create_condenser_args

include("ComponentArraysExtension.jl")
end # module blockSQP
