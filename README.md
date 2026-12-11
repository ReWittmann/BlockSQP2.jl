**BlockSQP2.jl** -- A Julia interface to [blockSQP2](https://github.com/ReWittmann/blockSQP2), a nonlinear  
&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp; programming solver based on [blockSQP](https://github.com/djanka2/blockSQP).  
Copyright (c) 2025 Reinhold Wittmann <reinhold.wittmann@ovgu.de> and Christoph Plate <christoph.plate@ovgu.de>

## Installation

This package requires the compiled binary of the C interface to [blockSQP2](https://github.com/ReWittmann/blockSQP2). One can either  
 - Fetch this package as a submodule of [blockSQP2](https://github.com/ReWittmann/blockSQP2), letting the build-process place the binary in BlockSQP2.jl/bin  
 - Depend on [blockSQP2_jll](https://github.com/JuliaRegistries/General/tree/master/jll/B/blockSQP2_jll)
  
The binary may link to, or include, compiled code subject to distinct licenses, see blockSQP2/README.md for a list of dependencies and their licenses.

Afterwards, the package can be managed through the Julia package manager as usual, see <https://docs.julialang.org/en/v1/stdlib/Pkg/>.

### Licensing
BlockSQP2.jl is published under the very permissive zlib license, see LICENSE.txt.

### Example
From blockSQP, discussed in [Sect. 1](https://link.springer.com/article/10.1007/s12532-016-0101-2).  
**min** &nbsp; x<sub>1</sub><sup>2</sup> - 0.5x<sub>2</sub><sup>2</sup>  
&nbsp; **s.t.** &nbsp; -inf ≤ x<sub>1</sub>, x<sub>2</sub> ≤ inf  
&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp; 0 ≤ x<sub>1</sub> - x<sub>2</sub> ≤ 0
```julia
using BlockSQP2

_f(x,p) = x[1]^2 - 0.5*x[2]^2
_g(res,x,p) = res .=  [x[1] - x[2]]
x0 = Float64[10.0, 10.0]
```

BlockSQP2.jl can be called either via the [Optimization.jl](https://docs.sciml.ai/Optimization/stable/) interface ...

```julia
using Optimization
using ForwardDiff
using SparseArrays

optprob = OptimizationFunction(_f, AutoForwardDiff(); cons = _g,
    cons_jac_prototype = sparse([1.0 1.0]))
prob = OptimizationProblem(optprob, x0; lcons = [0.0], ucons = [0.0])

options = BlockSQP2.Options(opt_tol = 1.0e-12, 
                            feas_tol = 1.0e-12, 
                            max_conv_QPs = 1, 
                            indef_delay = 1, 
                            enable_linesearch = false)

sol_bsqp = solve(prob, BlockSQP2.Optimizer(); 
                 blockIdx = [0,1,2], # block indices of the block-diagonal Hessian
                 options = options)
```
... or directly
```julia
f(x) = _f(x, nothing)
g(x) = (res = [0.]; _g(res, x, nothing); res)

# Derivatives
grad_f = x::Array{Float64, 1} -> Float64[2*x[1], -x[2]]
jac_g = x::Array{Float64, 1} -> Float64[1 -1]

## Sparse constraint Jacobian in CCS format
jac_g_nz = x::Array{Float64, 1} -> Float64[1, -1]
jac_g_row = Int32[0, 0]
jac_g_colind = Int32[0, 1, 2]

# Bounds
lb_var = Float64[-Inf, -Inf]
ub_var = Float64[Inf, Inf]
lb_con = Float64[0.0]
ub_con = Float64[0.0]

lambda0 = Float64[0., 0., 0.]

prob = BlockSQP2.Problem(f, g, grad_f, jac_g, 
                         lb_var, ub_var, lb_con, ub_con, 
                         x0, lambda0; 
                         jac_g_nz = jac_g_nz, 
                         jac_g_row = jac_g_row, 
                         jac_g_colind = jac_g_colind, 
                         blockIdx = Int32[0, 1, 2])

options = BlockSQP2.Options(opt_tol = 1.0e-12, 
                            feas_tol = 1.0e-12, 
                            max_conv_QPs = 1, 
                            indef_delay = 1, 
                            enable_linesearch = false)


stats = BlockSQP2.Stats("./")

meth = BlockSQP2.Solver(prob, options, stats)

init!(meth)
ret = run!(meth, Int32(100), Int32(1))
finish!(meth)

x_opt = get_primal_solution(meth)
lam_opt = get_dual_solution(meth)

```
### Multistage Lotka–Volterra example

From the package directory, run `julia --project=examples examples/example_lotka_multistage.jl`
with the examples environment set up. The example uses RK4 and manual multiple
shooting to solve a two-phase fishery problem. A third species enters at the phase
boundary, and a `MultiStage` layout describes both shooting systems and their link.
It uses `Condenser(layout)` to eliminate matching states across the phase boundary.

`PartialCondenser(layout, N_pcond; split_policy = :global)` splits the entire
chain into `N_pcond` pieces. Use `split_policy = :subsystems` to retain the
phase links and split each multiple-shooting subsystem independently. Setting
`N_pcond = 1` condenses each selected target without splitting it. Both
keywords can also be passed to `solve` with `layout` in sparse mode.

### BlockOptStructures layouts

After loading `BlockOptStructures`, pass its `NLPLayout` directly to
`solve(problem, BlockSQP2.Optimizer(); layout)`. BlockSQP2 applies the layout's
permutations internally and returns the solution in the original problem order.

```julia
using BlockOptStructures, BlockSQP2, Optimization

layout = analyze(problem)
full = BlockSQP2.Condenser(layout; jacobian_pattern = problem.f.cons_jac_prototype)
solution = solve(problem, BlockSQP2.Optimizer(); layout, condenser = full)
```

For direct native use, `BlockSQP2.layout_permutations(layout)` returns the
variable and constraint orders. Apply both orders to the QP before using its
`compute_hessian_blocks`, `create_vblocks`, `Condenser` or `PartialCondenser`
results. The constraint order places state matching rows first, so it can differ
from `BlockOptStructures.stage_permutation(layout)`. Rows for parameter copies
and edges that skip a stage stay in the QP. Condensing
requires a block-diagonal Hessian and matching equalities with a consistently
signed identity Jacobian on the eliminated columns. Supply the original sparse
`jacobian_pattern` to leave matching rows with unsupported dependencies in the
QP. The solver supplies its Jacobian prototype when it constructs the condenser.

### Hand-built layouts

`NLPlayouts` is a standalone package in [lib/NLPlayouts](lib/NLPlayouts).
Develop that path into your Julia environment and load it with `using NLPlayouts`.
Loading it alongside BlockSQP2 activates the adapter for hand-built layouts.
The standalone Lotka–Volterra examples show how to construct and solve these
problems.

With BlockOptStructures loaded, `NLPlayouts.to_nlplayout(layout)` converts an
analyzed `NLPLayout` to the same descriptors used for hand-built layouts.
Parameter copies stay free by default. Set `parameter_copies = :dependent` to
classify their copy rows as matchings. Set `globals = :block` to append global
columns as a separate Hessian block when that approximation is appropriate.

To run the standalone conversion tests with local checkouts, develop
`lib/NLPlayouts` and `BlockOptStructures.jl` into a temporary Julia environment
and call `Pkg.test("NLPlayouts")`.

### Corleone layouts

Use `BlockOptStructures.analyze(model, problem)` with a prepared
`CorleoneDynamicOptProblem` and its SciML `OptimizationProblem`. The
[single-phase example](examples/lotka_oc_Corleone.jl) uses Corleone's derivative
sparsity. The [multistage example](examples/lotka_multistage_Corleone.jl)
provides sparsity prototypes for its phase schedule and passes `nuser = 0`
because it has no user constraint rows. It supports both an equality-constrained
`StageLinkage` and a direct `StageTransition`.

From the BlockSQP2.jl directory, run the example after setting up the examples
environment with local Corleone and BlockOptStructures checkouts in the workspace.

```sh
julia examples/install_deps.jl
julia --project=examples examples/lotka_multistage_Corleone.jl
```

### Testing with local Corleone and BlockOptStructures checkouts

From the directory containing the `Corleone.jl`, `BlockOptStructures.jl` and
`blockSQP2` checkouts, run the integration tests in a temporary environment.
If you use a local `blockSQP2_jll` checkout, include it in the same `Pkg.develop` call.

```julia
using Pkg
blocksqp = abspath("blockSQP2", "BlockSQP2.jl")
Pkg.activate(; temp = true)
Pkg.develop([PackageSpec(path = path) for path in
             (blocksqp, abspath("Corleone.jl"), abspath("BlockOptStructures.jl"))])
Pkg.add(["Optimization", "ForwardDiff", "OrdinaryDiffEqTsit5", "ComponentArrays",
         "LuxCore", "DifferentiationInterface", "SparseMatrixColorings"])
for file in ("blockoptstructures.jl", "corleone_layout.jl",
             "examples/test_lotka_Corleone.jl", "examples/test_lotka_multistage_Corleone.jl")
    include(joinpath(blocksqp, "test", file))
end
```

### See also
[Corleone.jl](https://github.com/SciML/Corleone.jl) - setup optimal control problems, apply multiple-shooting to obtain structured nonlinear optimization problems, and much more.  
  
[Single-phase Lotka–Volterra example](examples/lotka_oc_Corleone.jl) with Corleone multiple shooting and BlockSQP2.
  
[blockSQP2 paper preprint](https://optimization-online.org/?p=32379)
