using Pkg

Pkg.activate(@__DIR__)
blocksqp = dirname(@__DIR__)
workspace = dirname(dirname(blocksqp))
packages = [PackageSpec(path = blocksqp), PackageSpec(path = joinpath(blocksqp, "lib", "NLPlayouts"))]
for name in ("Corleone.jl", "BlockOptStructures.jl")
    checkout = joinpath(workspace, name)
    if isfile(joinpath(checkout, "Project.toml"))
        push!(packages, PackageSpec(path = checkout))
    end
end
Pkg.develop(packages)
Pkg.add("LuxCore")
Pkg.add("OrdinaryDiffEq")
Pkg.add("OrdinaryDiffEqTsit5")
Pkg.add("SciMLSensitivity")
Pkg.add("ComponentArrays")


Pkg.add("Optimization")
Pkg.add("OptimizationMOI")
Pkg.add("Ipopt")

Pkg.add("QPALM")

Pkg.add("DifferentiationInterface")
Pkg.add("SparseConnectivityTracer")
Pkg.add("SparseMatrixColorings")
Pkg.add("SparseArrays")
Pkg.add("ForwardDiff")
Pkg.add("Zygote")

Pkg.add("CairoMakie")
