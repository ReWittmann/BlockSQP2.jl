using NLPlayouts, Test

@test Base.get_extension(NLPlayouts, :BlockOptStructuresExt) === nothing
include("blockoptstructures.jl")
