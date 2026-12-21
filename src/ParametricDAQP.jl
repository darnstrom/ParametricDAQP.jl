module ParametricDAQP

using LinearAlgebra, DAQPBase, PolyDAQP
using BitIntegers, ProgressMeter, PrecompileTools
export MPLDP

include("types.jl")
include("utils.jl")
include("preprocess.jl")
include("mpsolve.jl")
include("stagewise.jl")
include("equalities.jl")
include("plot.jl")
include("tree.jl")
include("symmetry.jl")
include("treecert.jl")
include("compress.jl")
include("codegen.jl")
include("io.jl")
include("precompile.jl")

end # module ParametricDAQP
