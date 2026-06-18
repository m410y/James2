module James2

using LinearAlgebra
using Rotations
using StaticArrays
using GeometryBasics
using CoordinateTransformations
using Statistics

# using CrystalInfoFramework: Cif
# using DataFrames
# using Crystalline: pointgroup
# using Optimization
# using OptimizationOptimJL: Newton
# using DifferentiationInterface: SecondOrder
# using Statistics: mean, std, median
# using Base.Threads: @threads

include("geometry.jl")
include("model.jl")
include("orient.jl")
# include("suppose.jl")
# include("process.jl")

end
