using EconPDEs

# The example scripts import Plots for their figures and Distributions for their grids, so this
# benchmark also needs both available in the active environment.

const EXAMPLES_DIR = joinpath(pkgdir(EconPDEs), "examples")

# PDE with 1 state variable
include(joinpath(EXAMPLES_DIR, "asset_pricing", "campbell_cochrane.jl"))
@time pdesolve(m, stategrid, guess)
# 0.006532 seconds (15.41 k allocations: 10.360 MiB, 39.37% gc time)

# PDE with 2 state variables
include(joinpath(EXAMPLES_DIR, "asset_pricing", "bansal_yaron.jl"))
@time pdesolve(m, stategrid, guess)
# 0.020775 seconds (15.18 k allocations: 23.176 MiB, 23.24% gc time)

# System of 4 PDEs with 1 state variable
include(joinpath(EXAMPLES_DIR, "asset_pricing", "garleanu_panageas.jl"))
@time pdesolve(m, stategrid, guess)
# 0.007932 seconds (9.24 k allocations: 13.843 MiB, 39.36% gc time)

# System of 3 PDEs with 2 state variables
include(joinpath(EXAMPLES_DIR, "asset_pricing", "di_tella.jl"))
@time pdesolve(m, stategrid, guess; is_algebraic = (; pA = false, pB = false, p = true), Δ = 1e-3)
# 0.862607 seconds (686.11 k allocations: 989.267 MiB, 5.97% gc time, 7.91% compilation time)
