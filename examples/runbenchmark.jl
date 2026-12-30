using EconPDEs

# The example scripts import Plots for their figures and Distributions for their grids, so this
# benchmark also needs both available in the active environment.

const EXAMPLES_DIR = joinpath(pkgdir(EconPDEs), "examples")

# PDE with 1 state variable
include(joinpath(EXAMPLES_DIR, "asset_pricing", "campbell_cochrane.jl"))
@time pdesolve(m, stategrid, guess)
# 0.005139 seconds (15.29 k allocations: 10.356 MiB, 29.71% gc time)

# PDE with 2 state variables
include(joinpath(EXAMPLES_DIR, "asset_pricing", "bansal_yaron.jl"))
@time pdesolve(m, stategrid, guess)
# 0.023067 seconds (14.75 k allocations: 23.160 MiB, 42.38% gc time)

# System of 4 PDEs with 1 state variable
include(joinpath(EXAMPLES_DIR, "asset_pricing", "garleanu_panageas.jl"))
@time pdesolve(m, stategrid, guess)
# 0.005616 seconds (8.59 k allocations: 13.817 MiB, 28.20% gc time)

# System of 3 PDEs with 2 state variables
include(joinpath(EXAMPLES_DIR, "asset_pricing", "di_tella.jl"))
@time pdesolve(m, stategrid, guess; is_algebraic = (; pA = false, pB = false, p = true), Δ = 1e-3)
# 0.746298 seconds (688.22 k allocations: 994.447 MiB, 4.61% gc time, 10.46% compilation time)